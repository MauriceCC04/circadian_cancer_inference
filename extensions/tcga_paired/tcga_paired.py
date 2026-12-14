"""Final experiment: does the breast tumour clock follow the patient's time? (TCGA-BRCA pairs)

Design and stop rule: README.md in this folder (committed before any run on these pairs).

For each tissue, every clock gene is centred on the tissue mean and each sample is projected onto a fixed
human reference rhythm (x_gs = c_s + u_s a_g + v_s b_g, z_s = u_s + i v_s). Tumour and adjacent normal of a
patient share one operation time, so a coupled tumour clock gives z_T that moves with z_N across patients.
The coupling statistic is the complex correlation r of z_T and z_N.

Usage:
    python3 tcga_paired.py --source synthetic --out /tmp/tcga_syn
    python3 tcga_paired.py --source tcga --out results/tcga_v1
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import json
import platform
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXT = HERE.parent
REPO = EXT.parent
for p in (EXT / "timed_objectives", REPO / "slides_reproduction"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

H = 12 / np.pi
SEED = 20261214
SLIDES_SEED = 20261203
REFERENCE = EXT / "human_transfer/results/human_timed_v2/clock_reference_by_tissue.tsv"
PAIRS = REPO / "slides_reproduction/reproduction_results/bulk/panel17_without_TIPIN/paired_samples.tsv"
GDC = REPO / "slides_reproduction/data/GDCdata"
TPM_MATCH = REPO / "slides_reproduction/data/tcga_brca_tpm.tsv"
SLIDE_GENES = REPO / "slides_reproduction/slide_clock_genes.txt"
SLIDES_PANEL = ["ARNTL", "CLOCK", "NPAS2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "RORA",
                "TIMELESS", "TIPIN", "DBP", "NFIL3"]  # = blood_benchmark/methods.SLIDES_PANEL
MARKERS = {
    "stromal": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRB", "FAP", "SPARC"],
    "adipose": ["ADIPOQ", "PLIN1", "LEP", "FABP4", "CIDEA", "LPL"],
    "immune": ["PTPRC", "CD3E", "CD2", "MS4A1", "CD14", "CD68", "LYZ"],
    "endothelial": ["PECAM1", "VWF", "CDH5"],
    "epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1"],
    "cell_cycle": ["MKI67", "TOP2A", "CCNB1", "CDK1", "BUB1", "AURKA", "CENPF", "TPX2"],
}
NON_MALIGNANT = ["stromal", "adipose", "immune", "endothelial"]
MIN_MEAN_COUNT = 10
N_PAIR_PERM, N_REF_SHUFFLE, N_BOOT, N_SWAP, N_CONTROL_SETS = 9999, 1000, 9999, 999, 1000


# --------------------------------------------------------------------------- data

class Data:
    """counts: genes x samples (raw); tissue/patient per sample; libsize; sf (size factor)."""

    def __init__(self, counts, tissue, patient, libsize, sf, info=None):
        self.counts, self.tissue, self.patient = counts, np.asarray(tissue), np.asarray(patient)
        self.libsize, self.sf, self.info = np.asarray(libsize, float), np.asarray(sf, float), info or {}

    def ln_expr(self, genes):
        c = self.counts.loc[genes].to_numpy(float)
        return np.log(c / self.sf[None, :] + 1).T  # samples x genes


def size_factors(pc_counts):
    """DESeq-style median of ratios on genes detected in every sample (columns = samples)."""
    lg = np.log(pc_counts.replace(0, np.nan))
    ok = lg.notna().all(axis=1)
    return np.exp(lg[ok].sub(lg[ok].mean(axis=1), axis=0).median(axis=0)).to_numpy(), int(ok.sum())


def load_tcga(pairs_path=PAIRS, gdc=GDC, tpm_match=TPM_MATCH):
    pr = pd.read_csv(pairs_path, sep="\t")
    want = dict(zip(pr.tumor_barcode, pr.patient_id)) | dict(zip(pr.normal_barcode, pr.patient_id))
    match_genes = SLIDE_GENES.read_text().split()
    ref = pd.read_csv(tpm_match, sep="\t", index_col=0).loc[match_genes]
    files = sorted(glob.glob(str(gdc / "**/*.tsv"), recursive=True))
    cols, hashes = {}, {}
    for f in files:
        d = pd.read_csv(f, sep="\t", comment="#")
        d = d[d.gene_id.str.startswith("ENSG") & (d.gene_type == "protein_coding")]
        d = d.drop_duplicates("gene_name").set_index("gene_name")
        diff = ref.sub(d.loc[match_genes, "tpm_unstranded"].values, axis=0).abs().max(axis=0)
        bc = diff.idxmin()
        assert diff.min() < 1e-3, (f, float(diff.min()))
        if bc in want:
            assert bc not in cols, f"two files for {bc}"
            cols[bc] = d.unstranded
            hashes[bc] = sha256(Path(f))
    missing = sorted(set(want) - set(cols))
    assert not missing, f"no GDC file for {missing}"
    order = list(pr.tumor_barcode) + list(pr.normal_barcode)
    counts = pd.DataFrame(cols)[order]
    sf, n_sf = size_factors(counts)
    tissue = ["tumour"] * len(pr) + ["normal"] * len(pr)
    patient = list(pr.patient_id) * 2
    info = dict(files_scanned=len(files), samples=len(order), sf_genes=n_sf, file_sha256=hashes)
    return Data(counts, tissue, patient, counts.sum(axis=0).to_numpy(), sf, info)


def load_reference(tissue="epidermis", path=REFERENCE):
    r = pd.read_csv(path, sep="\t")
    r = r[r.tissue == tissue].set_index("gene")
    return r[["a_ln", "b_ln"]].astype(float)


# --------------------------------------------------------------------------- readout

def scores(ln_markers, groups):
    """Per-sample composition score: mean within-group z-score of ln expression of the listed markers."""
    out = np.full(len(groups), np.nan)
    for g in np.unique(groups):
        m = groups == g
        x = ln_markers[m]
        sd = x.std(axis=0)
        keep = sd > 0
        out[m] = ((x[:, keep] - x[:, keep].mean(axis=0)) / sd[keep]).mean(axis=1)
    return out


def residualise(x, cov):
    """OLS residuals of each column of x on [1, cov] (cov may have zero columns)."""
    X = np.column_stack([np.ones(len(x)), cov]) if cov is not None and cov.size else np.ones((len(x), 1))
    beta, *_ = np.linalg.lstsq(X, x, rcond=None)
    return x - X @ beta


def project(x, a, b):
    """x: samples x genes, centred per gene. Returns z (complex, tissue-mean removed), rss, tss per sample."""
    D = np.column_stack([np.ones_like(a), a, b])  # genes x 3
    coef, *_ = np.linalg.lstsq(D, x.T, rcond=None)  # 3 x samples
    fit = (D @ coef).T
    rss = ((x - fit) ** 2).sum(axis=1)
    tss = ((x - x.mean(axis=1, keepdims=True)) ** 2).sum(axis=1)
    z = coef[1] + 1j * coef[2]
    return z - z.mean(), rss, tss


def coupling(zt, zn):
    """Complex correlation of paired projections (both mean-removed)."""
    zt, zn = zt - zt.mean(), zn - zn.mean()
    return np.sum(zt * np.conj(zn)) / np.sqrt(np.sum(np.abs(zt) ** 2) * np.sum(np.abs(zn) ** 2))


def shift_hours(r):
    """Tumour-minus-normal shift in hours; positive = tumour clock genes peak later (tumour clock delayed)."""
    return float((-np.angle(r) * H + 12) % 24 - 12)


class Readout:
    """Projection readout for one reference (a, b over the analysed genes) on fixed expression inputs."""

    def __init__(self, ln_clock, groups, covariates=None):
        self.ln, self.groups, self.cov = ln_clock, np.asarray(groups), covariates

    def run(self, a, b, adjusted, groups=None):
        groups = self.groups if groups is None else groups
        out = {}
        for g in ("tumour", "normal"):
            m = groups == g
            x = self.ln[m] - self.ln[m].mean(axis=0)
            if adjusted:
                x = residualise(x, self.cov[g])
            z, rss, tss = project(x, a, b)
            out[g] = dict(z=z, rss=rss, tss=tss, F=1 - rss.sum() / tss.sum(), V=float(np.mean(np.abs(z) ** 2)), x=x)
        out["r"] = coupling(out["tumour"]["z"], out["normal"]["z"])
        return out


def split_plan(G, n_splits=50, seed=SEED):
    """Fixed random halvings of the gene positions (same plan for the clock genes and every control set)."""
    rng = np.random.default_rng([seed, 1])
    out = []
    for _ in range(n_splits):
        q = rng.permutation(G)
        out.append((np.sort(q[:G // 2]), np.sort(q[G // 2:])))
    return out


def split_projections(xt, xn, a, b, splits):
    """Tumour read from one half of the genes, normal from the other, both directions. Returns (2S, n) arrays.

    A patient-level offset of one gene shared by both tissues (germline eQTL, field effect) cannot couple the two
    readouts, because no gene enters both. A shared clock time couples them through the reference pattern.
    """
    ZT, ZN = [], []
    for A, B in splits:
        for P, Q in ((A, B), (B, A)):
            ZT.append(project(xt[:, P], a[P], b[P])[0])
            ZN.append(project(xn[:, Q], a[Q], b[Q])[0])
    return np.array(ZT), np.array(ZN)


def split_coupling(ZT, ZN, idx=None, perm=None):
    """Mean over splits of the complex correlation of tumour and normal split readouts (rows of ZT, ZN)."""
    if idx is not None:
        ZT, ZN = ZT[:, idx], ZN[:, idx]
    zt = ZT if perm is None else ZT[:, perm]
    zt, zn = zt - zt.mean(axis=1, keepdims=True), ZN - ZN.mean(axis=1, keepdims=True)
    r = (zt * np.conj(zn)).sum(axis=1) / np.sqrt((np.abs(zt) ** 2).sum(axis=1) * (np.abs(zn) ** 2).sum(axis=1))
    return r.mean()


def split_perm_p(ZT, ZN, rng, n, idx=None):
    if idx is not None:
        ZT, ZN = ZT[:, idx], ZN[:, idx]
    obs = abs(split_coupling(ZT, ZN))
    null = np.array([abs(split_coupling(ZT, ZN, perm=rng.permutation(ZT.shape[1]))) for _ in range(n)])
    return float((1 + np.sum(null >= obs - 1e-12)) / (n + 1)), null


def shuffled_reference(a, b, rng):
    amp = np.hypot(a, b)
    ph = rng.uniform(0, 2 * np.pi, len(a))
    return amp * np.cos(ph), amp * np.sin(ph)


def pair_perm_p(zt, zn, rng, n=N_PAIR_PERM):
    obs = abs(coupling(zt, zn))
    zt, zn = zt - zt.mean(), zn - zn.mean()
    den = np.sqrt(np.sum(np.abs(zt) ** 2) * np.sum(np.abs(zn) ** 2))
    null = np.array([abs(np.sum(zt[rng.permutation(len(zt))] * np.conj(zn))) / den for _ in range(n)])
    return float((1 + np.sum(null >= obs - 1e-12)) / (n + 1)), null


def boot_ci(stat, n_units, rng, n=N_BOOT):
    vals = np.array([stat(rng.integers(0, n_units, n_units)) for _ in range(n)])
    vals = vals[np.isfinite(vals)]
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def circ_boot_ci_hours(stat_complex, n_units, rng, n=N_BOOT):
    """CI for a shift: angles of bootstrap r centred on the observed angle, so the interval does not wrap."""
    obs = stat_complex(np.arange(n_units))
    d = np.array([np.angle(stat_complex(rng.integers(0, n_units, n_units)) / obs) for _ in range(n)])
    lo, hi = np.percentile(d, [2.5, 97.5])
    c = shift_hours(obs)
    return float(c - hi * H), float(c - lo * H)  # shift = -angle * H


# --------------------------------------------------------------------------- slides arm

def kuiper_v(p1, p2):
    """Two-sample Kuiper V for angles in [0, 2pi)."""
    allp = np.sort(np.concatenate([p1, p2]))
    f1 = np.searchsorted(np.sort(p1), allp, side="right") / len(p1)
    f2 = np.searchsorted(np.sort(p2), allp, side="right") / len(p2)
    return float(np.max(f1 - f2) + np.max(f2 - f1))


def resultant(p):
    return float(abs(np.mean(np.exp(1j * p))))


def slides_arm(data, rng, epochs=None):
    from objectives import FitConfig, fit
    genes = [g for g in SLIDES_PANEL if g in data.counts.index]
    x = data.ln_expr(genes)
    cfg = FitConfig(objective="cyclops_uniformity", seed=SLIDES_SEED)
    if epochs:
        cfg.epochs = epochs
    model, diag = fit(x, cfg)
    th = model.predict(x)
    t, n = data.tissue == "tumour", data.tissue == "normal"
    pt, pn = th[t], th[n]
    # tumour and normal columns are in patient order (tumours first, then normals, same order)
    assert (data.patient[t] == data.patient[n]).all()
    obs = dict(R_tumour=resultant(pt), R_normal=resultant(pn), kuiper_V=kuiper_v(pt, pn))
    obs["R_diff"] = obs["R_tumour"] - obs["R_normal"]
    paired = np.exp(1j * (pt - pn))
    obs["coupling_raw"] = float(abs(paired.mean()))
    null_raw = np.array([abs(np.mean(np.exp(1j * (pt[rng.permutation(len(pt))] - pn)))) for _ in range(N_PAIR_PERM)])
    obs["coupling_raw_p_pair"] = float((1 + np.sum(null_raw >= obs["coupling_raw"] - 1e-12)) / (N_PAIR_PERM + 1))
    rc = coupling(np.exp(1j * pt), np.exp(1j * pn))
    obs["coupling_centred"] = float(abs(rc))
    obs["coupling_centred_p_pair"], _ = pair_perm_p(np.exp(1j * pt), np.exp(1j * pn), rng)
    # primary slides coupling (amended before the real run): centred complex correlation, the larger of the
    # direct and the reflected pairing, so a fit that runs time the opposite way in one tissue is not penalised
    wt, wn = np.exp(1j * pt) - np.exp(1j * pt).mean(), np.exp(1j * pn) - np.exp(1j * pn).mean()
    den = np.sqrt(np.sum(np.abs(wt) ** 2) * np.sum(np.abs(wn) ** 2))
    stat = lambda w: max(abs(np.sum(w * np.conj(wn))), abs(np.sum(w * wn))) / den
    obs["coupling"] = float(stat(wt))
    null = np.array([stat(wt[rng.permutation(len(wt))]) for _ in range(N_PAIR_PERM)])
    obs["coupling_p_pair"] = float((1 + np.sum(null >= obs["coupling"] - 1e-12)) / (N_PAIR_PERM + 1))
    sw = []
    for _ in range(N_SWAP):
        s = rng.random(len(pt)) < 0.5
        a, b = np.where(s, pn, pt), np.where(s, pt, pn)
        sw.append((resultant(a) - resultant(b), kuiper_v(a, b)))
    sw = np.array(sw)
    obs["R_diff_p_swap"] = float((1 + np.sum(np.abs(sw[:, 0]) >= abs(obs["R_diff"]) - 1e-12)) / (N_SWAP + 1))
    obs["kuiper_V_p_swap"] = float((1 + np.sum(sw[:, 1] >= obs["kuiper_V"] - 1e-12)) / (N_SWAP + 1))
    obs["genes"] = len(genes)
    obs["collapsed"] = bool(diag.get("collapsed_R_above_0_999"))
    obs["train_resultant_R"] = float(diag.get("train_resultant_R"))
    return obs, th


# --------------------------------------------------------------------------- analysis

def covariate_builder(data):
    """Within-tissue covariates: log library size + composition and cell-cycle scores (README)."""
    present = {k: [g for g in v if g in data.counts.index] for k, v in MARKERS.items()}
    ln = {k: data.ln_expr(genes) for k, genes in present.items()}

    def build(groups):
        cols = [np.log(data.libsize)]
        sc = {}
        for k in present:
            sc[k] = scores(ln[k], groups)
            cols.append(sc[k])
        cov = np.column_stack(cols)
        return cov, sc
    return build, present


CLOCK_EXCLUDE = {"ARNTL", "ARNTL2", "CLOCK", "NPAS2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2",
                 "RORA", "RORB", "RORC", "DBP", "TEF", "HLF", "NFIL3", "BHLHE40", "BHLHE41", "CIART", "CSNK1D",
                 "CSNK1E", "TIMELESS", "TIPIN", "FBXL3", "FBXL21", "KLF15"}


def control_genes(data, clock_genes):
    """Non-clock protein-coding genes expressed like the clock genes (mean count >= 10 in both tissues, mean ln
    expression inside the clock genes' range)."""
    t = data.tissue == "tumour"
    c = data.counts
    ok = (c.loc[:, t].mean(axis=1) >= MIN_MEAN_COUNT) & (c.loc[:, ~t].mean(axis=1) >= MIN_MEAN_COUNT)
    lnm = np.log(c.div(data.sf, axis=1) + 1).mean(axis=1)
    lo, hi = lnm[clock_genes].min(), lnm[clock_genes].max()
    cand = [g for g in c.index[ok & (lnm >= lo) & (lnm <= hi)] if g not in CLOCK_EXCLUDE and g not in clock_genes]
    return cand


def analyse(data, ref, rng, label="epidermis", full=True):
    genes = [g for g in ref.index if g in data.counts.index]
    means = {g: data.counts.loc[genes, data.tissue == g].mean(axis=1) for g in ("tumour", "normal")}
    keep = [g for g in genes if means["tumour"][g] >= MIN_MEAN_COUNT and means["normal"][g] >= MIN_MEAN_COUNT]
    dropped = sorted(set(ref.index) - set(keep))
    a, b = ref.loc[keep, "a_ln"].to_numpy(), ref.loc[keep, "b_ln"].to_numpy()
    G = len(keep)
    ln = data.ln_expr(keep)
    build, present = covariate_builder(data)
    _, sc = build(data.tissue)
    splits = split_plan(G)
    cand = control_genes(data, keep)
    n_pp = N_PAIR_PERM if full else 999
    n_sh = N_REF_SHUFFLE if full else 200
    n_ctl = N_CONTROL_SETS if full else 100
    nb = N_BOOT if full else 999

    def readout_for(groups, ln_=ln):
        cov, _ = build(groups)
        return Readout(ln_, groups, {g: cov[groups == g] for g in ("tumour", "normal")})

    base = readout_for(data.tissue)
    t = data.tissue == "tumour"
    nm = np.mean([sc[k][t] for k in NON_MALIGNANT], axis=0)
    low_purity = nm > np.median(nm)
    res = dict(reference=label, genes=keep, dropped=dropped, markers_present={k: len(v) for k, v in present.items()},
               control_candidates=len(cand))
    rows, nulls = [], {}
    shuffles = [shuffled_reference(a, b, rng) for _ in range(n_sh)]
    control_sets = [(rng.choice(cand, G, replace=False), rng.permutation(G)) for _ in range(n_ctl)]
    for adjusted in (True, False):
        tag = "adjusted" if adjusted else "unadjusted"
        o = base.run(a, b, adjusted)
        xt, xn = o["tumour"]["x"], o["normal"]["x"]
        zt, zn = o["tumour"]["z"], o["normal"]["z"]
        n = len(zt)
        # primary coupling: split-gene readouts
        ZT, ZN = split_projections(xt, xn, a, b, splits)
        R = split_coupling(ZT, ZN)
        p_split, null_split = split_perm_p(ZT, ZN, rng, n_pp)
        # specificity: the same statistic on random non-clock gene sets carrying the reference pattern
        ctl = []
        for cg, order in control_sets:
            q = readout_for(data.tissue, data.ln_expr(list(cg))).run(a[order], b[order], adjusted)
            cZT, cZN = split_projections(q["tumour"]["x"], q["normal"]["x"], a[order], b[order], splits)
            ctl.append(abs(split_coupling(cZT, cZN)))
        ctl = np.array(ctl)
        # same-gene coupling (information: inflated by shared per-gene offsets)
        p_same, _ = pair_perm_p(zt, zn, rng, n_pp)
        # reference fit (gate) against shuffled references
        sh = []
        for sa, sb in shuffles:
            q = base.run(sa, sb, adjusted)
            sh.append((q["normal"]["F"], q["tumour"]["F"], q["normal"]["V"], q["tumour"]["V"]))
        sh = np.array(sh)
        pr = lambda col, v: float((1 + np.sum(sh[:, col] >= v - 1e-12)) / (len(sh) + 1))
        E_t = o["tumour"]["V"] - np.median(sh[:, 3])
        E_n = o["normal"]["V"] - np.median(sh[:, 2])

        def f_ratio(idx):
            ft = 1 - o["tumour"]["rss"][idx].sum() / o["tumour"]["tss"][idx].sum()
            fn = 1 - o["normal"]["rss"][idx].sum() / o["normal"]["tss"][idx].sum()
            return ft / fn

        def e_ratio(idx):
            et = np.mean(np.abs(zt[idx] - zt[idx].mean()) ** 2) - np.median(sh[:, 3])
            en = np.mean(np.abs(zn[idx] - zn[idx].mean()) ** 2) - np.median(sh[:, 2])
            return et / en if en > 0 else np.nan

        row = dict(reference=label, analysis=tag, genes=G,
                   r_split=float(abs(R)), p_pair_split=p_split,
                   r_split_ci=boot_ci(lambda i: abs(split_coupling(ZT, ZN, idx=i)), n, rng, nb),
                   p_genes=float((1 + np.sum(ctl >= abs(R) - 1e-12)) / (len(ctl) + 1)),
                   control_r_split_median=float(np.median(ctl)), control_r_split_q95=float(np.percentile(ctl, 95)),
                   null_r_split_median=float(np.median(null_split)),
                   shift_h=shift_hours(R), shift_h_ci=circ_boot_ci_hours(lambda i: split_coupling(ZT, ZN, idx=i), n, rng, nb),
                   abs_r_same_gene=float(abs(o["r"])), p_pair_same_gene=p_same,
                   F_normal=float(o["normal"]["F"]), p_ref_F_normal=pr(0, o["normal"]["F"]),
                   F_tumour=float(o["tumour"]["F"]), p_ref_F_tumour=pr(1, o["tumour"]["F"]),
                   shuffled_F_normal_median=float(np.median(sh[:, 0])),
                   F_ratio=float(o["tumour"]["F"] / o["normal"]["F"]), F_ratio_ci=boot_ci(f_ratio, n, rng, nb),
                   E_tumour=float(E_t), E_normal=float(E_n),
                   E_ratio=float(E_t / E_n) if E_n > 0 else np.nan, E_ratio_ci=boot_ci(e_ratio, n, rng, nb))
        # within-patient label swap for tumour-normal contrasts (F difference, log V ratio)
        sw = []
        for _ in range(N_SWAP if full else 99):
            s_ = rng.random(n) < 0.5
            groups = data.tissue.copy()
            idx_t, idx_n = np.where(t)[0], np.where(~t)[0]
            groups[idx_t[s_]], groups[idx_n[s_]] = "normal", "tumour"
            q = readout_for(groups).run(a, b, adjusted)
            sw.append((q["tumour"]["F"] - q["normal"]["F"], np.log(q["tumour"]["V"] / q["normal"]["V"])))
        sw = np.array(sw)
        dF, dV = o["tumour"]["F"] - o["normal"]["F"], np.log(o["tumour"]["V"] / o["normal"]["V"])
        row["F_diff_p_swap"] = float((1 + np.sum(np.abs(sw[:, 0]) >= abs(dF) - 1e-12)) / (len(sw) + 1))
        row["logV_ratio"] = float(dV)
        row["logV_ratio_p_swap"] = float((1 + np.sum(np.abs(sw[:, 1]) >= abs(dV) - 1e-12)) / (len(sw) + 1))
        # purity split (tumour non-malignant score from unadjusted composition)
        for name, m in (("low_purity", low_purity), ("high_purity", ~low_purity)):
            idx = np.where(m)[0]
            row[f"r_split_{name}"] = float(abs(split_coupling(ZT, ZN, idx=idx)))
            row[f"p_pair_split_{name}"], _ = split_perm_p(ZT, ZN, rng, n_pp, idx=idx)
        il, ih = np.where(low_purity)[0], np.where(~low_purity)[0]
        row["r_split_purity_diff_ci"] = boot_ci(
            lambda _: abs(split_coupling(ZT, ZN, idx=rng.choice(il, len(il))))
            - abs(split_coupling(ZT, ZN, idx=rng.choice(ih, len(ih)))), 1, rng, nb)
        rows.append(row)
        nulls[tag] = dict(pair_split=null_split, shuffled=sh, control=ctl, swap=sw)
        if adjusted:
            res["projections"] = pd.DataFrame({
                "patient": data.patient[t], "z_tumour_re": zt.real, "z_tumour_im": zt.imag,
                "z_normal_re": zn.real, "z_normal_im": zn.imag, "non_malignant_score": nm,
                "low_purity_half": low_purity})
    res["rows"] = rows
    res["nulls"] = nulls
    res["scores"] = sc
    return res


def decide(primary_rows, slides):
    adj = next(r for r in primary_rows if r["analysis"] == "adjusted")
    una = next(r for r in primary_rows if r["analysis"] == "unadjusted")
    checks = []
    G = adj["p_ref_F_normal"] <= 0.01
    checks.append(("G normal breast follows the reference (adjusted F_normal vs shuffled, p <= 0.01)", G,
                   adj["p_ref_F_normal"]))
    C_adj = adj["p_pair_split"] <= 0.01 and adj["p_genes"] <= 0.05
    C_una = una["p_pair_split"] <= 0.01 and una["p_genes"] <= 0.05
    checks.append(("C adjusted: split coupling p_pair <= 0.01 and above random gene sets p <= 0.05", C_adj,
                   f"{adj['p_pair_split']:.4g} / {adj['p_genes']:.4g}"))
    checks.append(("C unadjusted: split coupling p_pair <= 0.01 and above random gene sets p <= 0.05", C_una,
                   f"{una['p_pair_split']:.4g} / {una['p_genes']:.4g}"))
    if not G:
        verdict = "UNREADABLE"
    elif C_adj and C_una:
        verdict = "COUPLED"
    elif adj["p_pair_split"] > 0.05:
        verdict = "NOT COUPLED"
    else:
        verdict = "UNRESOLVED"
    # B (amended after the synthetic check, before the real run): the slides arm reports a tumour-normal
    # difference (Kuiper V) and a coupling in every synthetic truth, so on this question it cannot discriminate.
    # The readout is better on this question only if it reaches a controlled positive answer (COUPLED).
    checks.append(("slides arm: Kuiper V tumour vs normal, label-swap p (information; positive in every synthetic truth)",
                   slides["kuiper_V_p_swap"] <= 0.01, slides["kuiper_V_p_swap"]))
    checks.append(("slides arm: coupling p_pair (information; positive in every synthetic truth)",
                   slides["coupling_p_pair"] <= 0.01, slides["coupling_p_pair"]))
    if verdict == "COUPLED":
        better = "BETTER (controlled positive answer; the slides arm cannot discriminate)"
    elif verdict == "NOT COUPLED":
        better = "PARTIAL (controlled negative: disrupted or too little time spread, not separable)"
    else:
        better = "NOT BETTER (no controlled answer)"
    checks.append(("B better than the slides model on this question", verdict == "COUPLED", better))
    return verdict, better, checks


# --------------------------------------------------------------------------- synthetic

def synthetic(truth="coupled", seed=7, n=113, ref=None):
    """Pairs with operation times uniform 08:00-17:00 and epidermis rhythms; markers and background genes."""
    rng = np.random.default_rng(seed)
    ref = load_reference() if ref is None else ref
    a, b = ref.a_ln.to_numpy(), ref.b_ln.to_numpy()
    t = rng.uniform(8, 17, n) / H
    theta = {"normal": t + 2 / H, "tumour": t + 3 / H}
    kappa = {"normal": 1.0, "tumour": 1.0}
    if truth == "damped":
        kappa["tumour"] = 0.3
    if truth == "disrupted":
        theta["tumour"] = rng.uniform(0, 2 * np.pi, n)
    marker_genes = sorted({g for v in MARKERS.values() for g in v} | set(SLIDES_PANEL))
    marker_genes = [g for g in marker_genes if g not in ref.index]
    bg = [f"BG{i}" for i in range(400)]
    genes = list(ref.index) + marker_genes + bg
    cols, tissue, patient, comp = {}, [], [], {}
    comp_load = rng.normal(0, 0.15, len(ref))  # composition also moves clock genes (per tissue, non-rhythmic)
    eqtl = rng.normal(0, 0.3, (n, len(genes)))  # per-patient, per-gene offsets shared by both tissues
    shared = rng.normal(0, 1, n)[:, None] * rng.normal(0, 0.1, len(genes))[None, :]  # generic patient factor
    for k in ("tumour", "normal"):
        base = rng.normal(6, 1, len(genes))
        c = rng.normal(0, 1, n)
        rh = kappa[k] * (np.cos(theta[k])[:, None] * a + np.sin(theta[k])[:, None] * b)
        logmu = base[None, :] + rng.normal(0, 0.25, (n, len(genes))) + eqtl + shared
        logmu[:, :len(ref)] += rh + c[:, None] * comp_load
        logmu[:, len(ref):len(ref) + len(marker_genes)] += c[:, None] * 0.5
        logmu += rng.normal(0, 0.2, n)[:, None]  # depth
        y = rng.poisson(np.exp(logmu))
        for i in range(n):
            cols[f"{k}_{i}"] = y[i]
        tissue += [k] * n
        patient += [f"P{i}" for i in range(n)]
    counts = pd.DataFrame(cols, index=genes)
    sf, _ = size_factors(counts)
    return Data(counts, tissue, patient, counts.sum(axis=0).to_numpy(), sf, dict(synthetic=truth))


# --------------------------------------------------------------------------- run

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_commit():
    try:
        out = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True, check=True)
        dirty = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain", "--", str(HERE)],
                               capture_output=True, text=True, check=True).stdout.strip()
        return out.stdout.strip() + ("-dirty" if dirty else "")
    except Exception as e:  # noqa: BLE001
        return f"unavailable: {e}"


def flat(rows):
    out = []
    for r in rows:
        r = dict(r)
        for k in list(r):
            if isinstance(r[k], tuple):
                r[k + "_low"], r[k + "_high"] = r.pop(k)
        out.append(r)
    return pd.DataFrame(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=["tcga", "synthetic"], required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--quick", action="store_true", help="fewer null draws (software checks only)")
    ap.add_argument("--slides-epochs", type=int, default=None, help="software checks only")
    args = ap.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    full = not args.quick
    ref_epi, ref_der = load_reference("epidermis"), load_reference("dermis")
    datasets = {}
    if args.source == "tcga":
        datasets["tcga"] = load_tcga()
    else:
        for truth in ("coupled", "damped", "disrupted"):
            datasets[truth] = synthetic(truth, ref=ref_epi)
    summary, decisions = [], []
    for name, data in datasets.items():
        rng = np.random.default_rng(SEED)
        prim = analyse(data, ref_epi, rng, "epidermis", full)
        sens = analyse(data, ref_der, rng, "dermis", full)
        slides, theta = slides_arm(data, rng, args.slides_epochs)
        verdict, better, checks = decide(prim["rows"], slides)
        tab = flat(prim["rows"] + sens["rows"])
        tab.insert(0, "dataset", name)
        summary.append(tab)
        dec = pd.DataFrame(checks, columns=["check", "passes", "value"])
        dec.insert(0, "dataset", name)
        decisions.append(pd.concat([dec, pd.DataFrame([dict(dataset=name, check="VERDICT", passes=None, value=verdict),
                                                       dict(dataset=name, check="SLIDES COMPARISON", passes=None,
                                                            value=better)])]))
        pd.DataFrame([slides]).assign(dataset=name).to_csv(args.out / f"slides_arm_{name}.tsv", sep="\t", index=False)
        proj = prim["projections"].assign(slides_phase_tumour_h=theta[data.tissue == "tumour"] * H,
                                          slides_phase_normal_h=theta[data.tissue == "normal"] * H)
        proj.to_csv(args.out / f"projections_{name}.tsv", sep="\t", index=False)
        samples = pd.DataFrame(dict(barcode=data.counts.columns, patient=data.patient, tissue=data.tissue,
                                    libsize=data.libsize, size_factor=data.sf,
                                    **{f"score_{k}": v for k, v in prim["scores"].items()}))
        samples.to_csv(args.out / f"samples_{name}.tsv", sep="\t", index=False)
        for tag, nl in prim["nulls"].items():
            pd.DataFrame(nl["shuffled"], columns=["F_normal", "F_tumour", "V_normal", "V_tumour"]).to_csv(
                args.out / f"null_shuffled_reference_{name}_{tag}.tsv", sep="\t", index=False)
            pd.DataFrame(dict(r_split=nl["control"])).to_csv(
                args.out / f"null_control_genes_{name}_{tag}.tsv", sep="\t", index=False)
        print(f"== {name}: {verdict}; {better}")
        print(tab[["reference", "analysis", "r_split", "p_pair_split", "p_genes", "control_r_split_median",
                   "abs_r_same_gene", "shift_h", "F_normal", "p_ref_F_normal", "F_tumour", "F_ratio", "E_ratio",
                   "r_split_low_purity", "r_split_high_purity"]].round(4).to_string(index=False))
        print(pd.DataFrame([slides]).round(4).to_string(index=False))
        info = {k: v for k, v in data.info.items() if k != "file_sha256"}
        print("genes:", prim["genes"], "dropped:", prim["dropped"], "info:", info)
    pd.concat(summary).to_csv(args.out / "summary.tsv", sep="\t", index=False)
    pd.concat(decisions).to_csv(args.out / "decision.tsv", sep="\t", index=False)
    cfg = dict(command=" ".join([sys.executable] + sys.argv), git_commit=git_commit(), seed=SEED,
               slides_seed=SLIDES_SEED, source=args.source, quick=args.quick, slides_epochs=args.slides_epochs,
               draws=dict(pair_perm=N_PAIR_PERM, ref_shuffle=N_REF_SHUFFLE, boot=N_BOOT, swap=N_SWAP),
               min_mean_count=MIN_MEAN_COUNT, markers=MARKERS,
               code_sha256={p.name: sha256(p) for p in [Path(__file__), EXT / "timed_objectives/objectives.py",
                                                        REPO / "slides_reproduction/census_cyclops/model.py"]},
               reference_sha256=sha256(REFERENCE),
               inputs_sha256=({"pairs": sha256(PAIRS), "tpm_match": sha256(TPM_MATCH),
                               "gdc_files": datasets["tcga"].info["file_sha256"]} if args.source == "tcga" else None),
               python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__,
               verdicts={n: d[d.check == "VERDICT"].value.iloc[0] for n, d in zip(datasets, decisions)})
    (args.out / "run_config.json").write_text(json.dumps(cfg, indent=2, default=str))


if __name__ == "__main__":
    main()
