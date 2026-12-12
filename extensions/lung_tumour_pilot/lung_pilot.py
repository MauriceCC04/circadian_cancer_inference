"""Lung tumour pilot: reference-anchored clock readout in Kras lung tumours vs remaining lung (GSE194097).

Design, gates and contrasts are fixed in README.md (written before any expression value was loaded).
Model on y = ln(TPM + 1), per group k (tissue x light) with known ZT:

    y_gs = m_gk + kappa_k * (a_g cos(t_s - d_k) + b_g sin(t_s - d_k)) + e_gs,   e_gs ~ N(0, s_g^2)

a_g, b_g from a cosinor on the Zhang 2014 lung RNA-seq time course (GSE54651, ln(FPKM + 1), CT read
as ZT). m_g and s_g are profiled out (s_g shrunk toward the median variance); kappa and d by grid.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import bulk_model as bm  # noqa: E402

H = bm.H
GRID = bm.GRID
KAPPAS = np.round(np.arange(0.0, 3.01, 0.05), 2)
SHIFTS = np.arange(-12.0, 12.0, 0.25)  # full circle (v1 used -6..6 and hit the edge under jetlag)
CCD_GENES = ["Arntl", "Npas2", "Clock", "Cry1", "Cry2", "Nr1d1", "Nr1d2", "Per1", "Per2", "Per3", "Dbp", "Tef"]
MARKERS = {"epithelium": ["Sftpc", "Epcam"], "immune": ["Ptprc"], "endothelium": ["Pecam1"], "fibroblast": ["Col1a1"]}
ALIASES = {"Bmal1": "Arntl", "Bmal2": "Arntl2"}
NU = 4.0  # prior degrees of freedom for variance shrinkage


# ----------------------------------------------------------------------------- data
def read_series_samples(path):
    """GSM order and sample characteristics from a GEO series matrix."""
    rows = {}
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith(("!Sample_geo_accession", "!Sample_characteristics_ch1", "!Sample_description",
                                "!Sample_title")):
                k, *v = [c.strip().strip('"') for c in line.rstrip("\n").split("\t")]
                rows.setdefault(k, []).append(v)
    acc = rows["!Sample_geo_accession"][0]
    meta = pd.DataFrame({"gsm": acc})
    for row in rows["!Sample_characteristics_ch1"]:
        key = row[0].split(":")[0]
        meta[key] = [r.rsplit(":", 1)[1].strip() if ":" in r else r for r in row]  # keys can contain ':'
    descs = rows["!Sample_description"]
    label = [r for r in descs if all(("LIGHT" in v or "DARK" in v) for v in r)]
    meta["description"] = (label or descs)[0]
    rep = [r for r in descs if all(v.lower().startswith("replicate") for v in r)]
    if rep:
        meta["replicate"] = rep[0]
    return meta


def load_pariollaud(xlsx, matrix):
    meta = read_series_samples(matrix)
    tissue_col = [c for c in meta.columns if c.startswith("tissue")][0]
    light_col = [c for c in meta.columns if c.startswith("chronic jetlag")][0]
    zt_col = [c for c in meta.columns if c.startswith("time of sample")][0]
    meta = pd.DataFrame({
        "gsm": meta.gsm,
        "tissue": np.where(meta[tissue_col].str.contains("tumor"), "tumour", "lung"),
        "light": np.where(meta[light_col].str.upper().str.startswith("CJL"), "CJL", "LD"),
        "zt": meta[zt_col].str.extract(r"ZT(\d+)", expand=False).astype(float),
        "replicate": meta["replicate"] if "replicate" in meta else meta.description,
        "description": meta.description,
    })
    raw = pd.read_excel(xlsx, header=None, engine="openpyxl")
    header = raw.iloc[0].tolist()
    if len(header) - 1 != len(meta):
        raise ValueError(f"{len(header) - 1} expression columns vs {len(meta)} samples in the series matrix")
    # columns follow the GEO sample order; check each header against the sample description
    for h, d in zip(header[1:], meta.description):
        if str(h).strip() != str(d).strip():
            raise ValueError(f"column {h!r} does not match sample description {d!r}")
    tpm = raw.iloc[1:].set_index(0)
    tpm.columns = meta.gsm
    tpm.index = tpm.index.astype(str)
    tpm = tpm.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    tpm = tpm.groupby(level=0).sum()
    meta["group"] = meta.tissue + "_" + meta.light
    counts = meta.groupby(["group", "zt"]).size()
    if len(counts) != 8 or set(counts) != {2, 6}:
        raise ValueError(f"unexpected design:\n{counts}")
    return tpm, meta.set_index("gsm")


def load_zhang_rnaseq(quant, mapping):
    q = pd.read_csv(quant, sep="\t", index_col=0)
    mp = pd.read_csv(mapping, sep="\t")
    mp.columns = ["ensembl", "symbol"]
    mp = mp.dropna().drop_duplicates("ensembl").set_index("ensembl").symbol
    q.index = q.index.str.split(".").str[0]
    sym = mp.reindex(q.index)
    info = dict(ids=int(len(q)), mapped=int(sym.notna().sum()))
    q = q[sym.notna().to_numpy()]
    q.index = sym.dropna().to_numpy()
    # current Ensembl renamed Arntl/Arntl2 to Bmal1/Bmal2; GSE194097 and the arrays use the old names
    q = q.rename(index=ALIASES).groupby(level=0).sum()
    hours = np.array([float(c.split("CT")[1]) for c in q.columns]) % 24
    return q, hours, info


def load_zhang_arrays(matrix, annot, tissue="Lun"):
    """Zhang 2014 arrays (log2 RMA) for one tissue, collapsed to symbols by the most variable probe."""
    titles, rows_begin = None, None
    with gzip.open(matrix, "rt", errors="replace") as fh:
        for i, line in enumerate(fh):
            if line.startswith("!Sample_title"):
                titles = [c.strip().strip('"') for c in line.rstrip("\n").split("\t")[1:]]
            if line.startswith("!series_matrix_table_begin"):
                rows_begin = i + 1
                break
    table = pd.read_csv(matrix, sep="\t", skiprows=rows_begin, index_col=0, comment="!")
    table.columns = titles
    keep = [c for c in titles if c.startswith(tissue + "_")] if tissue else titles
    table = table[keep]
    ann = pd.read_csv(annot, sep="\t", skiprows=_annot_skip(annot), index_col=0, usecols=[0, 2], dtype=str)
    sym = ann.iloc[:, 0].reindex(table.index.astype(str))
    ok = sym.notna() & ~sym.fillna("").str.contains("///")
    t = table[ok.to_numpy()]
    t.index = sym[ok].to_numpy()
    t = t.assign(_v=t.var(axis=1)).sort_values("_v").groupby(level=0).tail(1).drop(columns="_v")
    return t


def _annot_skip(path):
    with gzip.open(path, "rt", errors="replace") as fh:
        for i, line in enumerate(fh):
            if line.startswith("ID\t"):
                return i
    return 0


def ubiquity(matrix, annot, min_r2=0.5):
    """Number of the 12 Zhang array tissues in which each symbol is rhythmic (cosinor partial R^2 >= min_r2)."""
    allt = load_zhang_arrays(matrix, annot, tissue=None)
    tissues = sorted({c.split("_")[0] for c in allt.columns})
    count = pd.Series(0, index=allt.index)
    for t in tissues:
        cols = [c for c in allt.columns if c.startswith(t + "_")]
        hrs = np.array([float(c.split("CT")[1]) for c in cols]) % 24
        r = bm.cosinor_reference(allt[cols].to_numpy(), hrs, log_base=2)
        count += (r["partial_r2"] >= min_r2).astype(int)
    return count, tissues


# ----------------------------------------------------------------------------- Gaussian model on ln TPM
def _profile(Y, rh):
    """Y (n, G), rh (n, G) rhythm; profile out m_g and shrunk s_g. Returns log-likelihood and parts."""
    R = Y - rh
    m = R.mean(axis=0)
    ss = ((R - m) ** 2).sum(axis=0)
    n = Y.shape[0]
    return m, ss, n


def _loglik(ss, n, s0):
    var = (ss + NU * s0) / (n + NU)
    return float((-0.5 * n * np.log(var) - 0.5 * ss / var).sum())


def fit_group(Y, theta, a, b, fit_shift=True, s0=None):
    """Known-time fit: kappa and shift by grid. Returns dict with kappa, shift_h, gain (ll - ll at kappa 0)."""
    n = Y.shape[0]
    _, ss0, _ = _profile(Y, np.zeros_like(Y))
    s0 = np.median(ss0 / max(n - 1, 1)) if s0 is None else s0
    ll0 = _loglik(ss0, n, s0)
    shifts = SHIFTS if fit_shift else np.array([0.0])
    best = (-np.inf, 0.0, 0.0)
    prof = np.empty((len(KAPPAS), len(shifts)))
    for j, d in enumerate(shifts):
        base = bm.rhythm(a, b, theta, 1.0, d / H)  # (n, G) at kappa 1
        for i, k in enumerate(KAPPAS):
            _, ss, _ = _profile(Y, k * base)
            prof[i, j] = _loglik(ss, n, s0)
    i, j = np.unravel_index(np.argmax(prof), prof.shape)
    return dict(kappa=float(KAPPAS[i]), shift_h=float(shifts[j]), gain=float(prof[i, j] - ll0), s0=float(s0),
                profile=prof)


def rotation_null(Y, theta, a, b, n_draws, rng, fit_shift=True):
    amp = np.hypot(a, b)
    gains = np.empty(n_draws)
    for r in range(n_draws):
        ph = rng.uniform(0, 2 * np.pi, len(a))
        gains[r] = fit_group(Y, theta, amp * np.cos(ph), amp * np.sin(ph), fit_shift)["gain"]
    return gains


def phase_posterior(Y_tr, theta_tr, y_te, a, b):
    """Baselines, variances and kappa from training samples (known ZT, d = 0); posterior over GRID."""
    f = fit_group(Y_tr, theta_tr, a, b, fit_shift=False)
    rh_tr = f["kappa"] * bm.rhythm(a, b, theta_tr)
    m, ss, n = _profile(Y_tr, rh_tr)
    var = (ss + NU * f["s0"]) / (n + NU)
    rh = f["kappa"] * bm.rhythm(a, b, GRID)  # (grid, G)
    ll = -0.5 * (((y_te[None, :] - m[None, :] - rh) ** 2) / var[None, :]).sum(axis=1)
    p = np.exp(ll - ll.max())
    return p / p.sum(), f["kappa"]


def ccd(Y, ref_corr):
    """Clock correlation distance (Shilts et al. 2018): Euclidean distance between the lower triangles
    of the Spearman correlation matrices of the CCD genes (Y: samples x genes)."""
    r = pd.DataFrame(Y).rank().corr().to_numpy()
    il = np.tril_indices_from(r, -1)
    return float(np.sqrt(np.nansum((r[il] - ref_corr[il]) ** 2)))


# ----------------------------------------------------------------------------- analysis
def run(tpm, meta, ref, genes_primary, gene_sets, ccd_ref, args, rng):
    y_all = np.log(tpm + 1.0)
    out = {}
    groups = ["lung_LD", "tumour_LD", "lung_CJL", "tumour_CJL"]
    fits, rows = {}, []
    for gs_name, genes in gene_sets.items():
        a = ref.loc[genes, "a_ln"].to_numpy(float)
        b = ref.loc[genes, "b_ln"].to_numpy(float)
        for g in groups:
            sel = meta.group == g
            Y = y_all.loc[genes, meta.index[sel]].T.to_numpy(float)
            th = meta.zt[sel].to_numpy(float) / H
            f = fit_group(Y, th, a, b)
            null = rotation_null(Y, th, a, b, args.n_null if gs_name == "primary" else args.n_null_sens, rng)
            p = float((np.sum(null >= f["gain"]) + 1) / (len(null) + 1))
            fits[(gs_name, g)] = f
            rows.append(dict(gene_set=gs_name, group=g, samples=int(sel.sum()), genes=len(genes),
                             kappa=f["kappa"], shift_h=f["shift_h"], gain=f["gain"],
                             null_median_gain=float(np.median(null)), rotation_p=p))
    fit_tab = pd.DataFrame(rows)

    # phase readout, leave one sample out within group (primary genes)
    a = ref.loc[genes_primary, "a_ln"].to_numpy(float)
    b = ref.loc[genes_primary, "b_ln"].to_numpy(float)
    prows = []
    for g in groups:
        idx = meta.index[meta.group == g]
        Y = y_all.loc[genes_primary, idx].T.to_numpy(float)
        th = meta.zt[idx].to_numpy(float) / H
        for i, s in enumerate(idx):
            tr = np.arange(len(idx)) != i
            p, k = phase_posterior(Y[tr], th[tr], Y[i], a, b)
            mp, cm, sd = bm.posterior_summary(p[None, :])
            prows.append(dict(gsm=s, group=g, zt=meta.zt[s], phase_map=float(mp[0]), phase_mean=float(cm[0]),
                              phase_sd=float(sd[0]), error_h=float(abs(bm.wrap_h(cm[0] - meta.zt[s]))),
                              kappa_train=k))
    phase_tab = pd.DataFrame(prows)

    # bootstraps for contrasts A (tumour vs lung, LD) and B (CJL vs LD per tissue), primary genes
    def boot_fit(g, genes, resample_samples, resample_genes):
        sel = meta.index[meta.group == g]
        if resample_samples:  # within ZT
            sel = np.concatenate([rng.choice(sel[meta.zt[sel] == z], (meta.zt[sel] == z).sum())
                                  for z in sorted(meta.zt[sel].unique())])
        gg = list(rng.choice(genes, len(genes))) if resample_genes else genes
        Y = y_all.loc[gg, sel].T.to_numpy(float)
        th = meta.zt[sel].to_numpy(float) / H
        return fit_group(Y, th, ref.loc[gg, "a_ln"].to_numpy(float), ref.loc[gg, "b_ln"].to_numpy(float))

    crows = []
    for gs_name, genes in gene_sets.items():
        for label, g1, g0 in [("A_tumour_vs_lung_LD", "tumour_LD", "lung_LD"),
                              ("B_lung_CJL_vs_LD", "lung_CJL", "lung_LD"),
                              ("B_tumour_CJL_vs_LD", "tumour_CJL", "tumour_LD"),
                              ("tumour_vs_lung_CJL", "tumour_CJL", "lung_CJL")]:
            f1, f0 = fits[(gs_name, g1)], fits[(gs_name, g0)]
            ratio = f1["kappa"] / f0["kappa"] if f0["kappa"] > 0 else np.nan
            dshift = float(bm.wrap_h(f1["shift_h"] - f0["shift_h"]))
            res = dict(gene_set=gs_name, contrast=label, kappa_ratio=ratio, shift_diff_h=dshift)
            for mode, (rs, rg) in {"samples": (True, False), "genes": (False, True)}.items():
                n_boot = args.n_boot if gs_name == "primary" else args.n_boot_sens
                rr, dd = [], []
                for _ in range(n_boot):
                    b1, b0 = boot_fit(g1, genes, rs, rg), boot_fit(g0, genes, rs, rg)
                    rr.append(b1["kappa"] / b0["kappa"] if b0["kappa"] > 0 else np.nan)
                    dd.append(bm.wrap_h(b1["shift_h"] - b0["shift_h"]))
                rr = np.array(rr, float)
                res[f"ratio_ci_{mode}"] = [float(np.nanpercentile(rr, 2.5)), float(np.nanpercentile(rr, 97.5))]
                res[f"shift_ci_{mode}"] = [float(np.percentile(dd, 2.5)), float(np.percentile(dd, 97.5))]
                res[f"ratio_nan_{mode}"] = float(np.mean(~np.isfinite(rr)))
            crows.append(res)
    contrast_tab = pd.DataFrame(crows)

    # CCD baseline (authors' readout) per group
    ccd_genes = [g for g in CCD_GENES if g in y_all.index]
    ccd_rows = []
    for g in groups + ["tumour_all", "lung_all"]:
        sel = meta.index[meta.group == g] if not g.endswith("_all") else meta.index[meta.tissue == g.split("_")[0]]
        ccd_rows.append(dict(group=g, samples=len(sel),
                             ccd=ccd(y_all.loc[ccd_genes, sel].T.to_numpy(float), ccd_ref)))
    ccd_tab = pd.DataFrame(ccd_rows)

    # composition markers and sex marker per sample
    comp = pd.DataFrame(index=meta.index)
    for name, genes in MARKERS.items():
        present = [g for g in genes if g in y_all.index]
        comp[name] = y_all.loc[present].mean(axis=0) if present else np.nan
    for g in ("Xist", "Ddx3y", "Kdm5d"):
        if g in y_all.index:
            comp[g] = y_all.loc[g]
    comp = comp.join(meta[["group", "zt", "description"]])
    return fit_tab, phase_tab, contrast_tab, ccd_tab, comp


def decide(fit_tab, phase_tab, contrast_tab):
    f = fit_tab[fit_tab.gene_set == "primary"].set_index("group")
    lung = f.loc["lung_LD"]
    lung_phase = phase_tab[phase_tab.group == "lung_LD"]
    g1_checks = {
        "kappa >= 0.3": lung.kappa >= 0.3,
        "rotation p < 0.05": lung.rotation_p < 0.05,
        "|shift| <= 3 h": abs(lung.shift_h) <= 3,
        ">= 3 of 4 LD lung samples within 3 h": int((lung_phase.error_h <= 3).sum()) >= 3,
    }
    g1 = all(g1_checks.values())
    g2 = bool(f.loc["tumour_LD"].rotation_p < 0.05)
    lines = [f"G1 {k}: {bool(v)}" for k, v in g1_checks.items()]
    lines.append(f"G2 tumour_LD rotation p < 0.05: {g2} (p = {f.loc['tumour_LD'].rotation_p:.3f})")
    if not g1:
        return "STOP: the Zhang lung reference does not describe this dataset's lung; no tumour statement", lines
    c = contrast_tab.set_index(["gene_set", "contrast"])
    if not g2:
        verdict = "G1 passes, G2 fails: no detectable reference rhythm in LD tumours (not evidence of disruption)"
    else:
        a = c.loc[("primary", "A_tumour_vs_lung_LD")]
        weaker = (a.ratio_ci_samples[1] < 1 and a.ratio_ci_genes[1] < 1
                  and all(c.loc[(gs, "A_tumour_vs_lung_LD")].kappa_ratio < 1
                          for gs in ("no_ccd", "ubiquitous") if (gs, "A_tumour_vs_lung_LD") in c.index))
        verdict = ("G1 and G2 pass: weaker clock amplitude in tumours than in remaining lung meets the "
                   "pre-set criteria" if weaker else
                   "G1 and G2 pass: tumour vs lung amplitude difference does not meet the pre-set criteria")
    lp = c.loc[("primary", "B_lung_CJL_vs_LD")]
    pos = (lp.ratio_ci_samples[1] < 1 or lp.ratio_ci_samples[0] > 1 or lp.shift_ci_samples[0] > 0
           or lp.shift_ci_samples[1] < 0)
    lines.append(f"positive control (lung CJL vs LD differs, sample bootstrap): {bool(pos)}")
    if not pos:
        verdict += "; jetlag shows no clear effect in lung, so tumour CJL vs LD is not read as disruption"
    return verdict, lines


def sha256(p):
    try:
        return hashlib.sha256(Path(p).read_bytes()).hexdigest()
    except OSError:
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    d = REPO / "slides_reproduction/data/lung_tumour"
    ap.add_argument("--data", type=Path, default=d)
    ap.add_argument("--n-ref", type=int, default=40)
    ap.add_argument("--min-tpm", type=float, default=5.0)
    ap.add_argument("--n-null", type=int, default=1000)
    ap.add_argument("--n-null-sens", type=int, default=200)
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--n-boot-sens", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261212)
    ap.add_argument("--out", type=Path, default=HERE / "results/pariollaud_v1")
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    D = args.data
    files = dict(tpm=D / "GSE194097_Pariollaud.grouped.TPM.all.xlsx", matrix=D / "GSE194097_series_matrix.txt.gz",
                 zhang=D / "GSE54651_Lun_quant.txt.gz", mapping=D / "mouse_ensembl_symbols.tsv",
                 arrays=D / "GSE54650_series_matrix.txt.gz", annot=D / "GPL6246.annot.gz")

    # reference (no tumour data involved)
    zq, zh, zinfo = load_zhang_rnaseq(files["zhang"], files["mapping"])
    zl = np.log(zq + 1.0)
    expressed = zq.mean(axis=1) >= 1.0
    r = bm.cosinor_reference(zl[expressed].to_numpy(), zh)
    ref = pd.DataFrame({k: v for k, v in r.items()}, index=zl.index[expressed])
    arr = load_zhang_arrays(files["arrays"], files["annot"], "Lun")
    ah = np.array([float(c.split("CT")[1]) for c in arr.columns]) % 24
    ra = bm.cosinor_reference(arr.to_numpy(), ah, log_base=2)
    ref_arr = pd.DataFrame({k: v for k, v in ra.items()}, index=arr.index)
    ubiq, tissues = ubiquity(files["arrays"], files["annot"])

    tpm, meta = load_pariollaud(files["tpm"], files["matrix"])
    mean_t = tpm.loc[:, meta.tissue == "tumour"].mean(axis=1)
    mean_l = tpm.loc[:, meta.tissue == "lung"].mean(axis=1)
    ok = [g for g in ref.sort_values("partial_r2", ascending=False).index
          if g in tpm.index and mean_t.get(g, 0) >= args.min_tpm and mean_l.get(g, 0) >= args.min_tpm]
    primary = ok[: args.n_ref]
    no_ccd = [g for g in ok if g not in CCD_GENES][: args.n_ref]
    ubiquitous = [g for g in ok if ubiq.get(g, 0) >= 6][: args.n_ref]
    ccd_set = [g for g in CCD_GENES if g in ref.index and g in tpm.index]
    gene_sets = {"primary": primary, "ccd12": ccd_set, "no_ccd": no_ccd, "ubiquitous": ubiquitous}

    # reference cross-check: RNA-seq vs array peak times for the primary genes
    both = [g for g in primary if g in ref_arr.index]
    dpeak = bm.wrap_h(ref.loc[both, "peak_h"].to_numpy() - ref_arr.loc[both, "peak_h"].to_numpy())
    # CCD reference correlations from the Zhang lung arrays (24 time points)
    ccd_in = [g for g in CCD_GENES if g in tpm.index]
    ccd_ref = arr.reindex(ccd_in).T.rank().corr().to_numpy()

    fit_tab, phase_tab, contrast_tab, ccd_tab, comp = run(tpm, meta, ref, primary, gene_sets, ccd_ref, args, rng)
    verdict, lines = decide(fit_tab, phase_tab, contrast_tab)

    args.out.mkdir(parents=True, exist_ok=True)
    fit_tab.drop(columns=[], errors="ignore").to_csv(args.out / "group_fits.tsv", sep="\t", index=False)
    phase_tab.to_csv(args.out / "sample_phase.tsv", sep="\t", index=False)
    contrast_tab.to_csv(args.out / "contrasts.tsv", sep="\t", index=False)
    ccd_tab.to_csv(args.out / "ccd.tsv", sep="\t", index=False)
    comp.to_csv(args.out / "composition_sex.tsv", sep="\t")
    ref.loc[primary].assign(array_peak_h=ref_arr.reindex(primary).peak_h, ubiquity=ubiq.reindex(primary)).to_csv(
        args.out / "reference_primary.tsv", sep="\t")
    try:
        commit = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True,
                                check=True).stdout.strip()
    except Exception:  # noqa: BLE001
        commit = None
    cfg = dict(command=sys.argv, args={k: str(v) for k, v in vars(args).items()}, git_commit=commit,
               code_sha256={p.name: sha256(p) for p in (HERE / "lung_pilot.py", HERE / "bulk_model.py")},
               data_sha256={k: sha256(v) for k, v in files.items()}, zhang_mapping=zinfo,
               gene_sets=gene_sets, reference_vs_array_peak_diff_h=dict(
                   genes=len(both), median_abs=float(np.median(np.abs(dpeak))) if len(both) else None),
               array_tissues=tissues, verdict=verdict, gate_lines=lines,
               python=sys.version.split()[0], numpy=np.__version__, pandas=pd.__version__)
    (args.out / "run_config.json").write_text(json.dumps(cfg, indent=2, default=str))
    pd.set_option("display.width", 220)
    print(fit_tab.to_string())
    print(phase_tab.groupby("group")[["error_h", "phase_sd"]].median())
    print(contrast_tab[["gene_set", "contrast", "kappa_ratio", "ratio_ci_samples", "ratio_ci_genes",
                        "shift_diff_h", "shift_ci_samples"]].to_string())
    print(ccd_tab.to_string())
    print("\n".join(lines))
    print("VERDICT:", verdict)


if __name__ == "__main__":
    main()
