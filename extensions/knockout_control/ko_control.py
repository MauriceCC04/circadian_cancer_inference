"""Knockout control: does the reference-anchored amplitude (kappa) fall when the clock is lost?

Design, gates and secondary readouts are fixed in README.md (before any expression value was loaded).
Negative-binomial model on raw counts, per group with known ZT:

    log mu_gs = log size_s + m_g + kappa * (a_g cos(t_s - d) + b_g sin(t_s - d))

a_g, b_g from the Atger 2015 WT ad libitum liver reference (../timed_objectives/atger_rhythmic_reference.tsv).
m_g in closed form, per-gene dispersion by moments, kappa and d on a grid (d over the full day).
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "extensions/lung_tumour_pilot"))
import bulk_model as bm  # noqa: E402

H = bm.H
KAPPAS = np.round(np.arange(0.0, 3.01, 0.05), 2)
SHIFTS = np.arange(-12.0, 12.0, 0.25)
CCD = ["ARNTL", "NPAS2", "CLOCK", "CRY1", "CRY2", "NR1D1", "NR1D2", "PER1", "PER2", "PER3", "DBP", "TEF"]
DELETED = {"Bmal1_KO": {"ARNTL"}, "Cry_KO": {"CRY1", "CRY2"}, "Triple_KO": {"DBP", "TEF", "HLF"}}
ALIASES = {"BMAL1": "ARNTL", "BMAL2": "ARNTL2"}


# ----------------------------------------------------------------------------- data
def series_titles(path):
    acc = titles = None
    chars = []
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            vals = [c.strip().strip('"') for c in line.rstrip("\n").split("\t")]
            if vals[0] == "!Sample_geo_accession":
                acc = vals[1:]
            elif vals[0] == "!Sample_title":
                titles = vals[1:]
            elif vals[0] == "!Sample_characteristics_ch1":
                chars.append(vals[1:])
    return pd.DataFrame({"gsm": acc, "title": titles, "chars": [" | ".join(c[i] for c in chars) for i in range(len(acc))]})


def parse_meta(df):
    rows = []
    for _, r in df.iterrows():
        t = r.title
        zt = float(re.search(r"zt\s*(\d+)", t, re.I).group(1)) % 24
        feed = "RF" if re.search(r"_RF_|feeding regimen: RF", t + " " + r.chars) else "AL"
        if t.upper().find("CRY") >= 0:
            arm = "Cry"
        elif "BMAL1" in t.upper():
            arm = "Bmal1"
        else:
            arm = "Triple"
        geno = "KO" if ("KO" in t or "-/-" in t) else "WT"
        series = re.sub(r"_?RNA_?zt\d+.*$", "", t.split(",")[-1].strip(), flags=re.I)
        rows.append(dict(gsm=r.gsm, title=t, arm=arm, genotype=geno, feeding=feed, zt=zt, series=series,
                         group=f"{arm}_{geno}_{feed}"))
    return pd.DataFrame(rows)


def read_counts(path, mapping=None):
    c = pd.read_csv(path, sep="\t")  # header has one field fewer: pandas uses column 0 as the index
    c = c.select_dtypes(include=[np.number])
    ids = c.index.astype(str)
    if ids.str.startswith("ENSMUSG").mean() > 0.5:
        if mapping is None:
            raise ValueError("counts are indexed by Ensembl id; pass --mapping")
        mp = pd.read_csv(mapping, sep="\t")
        mp.columns = ["ensembl", "symbol"]
        mp = mp.dropna().drop_duplicates("ensembl").set_index("ensembl").symbol
        sym = mp.reindex(ids.str.split(".").str[0])
        c = c[sym.notna().to_numpy()]
        c.index = sym.dropna().to_numpy()
    c.index = pd.Index(c.index.astype(str).str.upper()).map(lambda g: ALIASES.get(g, g))
    return c.groupby(level=0).sum()


def _key(label):
    """Sample key shared by count-table columns and GEO titles: 'S31' style ids, else series prefix + ZT."""
    m = re.search(r"\(?\b(S\d+)\)?\s*$", str(label)) or re.search(r"_(S\d+)$", str(label))
    if m:
        return m.group(1)
    lab = str(label).split(",")[-1].strip()
    z = re.search(r"_RNA_zt(\d+)", lab, re.I)
    if not z:
        return None
    return lab[: z.start()].upper().replace("_", "") + f"|{int(z.group(1)) % 24}"  # CRY_KO_1 vs CRY_KO1


def match_columns(counts, meta):
    """Map count-table columns to GSM samples by a parsed key (series + ZT, or S-number)."""
    by_key = {}
    for t, g in zip(meta.title, meta.gsm):
        k = _key(t)
        if k in by_key:
            raise ValueError(f"duplicate sample key {k}")
        by_key[k] = g
    out = {col: by_key[_key(col)] for col in counts.columns if _key(col) in by_key}
    missing = set(meta.gsm) - set(out.values())
    return out, missing


# ----------------------------------------------------------------------------- fast NB fit
def _nb_core(y, lm, r):
    """NB log-likelihood up to terms that do not depend on mu."""
    return y * lm - (r + y) * np.log(r + np.exp(lm))


def fit(y, ls, theta, a, b, kappas=KAPPAS, shifts=SHIFTS, iters=3, phi=None):
    """y (n, G) counts, ls (n,) log size factors. Returns kappa, shift_h, gain over kappa = 0, phi."""
    n, G = y.shape
    phi = np.full(G, 0.05) if phi is None else phi
    sy = y.sum(axis=0)
    for _ in range(iters):
        r = 1.0 / phi
        best, prof = (-np.inf, 0, 0), np.empty((len(kappas), len(shifts)))
        for j, d in enumerate(shifts):
            base = bm.rhythm(a, b, theta, 1.0, d / H)                          # (n, G)
            rh = kappas[:, None, None] * base[None]                            # (K, n, G)
            m = np.log(sy + 0.5) - np.log(np.exp(ls[None, :, None] + rh).sum(axis=1) + 0.5)  # (K, G)
            lm = ls[None, :, None] + m[:, None, :] + rh
            prof[:, j] = _nb_core(y[None], lm, r).sum(axis=(1, 2))
        i, j = np.unravel_index(np.argmax(prof), prof.shape)
        k, d = kappas[i], shifts[j]
        base = bm.rhythm(a, b, theta, k, d / H)
        m = np.log(sy + 0.5) - np.log(np.exp(ls[:, None] + base).sum(axis=0) + 0.5)
        mu = np.exp(ls[:, None] + m[None] + base)
        phi = np.clip((((y - mu) ** 2 - mu) / np.maximum(mu ** 2, 1e-9)).mean(axis=0), 1e-3, 5.0)
    k0 = np.argmin(np.abs(kappas - 0.0))
    gain = float(prof[i, j] - prof[k0].max()) if kappas[k0] == 0 else np.nan
    return dict(kappa=float(k), shift_h=float(d), gain=gain, phi=phi, m=m)


def posterior(y_te, ls_te, f, a, b):
    """Phase posterior for one held-out sample from a fit with d = 0 (absolute ZT)."""
    r = 1.0 / f["phi"]
    rh = f["kappa"] * bm.rhythm(a, b, bm.GRID)                                 # (grid, G)
    lm = ls_te + f["m"][None] + rh
    ll = _nb_core(y_te[None], lm, r).sum(axis=1)
    p = np.exp(ll - ll.max())
    return p / p.sum()


def sha256(p):
    try:
        return hashlib.sha256(Path(p).read_bytes()).hexdigest()
    except OSError:
        return None


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    D = REPO / "slides_reproduction/data/knockout_control"
    ap.add_argument("--data", type=Path, default=D)
    ap.add_argument("--reference", type=Path, default=REPO / "extensions/timed_objectives/atger_rhythmic_reference.tsv")
    ap.add_argument("--mapping", type=Path, default=REPO / "slides_reproduction/data/lung_tumour/mouse_ensembl_symbols.tsv")
    ap.add_argument("--n-ref", type=int, default=40)
    ap.add_argument("--min-count", type=float, default=20.0)
    ap.add_argument("--n-null", type=int, default=1000)
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--out", type=Path, default=HERE / "results/weger_v1")
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    files = dict(counts=args.data / "GSE135898_counts_v4.txt.gz", counts3=args.data / "GSE135875_countData_tripleKO.txt.gz",
                 matrix=args.data / "GSE135898_series_matrix.txt.gz", matrix3=args.data / "GSE135875_series_matrix.txt.gz",
                 reference=args.reference)

    ref = pd.read_csv(args.reference, sep="\t")
    ref["gene"] = ref.gene.astype(str).str.upper().map(lambda g: ALIASES.get(g, g))
    ref = ref.drop_duplicates("gene").set_index("gene")

    tables, metas, matching = [], [], {}
    for cf, mf in (("counts", "matrix"), ("counts3", "matrix3")):
        cnt = read_counts(files[cf], args.mapping if args.mapping.exists() else None)
        meta = parse_meta(series_titles(files[mf]))
        colmap, missing = match_columns(cnt, meta)
        matching[cf] = dict(columns=len(cnt.columns), matched=len(colmap), unmatched_samples=sorted(missing))
        if missing:
            raise ValueError(f"{cf}: {len(missing)} samples not matched to count columns, e.g. {sorted(missing)[:3]}; "
                             f"columns look like {list(cnt.columns[:3])}")
        cnt = cnt[list(colmap)].rename(columns=colmap)
        tables.append(cnt)
        metas.append(meta)
    meta = pd.concat(metas).set_index("gsm")
    design = meta.groupby(["group", "zt"]).size()
    counts = pd.concat(tables, axis=1, join="inner").fillna(0)

    wt_al = meta.index[(meta.genotype == "WT") & (meta.feeding == "AL") & (meta.arm != "Triple")]
    mean_wt = counts[wt_al].mean(axis=1)
    order = ref.sort_values("partial_r2", ascending=False).index
    primary = [g for g in order if g in counts.index and mean_wt.get(g, 0) >= args.min_count][: args.n_ref]
    clock = [g for g in CCD if g in ref.index and g in counts.index]
    sets = {"primary": primary, "clock": clock}

    groups = sorted(meta.group.unique())
    rows, phase_rows, boot_rows = [], [], []
    fits = {}
    for gs, genes0 in sets.items():
        for g in groups:
            arm_geno = "_".join(g.split("_")[:2])
            genes = [x for x in genes0 if x not in DELETED.get(arm_geno, set())]
            idx = meta.index[meta.group == g]
            y = counts.loc[genes, idx].T.to_numpy(float)
            ls = bm.size_factors(counts[idx].T.to_numpy(float))
            th = meta.zt[idx].to_numpy(float) / H
            a, b = ref.loc[genes, "a_ln"].to_numpy(float), ref.loc[genes, "b_ln"].to_numpy(float)
            f = fit(y, ls, th, a, b)
            fits[(gs, g)] = (f, genes, idx, y, ls, th, a, b)
            amp = np.hypot(a, b)
            nulls = []
            n_null = args.n_null if gs == "primary" else max(200, args.n_null // 5)
            for _ in range(n_null):
                ph = rng.uniform(0, 2 * np.pi, len(genes))
                nulls.append(fit(y, ls, th, amp * np.cos(ph), amp * np.sin(ph), kappas=KAPPAS[::2], shifts=SHIFTS[::2],
                                 iters=1, phi=f["phi"])["gain"])
            nulls = np.array(nulls)
            p = float((np.sum(nulls >= f["gain"]) + 1) / (len(nulls) + 1))
            rows.append(dict(gene_set=gs, group=g, samples=len(idx), genes=len(genes), kappa=f["kappa"],
                             shift_h=f["shift_h"], gain=f["gain"], null_median_gain=float(np.median(nulls)), rotation_p=p))
            if gs == "primary":  # leave one sample (mouse) out, d = 0
                for i, s in enumerate(idx):
                    tr = np.arange(len(idx)) != i
                    ft = fit(y[tr], ls[tr], th[tr], a, b, shifts=np.array([0.0]))
                    pp = posterior(y[i], ls[i], ft, a, b)
                    mp, cm, sd = bm.posterior_summary(pp[None])
                    phase_rows.append(dict(gsm=s, group=g, zt=meta.zt[s], phase_mean=float(cm[0]), phase_sd=float(sd[0]),
                                           error_h=float(abs(bm.wrap_h(cm[0] - meta.zt[s]))), kappa_train=ft["kappa"]))
    fit_tab = pd.DataFrame(rows)
    phase_tab = pd.DataFrame(phase_rows)

    def boot_kappa(gs, g):
        f, genes, idx, y, ls, th, a, b = fits[(gs, g)]
        zts = meta.zt[idx].to_numpy()
        pick = np.concatenate([rng.choice(np.flatnonzero(zts == z), (zts == z).sum()) for z in np.unique(zts)])
        return fit(y[pick], ls[pick], th[pick], a, b, iters=1, phi=f["phi"])["kappa"]

    pairs = [("Bmal1_KO_AL", "Bmal1_WT_AL"), ("Cry_KO_AL", "Cry_WT_AL"), ("Bmal1_KO_RF", "Bmal1_WT_RF"),
             ("Cry_KO_RF", "Cry_WT_RF"), ("Triple_KO_AL", "Triple_WT_AL"), ("Bmal1_WT_RF", "Bmal1_WT_AL"),
             ("Cry_WT_RF", "Cry_WT_AL")]
    for gs in sets:
        for g1, g0 in pairs:
            if (gs, g1) not in fits or (gs, g0) not in fits:
                continue
            k1, k0 = fits[(gs, g1)][0]["kappa"], fits[(gs, g0)][0]["kappa"]
            n_boot = args.n_boot if gs == "primary" else max(200, args.n_boot // 5)
            rr = []
            for _ in range(n_boot):
                b0 = boot_kappa(gs, g0)
                rr.append(boot_kappa(gs, g1) / b0 if b0 > 0 else np.nan)
            rr = np.array(rr, float)
            boot_rows.append(dict(gene_set=gs, contrast=f"{g1}/{g0}", kappa_ratio=k1 / k0 if k0 > 0 else np.nan,
                                  ci_low=float(np.nanpercentile(rr, 2.5)), ci_high=float(np.nanpercentile(rr, 97.5)),
                                  nan_fraction=float(np.mean(~np.isfinite(rr)))))
    ratio_tab = pd.DataFrame(boot_rows)

    # gates
    ft = fit_tab[fit_tab.gene_set == "primary"].set_index("group")
    lines, gate_w = [], True
    for g in ("Bmal1_WT_AL", "Cry_WT_AL"):
        r = ft.loc[g]
        med = phase_tab[phase_tab.group == g].error_h.median()
        ok = dict(kappa=r.kappa >= 0.3, p=r.rotation_p < 0.05, shift=abs(r.shift_h) <= 3, phase=med <= 2)
        gate_w &= all(ok.values())
        lines.append(f"W {g}: kappa {r.kappa:.2f}, p {r.rotation_p:.3f}, shift {r.shift_h:+.2f} h, "
                     f"median LOO error {med:.2f} h -> {all(ok.values())}")
    rt = ratio_tab[ratio_tab.gene_set == "primary"].set_index("contrast")
    gate_k = True
    for c in ("Bmal1_KO_AL/Bmal1_WT_AL", "Cry_KO_AL/Cry_WT_AL"):
        r = rt.loc[c]
        ok = r.kappa_ratio <= 0.5 and r.ci_high < 0.75
        gate_k &= bool(ok)
        lines.append(f"K {c}: ratio {r.kappa_ratio:.2f} [{r.ci_low:.2f}, {r.ci_high:.2f}] -> {bool(ok)}")
    if not gate_w:
        verdict = "STOP: the Atger reference does not describe WT AL liver in this dataset; control not readable"
    elif gate_k:
        verdict = "PASS: kappa falls to half or less when the clock is knocked out (Bmal1 and Cry1/2, AL)"
    else:
        verdict = "FAIL: kappa does not fall enough in clock knockouts; similar kappa does not imply an intact clock"

    args.out.mkdir(parents=True, exist_ok=True)
    fit_tab.to_csv(args.out / "group_fits.tsv", sep="\t", index=False)
    phase_tab.to_csv(args.out / "sample_phase.tsv", sep="\t", index=False)
    ratio_tab.to_csv(args.out / "kappa_ratios.tsv", sep="\t", index=False)
    meta.to_csv(args.out / "samples.tsv", sep="\t")
    try:
        commit = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True,
                                check=True).stdout.strip()
    except Exception:  # noqa: BLE001
        commit = None
    cfg = dict(command=sys.argv, args={k: str(v) for k, v in vars(args).items()}, git_commit=commit,
               code_sha256={p.name: sha256(p) for p in (HERE / "ko_control.py", REPO / "extensions/lung_tumour_pilot/bulk_model.py")},
               data_sha256={k: sha256(v) for k, v in files.items()}, column_matching=matching,
               design={f"{k[0]} ZT{int(k[1])}": int(v) for k, v in design.items()}, gene_sets=sets,
               verdict=verdict, gate_lines=lines, python=sys.version.split()[0], numpy=np.__version__)
    (args.out / "run_config.json").write_text(json.dumps(cfg, indent=2, default=str))
    pd.set_option("display.width", 200)
    print(design.unstack())
    print(fit_tab.round(3).to_string())
    print(phase_tab.groupby("group")[["error_h", "phase_sd"]].median().round(2))
    print(ratio_tab.round(3).to_string())
    print("\n".join(lines))
    print("VERDICT:", verdict)


if __name__ == "__main__":
    main()
