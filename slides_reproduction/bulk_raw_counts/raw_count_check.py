"""Slides 6-9: reproduce the printed bulk results from raw STAR counts and test depth dependence.

Methodological reproduction (recipe the slides appear to use) and validation (depth-normalised
alternatives) are reported side by side. Inputs are the committed GDC STAR files only; no network.

Run from slides_reproduction/:
    python bulk_raw_counts/raw_count_check.py --out bulk_raw_counts/outputs

Recipes
- raw_counts : log2(STAR unstranded count + 1), no library-size normalisation (matches slides).
- size_factor: log2(count / DESeq2-style median-of-ratios size factor + 1), size factors from all
               protein-coding genes of the 232 local samples.
- tpm        : log2(STAR tpm_unstranded + 1) (the repository's earlier recipe).

The tumor aliquot combination "scenario 29" (from reproduction_results/bulk/.../all_aliquot_choices.tsv)
is the only one of 36 that matches all 15 visible slide-6 mean differences under raw counts. It is an
inferred choice, not a documented author choice.
"""
import argparse, glob, json, sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import slide_mats as S  # noqa: E402  (transcribed slide 7/8 matrices)

G17 = S.G
G18 = ROOT.joinpath("slide_clock_genes.txt").read_text().split()
ASSAYS = ["unstranded", "tpm_unstranded"]
IU = np.triu_indices(17, 1)
SCENARIO = 29


def build_star(out):
    ref = pd.read_csv(ROOT / "data/tcga_brca_tpm.tsv", sep="\t", index_col=0).loc[G18]
    files = sorted(glob.glob(str(ROOT / "data/GDCdata/**/*.tsv"), recursive=True))
    mats = {a: {} for a in ASSAYS}
    libs = {}
    for f in files:
        d = pd.read_csv(f, sep="\t", comment="#")
        d = d[d.gene_id.str.startswith("ENSG")]
        sub = d[d.gene_name.isin(G18)].drop_duplicates("gene_name").set_index("gene_name").loc[G18]
        # identify the barcode by matching TPM to the committed matrix (files are named by UUID)
        diff = ref.sub(sub.tpm_unstranded.values, axis=0).abs().max(axis=0)
        bc = diff.idxmin()
        assert diff.min() < 1e-3, (f, diff.min())
        for a in ASSAYS:
            mats[a][bc] = sub[a].values
        libs[bc] = d[d.gene_type == "protein_coding"].set_index("gene_id").unstranded
    assert set(mats["unstranded"]) == set(ref.columns) and len(mats["unstranded"]) == 232
    allc = pd.DataFrame(libs)
    lg = np.log(allc.replace(0, np.nan))
    ok = lg.notna().all(axis=1)
    size = np.exp(lg[ok].sub(lg[ok].mean(axis=1), axis=0).median(axis=0))
    lib = pd.DataFrame({"size_factor": size, "pc_library": allc.sum(axis=0)})
    lib.index.name = "barcode"
    lib.to_csv(out / "star_libs.tsv", sep="\t")
    res = {}
    for a in ASSAYS:
        m = pd.DataFrame(mats[a], index=G18)[sorted(mats[a])]
        m.index.name = "gene"
        m.to_csv(out / f"star_{a}.tsv", sep="\t")
        res[a] = m
    return res, lib


def bh(p):
    p = np.asarray(p); n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def pairs(scenario):
    base = ROOT / "reproduction_results/bulk/panel17_without_TIPIN"
    ch = pd.read_csv(base / "all_aliquot_choices.tsv", sep="\t")
    pr = pd.read_csv(base / "paired_samples.tsv", sep="\t").set_index("patient_id")
    tb = pr.tumor_barcode.copy()
    tb.update(ch[(ch.scenario == scenario) & (ch.group == "tumor")].set_index("patient_id").barcode)
    return pr.normal_barcode, tb, sorted(ch.scenario.unique())


def pca2(x):
    z = StandardScaler().fit_transform(x)
    p = PCA(2, svd_solver="full").fit(z)
    return p.explained_variance_ratio_ * 100, p.transform(z)[:, 0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=HERE / "outputs")
    args = ap.parse_args()
    out = args.out; out.mkdir(parents=True, exist_ok=True)

    m, lib = build_star(out)
    cnt, tpm = m["unstranded"], m["tpm_unstranded"]
    recipes = {
        "raw_counts": np.log2(cnt + 1),
        "size_factor": np.log2(cnt / lib.size_factor[cnt.columns] + 1),
        "tpm": np.log2(tpm + 1),
    }
    nb, tb, scenarios = pairs(SCENARIO)
    summary = {"scenario": SCENARIO, "n_pairs": int(len(nb))}

    # ---- slide 6: paired DE, all aliquot choices, all recipes
    targets = pd.read_csv(ROOT / "reproduction_specification/slide6_de_targets.tsv", sep="\t").set_index("gene")
    rows, scen_rows = [], []
    for rname, X in recipes.items():
        for sc in scenarios:
            nbs, tbs, _ = pairs(sc)
            for plabel, genes in [("17", G17), ("18", G18)]:
                xt = X.loc[genes, tbs.values].T.values; xn = X.loc[genes, nbs.values].T.values
                d = xt - xn
                qt = bh(stats.ttest_rel(xt, xn, axis=0).pvalue); qw = bh(stats.wilcoxon(d, axis=0).pvalue)
                g = pd.DataFrame({"recipe": rname, "scenario": sc, "panel": plabel, "gene": genes,
                                  "mean_diff": d.mean(0), "q_paired_t": qt, "q_wilcoxon": qw})
                rows.append(g)
                gi = g.set_index("gene").loc[targets.index]
                err = (gi.mean_diff - targets.mean_difference_printed).abs()
                scen_rows.append(dict(recipe=rname, scenario=sc, panel=plabel, mae_vs_slide=err.mean(),
                                      max_err=err.max(), within_rounding=int((err <= 0.0051).sum()),
                                      n_sig_t=int((qt < .05).sum()), n_sig_w=int((qw < .05).sum())))
    de = pd.concat(rows); de.to_csv(out / "slide6_de_all_recipes.tsv", sep="\t", index=False)
    sc = pd.DataFrame(scen_rows); sc.to_csv(out / "slide6_scenario_summary.tsv", sep="\t", index=False)
    s29 = de[(de.recipe == "raw_counts") & (de.scenario == SCENARIO) & (de.panel == "17")].set_index("gene")
    s29.join(targets, how="left").to_csv(out / "slide6_raw_counts_scenario29_vs_slide.tsv", sep="\t")
    summary["slide6"] = {
        r: {"best_scenario": int(g.sort_values("mae_vs_slide").iloc[0].scenario),
            "best_within_rounding_of_15": int(g.within_rounding.max()),
            "n_sig_wilcoxon_range": [int(g.n_sig_w.min()), int(g.n_sig_w.max())],
            "n_sig_t_range": [int(g.n_sig_t.min()), int(g.n_sig_t.max())]}
        for r, g in sc[sc.panel == "17"].groupby("recipe")}
    summary["slide6"]["raw_counts_scenario29"] = {
        "n_sig_t": int((s29.q_paired_t < .05).sum()), "n_sig_w": int((s29.q_wilcoxon < .05).sum())}

    # ---- slides 7-8: normal matrices (exact-recipe check)
    nmat = cnt.loc[G17, nb.values]
    p7 = np.log2(nmat + 1).T.corr(); s8 = nmat.T.corr(method="spearman")
    def cmp(r, t):
        d = (r.loc[G17, G17].values - t.values)[IU]
        return {"mae": float(np.abs(d).mean()), "max_abs_err": float(np.abs(d).max()),
                "within_0.0051": float((np.abs(d) <= 0.0051).mean())}
    summary["slide7_normal_pearson_log2_counts"] = cmp(p7, S.normal7)
    summary["slide8_normal_spearman_counts"] = cmp(s8, S.brca_normal8)
    p7.to_csv(out / "slide7_normal_pearson_raw_counts.tsv", sep="\t")
    s8.to_csv(out / "slide8_normal_spearman_raw_counts.tsv", sep="\t")

    # ---- slides 7-9: depth dependence of correlation and PCA (validation)
    L = np.log2(lib.pc_library)
    dep = []; deltas = {}
    top = pd.read_csv(ROOT / "reproduction_specification/slide7_top10_correlation_targets.tsv", sep="\t")
    for grp, bcs in [("normal", nb.values), ("tumor", tb.values)]:
        for rname, X in recipes.items():
            x = X.loc[G17, bcs].T
            ev, pc1 = pca2(x.values)
            dep.append(dict(group=grp, recipe=rname,
                            mean_gene_depth_r=float(x.apply(lambda c: np.corrcoef(c, L[bcs])[0, 1]).mean()),
                            mean_offdiag_pearson=float(x.corr().values[IU].mean()),
                            pc1_pct=float(ev[0]), pc2_pct=float(ev[1]),
                            abs_r_pc1_depth=float(abs(np.corrcoef(pc1, L[bcs])[0, 1]))))
            deltas.setdefault(rname, {})[grp] = x.corr()
    dep = pd.DataFrame(dep); dep.to_csv(out / "depth_dependence.tsv", sep="\t", index=False)
    slide_delta = S.tumor7 - S.normal7
    drows = []
    for rname, dd in deltas.items():
        d = dd["tumor"] - dd["normal"]
        signs = [np.sign(d.loc[a, b]) == np.sign(v) for a, b, v in top[["gene1", "gene2", "delta_printed"]].values]
        drows.append(dict(recipe=rname, r_with_slide_delta=float(np.corrcoef(d.values[IU], slide_delta.values[IU])[0, 1]),
                          top10_signs_kept=int(sum(signs))))
    pd.DataFrame(drows).to_csv(out / "coexpression_delta_by_recipe.tsv", sep="\t", index=False)

    # Biological check: the positive (ARNTL/NPAS2) and negative (NR1D1/2, DBP, PER) limbs peak in
    # antiphase, so across individuals sampled at different times they should be negatively correlated
    # in a functioning clock (Shilts et al. 2018, PeerJ 6:e4327). Depth inflation masks this.
    ap_pairs = [("ARNTL", "NR1D1"), ("ARNTL", "NR1D2"), ("ARNTL", "DBP"), ("ARNTL", "PER3"),
                ("ARNTL", "PER1"), ("NPAS2", "NR1D1"), ("NR1D1", "DBP"), ("NR1D2", "PER3"), ("NR1D1", "PER3")]
    arows = []
    for rname, X in recipes.items():
        for grp, bcs in [("normal", nb.values), ("tumor", tb.values)]:
            r = X.loc[G17, bcs].T.corr(method="spearman")
            arows += [dict(recipe=rname, group=grp, gene1=a, gene2=b, spearman=float(r.loc[a, b])) for a, b in ap_pairs]
    ap = pd.DataFrame(arows)
    ap.to_csv(out / "antiphase_pairs_by_recipe.tsv", sep="\t", index=False)
    summary["antiphase_ARNTL_vs_negative_limb_mean_spearman"] = {
        f"{r}_{g}": float(gg[gg.gene1 == "ARNTL"].spearman.iloc[:4].mean()) for (r, g), gg in ap.groupby(["recipe", "group"])}
    summary["note"] = ("Tumor matrices on slides 7-8 are labelled n=1,113 and are not reproducible from the 113 local "
                       "pairs; slide-9 tumor PCA is not reproduced. Full cohorts need GDC raw counts.")
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    print(dep.round(3).to_string(index=False))
    print(pd.DataFrame(drows).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
