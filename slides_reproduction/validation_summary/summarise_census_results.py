"""Summarise the existing Census reconstruction fits and controls against slides 13-25.

Reads only the committed aggregate tables under
reproduction_results/review_evidence_20261208/ (no refitting, no Census access) and the
slide transcriptions under reproduction_specification/. Writes compact TSVs to --out.

Run from slides_reproduction/:
    python validation_summary/summarise_census_results.py --out validation_summary/outputs
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
EV = ROOT / "reproduction_results/review_evidence_20261208"
MAC = EV / "mac/reproduction_results"
HPC = EV / "hpc/hpc"
SPEC = ROOT / "reproduction_specification"

NAME = {  # slide cell_type label -> repository population label
    "malignant cell": "malignant",
    "basal cell": "basal",
    "basal-myoepithelial cell of mammary gland": "basal_myoepithelial",
    "luminal hormone-sensing cell of mammary gland": "luminal_hormone_sensing",
    "luminal epithelial cell of mammary gland": "luminal_epithelial",
    "luminal adaptive secretory precursor cell of mammary gland": "luminal_secretory",
    "lactocyte": "lactocyte",
    "progenitor cell of mammary luminal epithelium": "luminal_progenitor",
    "mammary gland epithelial cell": "mammary_epithelial",
    "Epithelial (all)": "epithelial_all",
}
STAGES = ["core_single_cell", "core_minibulk", "expanded_minibulk"]


def tsv(p):
    return pd.read_csv(p, sep="\t")


def cohort(out):
    cc = tsv(EV / "mac/data/census/2025-11-08/frozen_feature_intersection/cohort_counts.tsv")
    cc = cc[cc.population != "population"]
    cc["cells"] = cc.cells.astype(int)
    rep = cc.groupby("population").agg(cells=("cells", "sum"), datasets=("dataset_id", "nunique"),
                                       collections=("collection_id", "nunique"))
    sl = tsv(SPEC / "slide_raw_cell_counts.tsv")
    sl["population"] = sl.cell_type.map(NAME)
    t = sl.set_index("population")[["slide", "n_printed"]].join(rep, how="outer")
    t["ratio_repo_to_slide"] = t.cells / t.n_printed
    t.to_csv(out / "cohort_vs_slides_13_16.tsv", sep="\t")
    return t


def slide22_23(out):
    d22 = tsv(SPEC / "slide22_density_targets.tsv"); d22["population"] = d22.cell_type.map(NAME)
    d23 = tsv(SPEC / "slide23_kuiper_targets.tsv"); d23["population"] = d23.cell_type.map(NAME)
    rows = []
    for st in STAGES:
        r = tsv(MAC / f"census_2025-11-08_intersection/{st}/population_rankings.tsv").set_index("population")
        for p in sorted(set(d22.population) | set(d23.population)):
            row = dict(stage=st, population=p)
            a = d22.set_index("population"); b = d23.set_index("population")
            if p in a.index:
                row["slide22_max_density_printed"] = a.loc[p, "max_density_printed"]
                row["slide22_claimed_status"] = a.loc[p, "claimed_clock_status"]
            if p in b.index:
                row["slide23_n_printed"] = b.loc[p, "n_printed"]
                row["slide23_V_printed"] = b.loc[p, "kuiper_V_rounded"]
            if p in r.index:
                row["repo_observations"] = r.loc[p, "observations"]
                row["repo_hist_max_density"] = r.loc[p, "histogram_max_density_per_radian"]
                row["repo_kuiper_V"] = r.loc[p, "kuiper_V"]
                row["repo_R"] = r.loc[p, "mean_resultant_length_R"]
            rows.append(row)
    t = pd.DataFrame(rows)
    for st, g in t.groupby("stage"):
        for col, rk in [("repo_kuiper_V", "repo_rank_V"), ("repo_hist_max_density", "repo_rank_density"),
                        ("slide23_V_printed", "slide23_rank_V"), ("slide22_max_density_printed", "slide22_rank_density")]:
            t.loc[g.index, rk] = g[col].rank(ascending=False)
    t.to_csv(out / "slides22_23_repo_vs_printed.tsv", sep="\t", index=False)
    # rank agreement with the printed tables, per stage
    agg = []
    for st, g in t.groupby("stage"):
        v = g.dropna(subset=["slide23_V_printed", "repo_kuiper_V"])
        dd = g.dropna(subset=["slide22_max_density_printed", "repo_hist_max_density"])
        agg.append(dict(stage=st,
                        spearman_V_vs_slide23=v.slide23_V_printed.corr(v.repo_kuiper_V, method="spearman"),
                        n_V=len(v),
                        top_by_repo_V=v.sort_values("repo_kuiper_V").population.iloc[-1],
                        spearman_density_vs_slide22=dd.slide22_max_density_printed.corr(dd.repo_hist_max_density, method="spearman"),
                        n_density=len(dd),
                        top_by_repo_density=dd.sort_values("repo_hist_max_density").population.iloc[-1]))
    pd.DataFrame(agg).to_csv(out / "slides22_23_rank_agreement.tsv", sep="\t", index=False)
    return t, pd.DataFrame(agg)


def contrast(df, metric="kuiper_V", normal="epithelial_all", keys=()):
    w = df.pivot_table(index=list(keys), columns="population", values=metric, aggfunc="mean")
    return (w["malignant"] - w[normal]).rename(f"malignant_minus_{normal}_{metric}")


def regularization(out):
    g = tsv(MAC / "census_2025-11-08_intersection_robustness/regularization/regularization_grid.tsv")
    m = g.groupby(["stage", "population", "uniformity_weight"]).agg(
        kuiper_V_mean=("kuiper_V", "mean"), kuiper_V_min=("kuiper_V", "min"), kuiper_V_max=("kuiper_V", "max"),
        R_mean=("mean_resultant_length_R", "mean"),
        hist_max_density_mean=("histogram_max_density_per_radian", "mean"),
        seed_agreement_min=("agreement_to_first_setting_after_rotation_reflection", "min")).reset_index()
    m.to_csv(out / "uniformity_weight_grid_summary.tsv", sep="\t", index=False)
    c = g.pivot_table(index=["stage", "uniformity_weight", "seed"], columns="population", values="kuiper_V")
    c["malignant_minus_epithelial_all_V"] = c.malignant - c.epithelial_all
    cs = c.groupby(level=[0, 1]).malignant_minus_epithelial_all_V.agg(["mean", "min", "max"]).reset_index()
    cs.to_csv(out / "uniformity_weight_contrast.tsv", sep="\t", index=False)
    ta = tsv(MAC / "census_2025-11-08_intersection_robustness/regularization/technical_associations.tsv")
    ta["stage"] = ta.setting.str.split(";").str[0]
    ta.groupby(["population", "stage", "technical_variable"]).in_sample_latent_coordinate_R2.agg(["mean", "max"]) \
        .reset_index().to_csv(out / "phase_vs_technical_R2.tsv", sep="\t", index=False)
    return m, cs


def controls(out):
    res = {}
    nl = tsv(HPC / "null/null/negative_control_metrics.tsv")
    nl["kind"] = np.where(nl.replicate == 0, "observed", "gene_permutation")
    t = nl.groupby(["stage", "population", "kind"]).kuiper_V.agg(["mean", "min", "max", "count"]).reset_index()
    t.to_csv(out / "null_gene_permutation.tsv", sep="\t", index=False)
    c = nl.pivot_table(index=["stage", "replicate"], columns="population", values="kuiper_V")
    c["contrast_V"] = c.malignant - c.epithelial_all
    c.reset_index().to_csv(out / "null_gene_permutation_contrast.tsv", sep="\t", index=False)
    res["null"] = t
    fs = tsv(HPC / "scope/fitting_scope/fitting_scope_sensitivity.tsv")
    keep = ["population", "stage", "fitting_scope", "graph_scope", "observations", "kuiper_V",
            "mean_resultant_length_R", "histogram_max_density_per_radian"]
    fs[keep].to_csv(out / "fitting_scope.tsv", sep="\t", index=False)
    res["scope"] = fs[keep]
    for f in ["donor/donor/donor_refit_summary.tsv", "panel/population_contrasts.tsv"]:
        d = tsv(HPC / f); d.to_csv(out / Path(f).name, sep="\t", index=False); res[Path(f).stem] = d
    ho = tsv(HPC / "heldout/heldout/heldout_gene_donor_scores.tsv")
    e = ho[ho.status == "executed"].heldout_R2_vs_training_mean
    h = pd.DataFrame([dict(folds_executed=len(e), positive=(e > 0).sum(), mean_R2=e.mean(), median_R2=e.median(),
                           min_R2=e.min(), max_R2=e.max())])
    h.to_csv(out / "heldout_summary.tsv", sep="\t", index=False)
    ho.groupby("gene").heldout_R2_vs_training_mean.mean().sort_values(ascending=False) \
        .to_csv(out / "heldout_R2_by_gene.tsv", sep="\t")
    res["heldout"] = h
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "outputs")
    a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 200)
    print(cohort(a.out).round(2).to_string()); print()
    t, agg = slide22_23(a.out); print(agg.round(3).to_string(index=False)); print()
    m, cs = regularization(a.out); print(cs.round(4).to_string(index=False)); print()
    r = controls(a.out)
    for k, v in r.items():
        print(k); print(v.round(4).to_string(index=False)); print()


if __name__ == "__main__":
    main()
