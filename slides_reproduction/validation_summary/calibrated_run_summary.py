"""Slides 22-23 at the calibrated uniformity weight (3A) and its 20-replicate permutation null (3B).

3A (reproduction): reproduction_results/calibrated_20261209/*/pipeline, 10 populations, weight 0.15 for the
core stages and 0.2 for expanded minibulk (pre-registered rule, uniformity_weight_calibration.py).
3B (control): robustness --suite null with 20 within dataset/donor/cell-type/depth gene permutations.
Empirical p = (1 + #null >= observed) / 21; the smallest attainable value is 0.048.

Run from slides_reproduction/:
    python validation_summary/calibrated_run_summary.py
"""
from pathlib import Path
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CAL = ROOT / "reproduction_results/calibrated_20261209"
RUNS = [("core_single_cell", "0.15"), ("core_minibulk", "0.15"), ("expanded_minibulk", "0.2")]
PMAP = {"malignant cell": "malignant", "basal cell": "basal", "basal-myoepithelial cell of mammary gland": "basal_myoepithelial",
        "lactocyte": "lactocyte", "luminal adaptive secretory precursor cell of mammary gland": "luminal_secretory",
        "luminal epithelial cell of mammary gland": "luminal_epithelial",
        "luminal hormone-sensing cell of mammary gland": "luminal_hormone_sensing",
        "mammary gland epithelial cell": "mammary_epithelial",
        "progenitor cell of mammary luminal epithelium": "luminal_progenitor", "Epithelial (all)": "epithelial_all"}
t22 = pd.read_csv(ROOT / "reproduction_specification/slide22_density_targets.tsv", sep="\t")
t23 = pd.read_csv(ROOT / "reproduction_specification/slide23_kuiper_targets.tsv", sep="\t")
t22["population"] = t22.cell_type.map(PMAP); t23["population"] = t23.cell_type.map(PMAP)

per_pop, ranks, nulls = [], [], []
for stage, w in RUNS:
    r = pd.read_csv(CAL / f"calibrated_weight_{w}_v1/pipeline/{stage}/population_rankings.tsv", sep="\t")
    m = t23.merge(r, on="population").merge(t22[["population", "max_density_printed", "claimed_clock_status"]], on="population", how="left")
    m.insert(0, "stage", stage); m.insert(1, "weight", w)
    per_pop.append(m[["stage", "weight", "population", "n_printed", "observations", "kuiper_V_rounded", "kuiper_V",
                      "R_undefined", "mean_resultant_length_R", "max_density_printed", "histogram_max_density_per_radian",
                      "von_mises_max_density_per_radian", "claimed_clock_status"]])
    d = m.dropna(subset=["max_density_printed"])
    ranks.append(dict(stage=stage, weight=w,
                      slide23_V_spearman=spearmanr(m.kuiper_V_rounded, m.kuiper_V)[0],
                      slide23_V_mean_abs_error=(m.kuiper_V - m.kuiper_V_rounded).abs().mean(),
                      malignant_V_rank_of_10=int(m.kuiper_V.rank(ascending=False)[m.population == "malignant"].iloc[0]),
                      slide23_R_spearman=spearmanr(m.R_undefined, m.mean_resultant_length_R)[0],
                      slide22_hist_density_spearman=spearmanr(d.max_density_printed, d.histogram_max_density_per_radian)[0],
                      malignant_hist_density_rank_of_6=int(d.histogram_max_density_per_radian.rank(ascending=False)[d.population == "malignant"].iloc[0])))
    f = pd.read_csv(CAL / f"calibrated_weight_{w}_v1/robustness/null/negative_control_metrics.tsv", sep="\t")
    g = f[f.stage == stage]
    for metric in ["kuiper_V", "histogram_max_density_per_radian", "mean_resultant_length_R"]:
        p = g.pivot_table(index="replicate", columns="population", values=metric)
        gap = p.malignant - p.epithelial_all
        o, n = gap.loc[0], gap.drop(0)
        mo, mn = p.malignant.loc[0], p.malignant.drop(0)
        nulls.append(dict(stage=stage, weight=w, metric=metric, observed_malignant=mo, null_malignant_mean=mn.mean(),
                          p_malignant=(1 + (mn >= mo).sum()) / (1 + len(mn)), observed_gap=o, null_gap_mean=n.mean(),
                          null_gap_min=n.min(), null_gap_max=n.max(), p_gap=(1 + (n >= o).sum()) / (1 + len(n)),
                          null_replicates=len(n)))
out = HERE / "outputs"
pd.concat(per_pop).to_csv(out / "calibrated_slides22_23_by_population.tsv", sep="\t", index=False, float_format="%.4g")
pd.DataFrame(ranks).to_csv(out / "calibrated_slides22_23_agreement.tsv", sep="\t", index=False, float_format="%.4g")
pd.DataFrame(nulls).to_csv(out / "calibrated_null_20.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250)
print(pd.DataFrame(ranks).round(3).to_string(index=False))
print(pd.DataFrame(nulls).round(4).to_string(index=False))
