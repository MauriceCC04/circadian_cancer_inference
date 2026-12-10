"""Apply the pre-registered step-2 rule to the HPC uniformity-weight sweep (slides 12, 22-23).

Rule (fixed in SLIDE_VALIDATION_REPORT.md before the sweep ran): for each stage, choose the weight
minimising |V_malignant - 0.0964| + |V_epithelial_all - 0.0474|, with V averaged over seeds.
This is method reproduction only: a weight chosen to match the slide cannot support the
biological claim.

Run from slides_reproduction/:
    python validation_summary/uniformity_weight_calibration.py
"""
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
GRID = HERE.parent / "reproduction_results/sweep_20261209/sweep_uniformity_weight_v1/robustness/regularization/regularization_grid.tsv"
TARGET = {"malignant": 0.0964, "epithelial_all": 0.0474}   # slide 23 printed V

f = pd.read_csv(GRID, sep="\t")
agg = f.groupby(["stage", "uniformity_weight", "population"]).agg(
    V_mean=("kuiper_V", "mean"), V_min=("kuiper_V", "min"), V_max=("kuiper_V", "max"),
    R_mean=("mean_resultant_length_R", "mean"),
    max_density_mean=("histogram_max_density_per_radian", "mean"), seeds=("seed", "nunique")).reset_index()
wide = agg.pivot_table(index=["stage", "uniformity_weight"], columns="population",
                       values=["V_mean", "V_min", "V_max", "R_mean", "max_density_mean"])
wide.columns = [f"{a}_{b}" for a, b in wide.columns]
wide = wide.reset_index()
wide["objective"] = sum((wide[f"V_mean_{p}"] - t).abs() for p, t in TARGET.items())
wide["V_gap_malignant_minus_epithelial"] = wide.V_mean_malignant - wide.V_mean_epithelial_all
wide["V_ratio_malignant_over_epithelial"] = wide.V_mean_malignant / wide.V_mean_epithelial_all
wide["selected"] = wide.groupby("stage").objective.transform("min").eq(wide.objective)
wide.to_csv(HERE / "outputs/uniformity_weight_calibration.tsv", sep="\t", index=False, float_format="%.6g")
print(f"slide 23 targets {TARGET}; gap 0.0490, ratio 2.03")
print(wide[["stage", "uniformity_weight", "V_mean_malignant", "V_mean_epithelial_all", "objective",
            "V_gap_malignant_minus_epithelial", "R_mean_malignant", "selected"]].round(4).to_string(index=False))
