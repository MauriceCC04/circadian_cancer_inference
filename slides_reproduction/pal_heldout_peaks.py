"""Cross-donor test of the CSNK1D/CSNK1E phase relationship shown on slide 25."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analyze_single_cell import cap_by_sample, knn_within_samples, load_inputs, project_panel
from pal_phase_contrast import REFERENCES, ROOT, SEED

TARGETS = ["CSNK1D", "CSNK1E"]


def center_by_sample(values, sample_ids):
    frame = pd.DataFrame(values)
    return (frame - frame.groupby(sample_ids, sort=False).transform("mean")).to_numpy()


def evaluate_group(frame, design, targets, test, group, counts, tag, k):
    in_group = frame.group.to_numpy() == group
    train = in_group & ~test
    test = in_group & test
    n_train = frame.loc[train, "donor_id"].nunique()
    if n_train < 2:
        raise ValueError(f"{group} has too few training donors.")
    train_ids = frame.loc[train, "donor_id"]
    weights = 1 / np.sqrt(train_ids.map(train_ids.value_counts()).to_numpy())
    rows = []
    errors = []
    for cols in (2, 4):
        b, _, rank, _ = np.linalg.lstsq(design[train, :cols] * weights[:, None],
                                         targets[train] * weights[:, None], rcond=None)
        if rank < cols:
            raise ValueError(f"Unidentifiable training model for {group}, {tag}, k={k}.")
        residual = targets[test] - design[test, :cols] @ b
        errors.append((residual ** 2).mean(axis=0))
    n_positive = (counts[test] > 0).sum(axis=0)
    # Both targets use the same test cells and the same angular coordinate.
    test_fit, _, rank, _ = np.linalg.lstsq(design[test], targets[test], rcond=None)
    phase_columns = design[test, 2:]
    nuisance = design[test, :2]
    phase_resid = phase_columns - nuisance @ np.linalg.lstsq(nuisance, phase_columns, rcond=None)[0]
    singular = np.linalg.svd(phase_resid, compute_uv=False)
    condition = singular[0] / singular[-1] if len(singular) == 2 and singular[-1] > 0 else np.inf
    estimable = (rank == 4 and condition <= 10 and n_positive.min() >= 10
                 and (np.linalg.norm(test_fit[-2:], axis=0) > 1e-10).all())
    peaks = np.arctan2(test_fit[-1], test_fit[-2])
    separation = abs(np.angle(np.exp(1j * (peaks[0] - peaks[1])))) * 24 / (2 * np.pi)
    for i, gene in enumerate(TARGETS):
        rows.append(dict(reference=tag, k=k, group=group, donor=frame.loc[test, "donor_id"].iloc[0],
                         gene=gene, cells=int(test.sum()), detected=int(n_positive[i]),
                         baseline_mse=errors[0][i], phase_mse=errors[1][i],
                         phase_design_condition=condition,
                         peak_separation_24=separation if estimable else np.nan))
    return rows


def evaluate_reference(root, tag, reference, genes):
    base = root / "data" / "pal"
    paths = [base / f"normal_{tag}.tsv.gz", base / "malignant_tnbc.tsv.gz"]
    raw = load_inputs(paths, genes + TARGETS)
    keep = (((raw.group == "normal") & (raw.cell_type == reference))
            | ((raw.group == "malignant") & (raw.cell_type == "malignant_TNBC")))
    frame = cap_by_sample(raw.loc[keep & (raw[genes].sum(axis=1) > 0)], 500, SEED)
    if set(frame.group) != {"normal", "malignant"}:
        raise ValueError(f"Missing one or both groups for {reference}")
    counts = frame[TARGETS].to_numpy(dtype=float)
    depth = frame.library_size.to_numpy() - counts.sum(axis=1)
    x = np.log1p(10000 * frame[genes].to_numpy() / depth[:, None])
    sample = frame.sample_id.to_numpy()
    donors = frame.donor_id.to_numpy()
    normal = frame.group.to_numpy() == "normal"
    y = center_by_sample(np.log1p(10000 * counts / depth[:, None]), sample)
    nuisance = np.column_stack((np.log(depth), (x > 0).sum(axis=1)))
    rows = []
    for k in (0, 50):
        smoothed, _ = knn_within_samples(x, sample, k)
        for donor in np.unique(donors):
            test = donors == donor
            # KNN stays inside a single sample, and the scaler and PCA see only training normals.
            coords, _, _, _ = project_panel(smoothed, sample, normal & ~test, 0, svd_solver="full")
            angle = np.arctan2(coords[:, 1], coords[:, 0])
            design = center_by_sample(np.column_stack((nuisance, np.cos(angle), np.sin(angle))), sample)
            for group in frame.loc[test, "group"].unique():
                rows.extend(evaluate_group(frame, design, y, test, group, counts, reference, k))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    args = parser.parse_args()
    genes = [g for g in (ROOT / "slide_clock_genes.txt").read_text().split()
             if g not in TARGETS + ["RORB"]]
    if len(set(genes)) != 15 or len(genes) != 15:
        raise ValueError("Expected 15 distinct phase predictors.")
    rows = []
    with threadpool_limits(limits=1):
        for tag, ref in REFERENCES.items():
            rows.extend(evaluate_reference(args.root, tag, ref, genes))
    folds = pd.DataFrame(rows)
    out = args.root / "results" / "slide25_pal"
    out.mkdir(parents=True, exist_ok=True)
    folds.to_csv(out / "heldout_donors.tsv", sep="\t", index=False)
    summary = []
    for (ref, k, group), scores in folds.groupby(["reference", "k", "group"], sort=False):
        result = dict(reference=ref, k=k, group=group, donors=scores.donor.nunique())
        for gene in TARGETS:
            g = scores.loc[scores.gene == gene]
            base = g.baseline_mse.mean()
            result[gene + "_skill"] = 1 - g.phase_mse.mean() / base if base > 0 else np.nan
            result[gene + "_better_donors"] = int((g.phase_mse < g.baseline_mse).sum())
        separations = scores.loc[scores.gene == TARGETS[0], "peak_separation_24"].dropna()
        result["peak_donors"] = len(separations)
        result["median_separation_24"] = separations.median() if len(separations) else np.nan
        summary.append(result)
    summary = pd.DataFrame(summary)
    summary.to_csv(out / "summary.tsv", sep="\t", index=False)
    print(summary.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    print(f"\nWrote {out / 'summary.tsv'}")


if __name__ == "__main__":
    main()
