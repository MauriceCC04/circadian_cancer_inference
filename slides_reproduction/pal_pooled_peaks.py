"""Descriptive slide 25 sensitivity analysis using the three data/pal exports.

Within each normal reference and k, all fits share one PCA angle per cell.
The fitted response and covariates are centered within sample, as in the
held-out analysis. Peak positions have an arbitrary origin and orientation.
Only within-fit circular separations are comparable across references.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analyze_single_cell import cap_by_sample, load_inputs, project_panel
from pal_heldout_peaks import TARGETS, center_by_sample
from pal_phase_contrast import REFERENCES, ROOT, SEED


def matched_frames(root, genes, shared_cap=False):
    base = root / "data" / "pal"
    frames = {}
    for tag, ref in REFERENCES.items():
        raw = load_inputs([base / f"normal_{tag}.tsv.gz", base / "malignant_tnbc.tsv.gz"],
                          genes + TARGETS)
        keep = (((raw.group == "normal") & (raw.cell_type == ref))
                | ((raw.group == "malignant") & (raw.cell_type == "malignant_TNBC")))
        frames[ref] = cap_by_sample(raw.loc[keep & (raw[genes].sum(axis=1) > 0)], 500, SEED)
    if shared_cap:
        # Keep the original LP-run draw from the common TNBC export. This
        # contains every cell in the earlier intersection. Reuse the original
        # normal draws so changing the malignant cohort is the only intervention.
        anchor = frames[REFERENCES["lp"]]
        malignant = anchor.loc[anchor.group == "malignant"]
        if malignant.empty:
            raise ValueError("No eligible malignant cells in the shared cap.")
        for ref, df in frames.items():
            normals = df.loc[df.group == "normal"]
            yield ref, pd.concat([normals, malignant], ignore_index=True), len(malignant)
        return
    common = set.intersection(*(set(df.loc[df.group == "malignant", "cell_id"])
                                for df in frames.values()))
    if not common:
        raise ValueError("No common malignant cells after the held-out workflow caps.")
    for ref, df in frames.items():
        keep = (df.group == "normal") | df.cell_id.isin(common)
        yield ref, df.loc[keep].reset_index(drop=True), int((df.group == "malignant").sum())


def fit_peaks(design, y, counts, weights):
    """Fit the two nuisance terms and one harmonic with weighted least squares."""
    scale = np.sqrt(weights)[:, None]
    x = design * scale
    coef, _, rank, _ = np.linalg.lstsq(x, y * scale, rcond=None)
    nuisance, harmonic = x[:, :2], x[:, 2:]
    residual = harmonic - nuisance @ np.linalg.lstsq(nuisance, harmonic, rcond=None)[0]
    condition = np.linalg.cond(residual)
    detected = (counts > 0).sum(axis=0)
    amplitude = np.linalg.norm(coef[-2:], axis=0)
    reasons = []
    if rank < 4:
        reasons.append("rank")
    if condition > 10 or not np.isfinite(condition):
        reasons.append("phase_condition")
    if detected.min() < 10:
        reasons.append("detection")
    if amplitude.min() <= 1e-10:
        reasons.append("amplitude")
    angle = np.arctan2(coef[-1], coef[-2])
    separation = abs(np.angle(np.exp(1j * (angle[0] - angle[1])))) * 12 / np.pi
    result = dict(status=",".join(reasons) or "ok", phase_condition=condition,
                  separation_24=np.nan if reasons else separation)
    for i, gene in enumerate(TARGETS):
        result[f"{gene}_detected"] = detected[i]
        result[f"{gene}_amplitude"] = amplitude[i]
        result[f"{gene}_peak_24"] = np.nan if reasons else (angle[i] * 12 / np.pi) % 24
    return result


def analyze(root, shared_cap=False):
    genes = [g for g in (ROOT / "slide_clock_genes.txt").read_text().split()
             if g not in TARGETS + ["RORB"]]
    if len(genes) != 15 or len(set(genes)) != 15:
        raise ValueError("Expected 15 distinct phase predictors.")
    pooled, individual, membership = [], [], []
    for ref, frame, before in matched_frames(root, genes, shared_cap):
        normal = frame.group.to_numpy() == "normal"
        if not normal.any():
            raise ValueError(f"No normal cells for {ref}.")
        counts = frame[TARGETS].to_numpy(dtype=float)
        depth = frame.library_size.to_numpy() - counts.sum(axis=1)
        x = np.log1p(10000 * frame[genes].to_numpy() / depth[:, None])
        sample = frame.sample_id.to_numpy()
        y = center_by_sample(np.log1p(10000 * counts / depth[:, None]), sample)
        ids = frame[["cell_id", "sample_id", "donor_id", "group"]].copy()
        ids["reference"] = ref
        for k in (0, 50):
            coords, _, _, _ = project_panel(x, sample, normal, k, svd_solver="full")
            angle = np.arctan2(coords[:, 1], coords[:, 0])
            ids[f"angle_k{k}_rad"] = angle
            design = center_by_sample(np.column_stack((np.log(depth), (x > 0).sum(axis=1),
                                                       np.cos(angle), np.sin(angle))), sample)
            for group, block in frame.groupby("group"):
                idx = block.index.to_numpy()
                key = dict(reference=ref, k=k, group=group)
                separations = []
                for donor, donor_block in block.groupby("donor_id"):
                    d = donor_block.index.to_numpy()
                    fit = fit_peaks(design[d], y[d], counts[d], np.ones(len(d)))
                    individual.append(dict(**key, donor=donor, cells=len(d), **fit))
                    if fit["status"] == "ok":
                        separations.append(fit["separation_24"])
                sizes = block.groupby("donor_id").cell_id.transform("size").to_numpy()
                for name, weights in [("equal_cell", np.ones(len(idx))), ("equal_donor", 1 / sizes)]:
                    pooled.append(dict(**key, weighting=name, cells=len(idx),
                                       cells_before_matching=before if group == "malignant" else len(idx),
                                       donors=block.donor_id.nunique(), peak_donors=len(separations),
                                       median_donor_separation_24=np.median(separations) if separations else np.nan,
                                       **fit_peaks(design[idx], y[idx], counts[idx], weights)))
        membership.append(ids)
    return pd.DataFrame(pooled), pd.DataFrame(individual), pd.concat(membership, ignore_index=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--shared-cap", action="store_true",
                        help="Use the entire LP-run malignant draw under both references.")
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        pooled, donors, cells = analyze(args.root, args.shared_cap)
    out = args.root / "results" / "slide25_pal_pooled"
    if args.shared_cap:
        out = out.with_name("slide25_pal_shared_cap")
    out.mkdir(parents=True, exist_ok=True)
    for name, table in [("summary.tsv", pooled), ("donors.tsv", donors), ("cells.tsv.gz", cells)]:
        table.to_csv(out / name, sep="\t", index=False)
    if args.shared_cap:
        keys = ["reference", "group", "donor_id", "sample_id"]
        coverage = cells.groupby(keys).size().rename("cells").to_frame()
        coverage["neighbors_k50"] = coverage.cells.clip(upper=50)
        for k in (0, 50):
            angle = cells[f"angle_k{k}_rad"]
            components = cells.assign(cos=np.cos(angle), sin=np.sin(angle))
            means = components.groupby(keys)[["cos", "sin"]].mean()
            coverage[f"resultant_k{k}"] = np.hypot(means.cos, means.sin)
        coverage.to_csv(out / "sample_coverage.tsv", sep="\t")
    print(pooled[["reference", "k", "group", "weighting", "cells", "donors", "status",
                  "separation_24", "peak_donors", "median_donor_separation_24"]].to_string(index=False))
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
