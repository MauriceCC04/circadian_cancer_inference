#!/usr/bin/env python3
"""Auditable single-cell circadian panel pilot (PCA angle baseline, NOT CYCLOPS).

Input is one or more non-overlapping raw-count exports from export_pal.R. All
biological phase claims require independent known-time or held-out validation.
"""

import argparse
import hashlib
import importlib.metadata
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler


BASE = ["cell_id", "donor_id", "sample_id", "group", "cell_type", "library_size"]


def load_inputs(paths, genes):
    frames = [pd.read_csv(path, sep="\t", dtype={field: str for field in BASE[:-1]})
              for path in paths]
    if not frames: raise ValueError("Provide at least one export.")
    needed = BASE + genes
    for path, frame in zip(paths, frames):
        missing = sorted(set(needed) - set(frame.columns))
        if missing: raise ValueError(f"{path}: required columns missing: {missing}")
    data = pd.concat([frame[needed] for frame in frames], ignore_index=True)
    if data.cell_id.isna().any() or data.cell_id.duplicated().any():
        raise ValueError("Missing/overlapping cell IDs; check for duplicate Seurat objects.")
    for field in ["donor_id", "sample_id", "group", "cell_type"]:
        if data[field].isna().any() or (data[field].str.strip() == "").any():
            raise ValueError(f"Missing {field} annotation.")
    sample_keys = data.groupby("sample_id", observed=True)[["donor_id", "group"]].nunique()
    if (sample_keys > 1).any().any():
        raise ValueError("A sample ID maps to multiple donors/groups; correct sample mapping.")
    if not set(data.group.unique()) <= {"normal", "malignant"}:
        raise ValueError("Only explicitly annotated normal/malignant groups supported.")
    values = data[genes + ["library_size"]].to_numpy(dtype=float)
    if not np.all(np.isfinite(values)) or (values < 0).any() or (data.library_size <= 0).any():
        raise ValueError("Counts/full library sizes must be finite and non-negative with positive totals.")
    if (data[genes].sum(axis=1) > data.library_size + 1e-6).any():
        raise ValueError("Panel count exceeds full library count; check exports.")
    return data


def cap_by_sample(df, cap, seed):
    """Cap independently by sample and stable cell identity, globally.

    Adding, removing or reordering another sample cannot affect a reused sample.
    Sort candidates by cell_id before drawing; dataframe indices are not identities.
    """
    if int(cap) != cap or cap < 1 or int(seed) != seed or seed < 0:
        raise ValueError("cap must be a positive integer and seed a nonnegative integer")
    if df[["sample_id", "cell_id"]].isna().any().any():
        raise ValueError("Missing sample or cell identity")
    if df.duplicated(["sample_id", "cell_id"]).any():
        raise ValueError("Duplicate cell identity within sample")
    selected = []
    for sample_id, block in df.groupby("sample_id", sort=True, observed=True):
        digest = hashlib.sha256(f"{int(seed)}\0{sample_id}".encode("utf-8")).digest()
        rng = np.random.default_rng(int.from_bytes(digest[:8], "big"))
        candidates = block.sort_values("cell_id", kind="stable")
        positions = rng.choice(len(candidates), size=min(int(cap), len(candidates)), replace=False)
        selected.append(candidates.iloc[positions])
    if not selected:
        return df.iloc[:0].copy().reset_index(drop=True)
    return pd.concat(selected).sort_values(["sample_id", "cell_id"], kind="stable").reset_index(drop=True)


def knn_within_samples(x, samples, k, *, neighbor_features=None):
    if k == 0: return x.copy(), {}
    result = np.empty_like(x)
    sizes = {}
    # Input indices have the same order as x and are never mixed between samples.
    for sample in pd.unique(samples):
        indices = np.flatnonzero(samples == sample)
        neighbors = min(k, len(indices))
        if neighbors == 1:
            result[indices] = x[indices]
        else:
            nn = NearestNeighbors(n_neighbors=neighbors, metric="cosine", algorithm="brute")
            features = (x if neighbor_features is None else neighbor_features)[indices]
            nearest = nn.fit(features).kneighbors(features, return_distance=False)
            result[indices] = x[indices][nearest].mean(axis=1)
        sizes[str(sample)] = int(neighbors)
    return result, sizes


def fit_reference_coordinates(selected, genes, k, *, svd_solver="auto"):
    """Normalize, optionally smooth within samples, then project onto the normal reference."""
    x = normalized_panel(selected, genes)
    return project_panel(x, selected.sample_id.to_numpy(), selected.group.to_numpy() == "normal",
                         k, svd_solver=svd_solver)


def normalized_panel(selected, genes):
    return np.log1p(10000.0 * selected[genes].to_numpy(dtype=float) /
                    selected.library_size.to_numpy(dtype=float)[:, None])


def project_panel(x, sample_ids, normal, k, *, svd_solver):
    x, effective_k = knn_within_samples(x, sample_ids, k)
    if normal.sum() < 3: raise ValueError("At least 3 reference normal cells required.")
    scaler = StandardScaler().fit(x[normal])
    if np.any(scaler.var_ < 1e-12):
        raise ValueError("One or more panel genes have zero reference variance; inspect detection rates.")
    pca = PCA(n_components=2, svd_solver=svd_solver).fit(scaler.transform(x[normal]))
    coord = pca.transform(scaler.transform(x))
    return coord, pca, effective_k, normal


def circular(angles):
    v = np.mean(np.exp(1j * angles))
    return float(np.angle(v) % (2*np.pi)), float(abs(v))


def summary_ci(angles, n_boot, rng):
    angles = np.asarray(angles)
    center = abs(np.mean(np.exp(1j*angles)))
    b = rng.integers(0, len(angles), size=(n_boot, len(angles)))
    # Bootstrap uncertainty in the MEAN VECTOR (cos, sin) before taking its
    # length. Percentiles of |mean vector| are biased upward near R=0.
    bvec = np.mean(np.exp(1j*angles[b]), axis=1)
    covariance = np.cov(np.stack([bvec.real, bvec.imag]))
    # A conservative radius uses the largest eigenvalue of a 95% 2D Gaussian
    # confidence ellipse; treats the phase-estimation model as fixed.
    margin = np.sqrt(-2 * np.log(0.05) * max(0, np.linalg.eigvalsh(covariance)[-1]))
    return float(center), [float(max(0, center-margin)), float(min(1, center+margin))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", nargs="+", type=Path, required=True)
    parser.add_argument("--normal-type", required=True, help="Exact annotated normal cell type")
    parser.add_argument("--tumor-type", required=True, help="Exact verified malignant cell type")
    parser.add_argument("--genes", type=Path, default=Path(__file__).with_name("slide_clock_genes.txt"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-per-sample", type=int, default=500)
    parser.add_argument("--k", type=int, default=50)
    parser.add_argument("--bootstrap", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=321)
    args = parser.parse_args()
    if args.k < 0 or args.max_per_sample < 2 or args.bootstrap < 10 or args.seed < 0: parser.error("Invalid k, cap, bootstrap count or seed.")
    args.out.mkdir(parents=True, exist_ok=True)
    genes = [s.strip() for s in args.genes.read_text().splitlines() if s.strip()]
    if len(genes) < 3 or len(set(genes)) != len(genes): parser.error("Invalid gene list.")
    raw = load_inputs(args.input, genes)
    keep = ((raw.group == "normal") & (raw.cell_type == args.normal_type)) | \
           ((raw.group == "malignant") & (raw.cell_type == args.tumor_type))
    selected = raw[keep].copy()
    if selected.empty or selected.group.nunique() != 2:
        raise ValueError("Need both target groups. Check --normal-type / --tumor-type against the annotation.")
    before = selected.groupby(["group", "donor_id", "sample_id"], observed=True).size().rename("raw_selected_cells")
    rates = (selected[genes] > 0).groupby(selected.group, observed=True).mean().T
    rates.to_csv(args.out / "clock_gene_detection.tsv", sep="\t", index_label="gene")
    zero = selected[genes].sum(axis=1) == 0
    zero_rates = (zero.groupby(selected.group, observed=True).sum()).to_dict()
    selected = selected.loc[~zero].copy()
    if selected.empty or selected.group.nunique() != 2: raise ValueError("Panel has no detected genes in a group.")
    selected = cap_by_sample(selected, args.max_per_sample, args.seed)
    after = selected.groupby(["group", "donor_id", "sample_id"], observed=True).size().rename("analyzed_cells")
    counts = pd.concat([before, after], axis=1).fillna(0).astype(int).reset_index()
    counts.to_csv(args.out / "cells_by_sample.tsv", sep="\t", index=False)
    coord, pca, effective_k, normal = fit_reference_coordinates(selected, genes, args.k)
    radius = np.linalg.norm(coord, axis=1)
    threshold = 0.1 * np.median(radius[normal])
    unstable = radius < threshold
    angles = np.arctan2(coord[:,1], coord[:,0]) % (2*np.pi)
    selected["angle_radians"] = angles
    selected["pc_radius"] = radius
    selected["near_center"] = unstable
    sample_rows = []
    for sample_id, frame in selected.groupby("sample_id", sort=True):
        phase, coherence = circular(frame.angle_radians.to_numpy())
        sample_rows.append(dict(sample_id=sample_id, donor_id=frame.donor_id.iloc[0],
                                group=frame.group.iloc[0], n_cells=len(frame),
                                sample_phase_rad=phase, within_sample_coherence=coherence,
                                near_center_fraction=float(frame.near_center.mean())))
    samples = pd.DataFrame(sample_rows)
    samples.to_csv(args.out / "sample_phases.tsv", sep="\t", index=False)
    donor_rows = []
    for (group, donor), frame in samples.groupby(["group", "donor_id"], sort=True):
        phase, within_donor_sample_R = circular(frame.sample_phase_rad.to_numpy())
        if len(frame) == 1:
            within_donor_sample_R = None  # One sample cannot assess replicate agreement.
        donor_rows.append(dict(group=group, donor_id=donor, n_samples=len(frame),
                               donor_phase_rad=phase, within_donor_sample_R=within_donor_sample_R,
                               mean_within_sample_coherence=float(frame.within_sample_coherence.mean())))
    donors = pd.DataFrame(donor_rows)
    donors.to_csv(args.out / "donor_phases.tsv", sep="\t", index=False)
    rng = np.random.default_rng(args.seed)
    group_summary = {}
    for group in ["normal", "malignant"]:
        sd = donors[donors.group == group]
        ss = samples[samples.group == group]
        if len(sd) < 3:
            raise ValueError(f"{group}: need >=3 donors; observed {len(sd)}. No statistical summary made.")
        r, ci = summary_ci(sd.donor_phase_rad.to_numpy(), args.bootstrap, rng)
        group_summary[group] = dict(donors=len(sd), samples=len(ss),
                                    analyzed_cells=int(ss.n_cells.sum()),
                                    donor_phase_concentration_R=r,
                                    approx_donor_bootstrap_95pct_CI=ci,
                                    mean_within_sample_coherence=float(ss.within_sample_coherence.mean()),
                                    near_center_fraction=float(np.mean(unstable[selected.group == group])))

    fig, axes = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
    palette = {"normal":"#238b86", "malignant":"#db6947"}
    for group in ["normal", "malignant"]:
        g = selected.group == group
        axes[0,0].scatter(coord[g,0], coord[g,1], s=3, alpha=.13,
                          label=group, color=palette[group], rasterized=True)
        angles_d = donors.loc[donors.group == group, "donor_phase_rad"].to_numpy()
        axes[0,1].hist(angles_d, bins=np.linspace(0,2*np.pi,13), alpha=.6,
                       label=f"{group} ({len(angles_d)} donors)",color=palette[group])
        ss = samples[samples.group == group]
        axes[1,0].scatter(ss.n_cells, ss.within_sample_coherence, alpha=.7,
                          color=palette[group],label=group)
    axes[0,0].set(xlabel="PC1",ylabel="PC2",title="Common normal-trained PCA reference")
    axes[0,0].legend()
    axes[0,1].set(xlabel="PCA angle (radians; no calibrated clock time)",
                   ylabel="Donors", title="Across-donor phase coverage")
    axes[0,1].legend()
    axes[1,0].set(xlabel="Analyzed cells in sample",ylabel="Sample resultant length",
                  ylim=(0,1.05), title="Within-sample coherence")
    axes[1,0].legend()
    axes[1,1].bar(["Normal", "Malignant"],
                  [group_summary[g]["donor_phase_concentration_R"] for g in ("normal","malignant")],
                  color=[palette[g] for g in ("normal","malignant")])
    axes[1,1].set(ylabel="Across-donor resultant length R",ylim=(0,1),
                   title="Phase concentration (descriptive)")
    fig.savefig(args.out / "phase_diagnostics.png", dpi=170)
    plt.close(fig)

    audit = dict(input_files=[str(p) for p in args.input], genes=genes,
                 python_version=sys.version.split()[0],
                 package_versions={name:importlib.metadata.version(name)
                                   for name in ("numpy","pandas","scipy","scikit-learn","matplotlib")},
                 panel_size=len(genes), normal_type=args.normal_type, tumor_type=args.tumor_type,
                 input_cells=int(len(raw)), selected_cells_before_zero_filter=int(keep.sum()),
                 excluded_zero_clock_panel_by_group={k:int(v) for k,v in zero_rates.items()},
                 max_cells_per_sample=args.max_per_sample, requested_knn_k=args.k,
                 sample_cap_rule="independent SHA256(seed, sample_id) RNG; candidates and outputs sorted by stable cell_id",
                 effective_knn_k_by_sample=effective_k, knn_scope="within sample only",
                 normalization="log1p(10000*raw_gene_UMI/full_cell_library_UMI)",
                 reference="one PCA fitted only on normal cells; 2D angle is NOT calibrated circadian time",
                 explained_variance_ratio=pca.explained_variance_ratio_.tolist(),
                 near_center_radius_threshold=float(threshold),
                 seed=args.seed, donor_bootstrap_reps=args.bootstrap,
                 interval_method="approximate 95% 2D bootstrap-mean-vector ellipse; assumes independent donors and fixed PCA fit",
                 limitations=["Phase model trained and evaluated on the same normal donor pool",
                              "PCA angular manifold and circadian origin not validated",
                              "The claimed 50-gene and custom CYCLOPS models are not specified in the slides",
                              "Donor bootstrap does not include PCA fitting uncertainty"])
    (args.out / "audit.json").write_text(json.dumps(audit, indent=2))
    (args.out / "summary.json").write_text(json.dumps(group_summary, indent=2))
    print(json.dumps(group_summary, indent=2))


if __name__ == "__main__": main()
