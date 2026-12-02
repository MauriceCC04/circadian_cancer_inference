"""Test slide 23's distributional hypothesis in Pal breast data with equal donor weights."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analyze_single_cell import (cap_by_sample, fit_reference_coordinates, load_inputs,
                                 normalized_panel, project_panel)


ROOT = Path(__file__).resolve().parent
REFERENCES = {"lp": "normal_LP", "basal": "normal_basal"}
GROUPS = ("malignant", "normal")
SEED = 321


def cell_metrics(frame):
    """Build a weighted Kuiper V and first-harmonic R evaluator for one group."""
    units = np.mod(frame["angle"].to_numpy(dtype=float), 2 * np.pi) / (2 * np.pi)
    if not np.isfinite(units).all():
        raise ValueError("Nonfinite fitted angle")
    donors, codes, sizes = np.unique(frame["donor_id"], return_inverse=True, return_counts=True)
    order = np.argsort(units)
    units, codes = units[order], codes[order]
    # The donor's vector is the mean over that donor's analyzed cells.
    phi = 2 * np.pi * units
    vectors = (np.bincount(codes, weights=np.cos(phi))
               + 1j * np.bincount(codes, weights=np.sin(phi))) / sizes
    per_cell = 1.0 / sizes[codes]

    def evaluate(multiplicity):
        donor_weights = multiplicity / multiplicity.sum()
        w = donor_weights[codes] * per_cell
        after = np.cumsum(w)
        before = after - w
        # Both sides of the ECDF jumps are needed, including tied angles.
        v = (after - units).max() + (units - before).max()
        return v, abs(donor_weights @ vectors)

    return donors, evaluate


def saved_metrics(frame):
    """Recover the donor's first-harmonic vector from sample direction and length."""
    frame = frame.copy()
    frame["vector_sum"] = (frame["n_cells"] * frame["within_sample_coherence"]
                           * np.exp(1j * frame["sample_phase_rad"]))
    by_donor = frame.groupby("donor_id")[["n_cells", "vector_sum"]].sum()
    vectors = (by_donor["vector_sum"] / by_donor["n_cells"]).to_numpy()

    def evaluate(multiplicity):
        return (abs(multiplicity @ vectors) / multiplicity.sum(),)

    return by_donor.index.to_numpy(), evaluate


def donor_resamples(donor_lists, repetitions):
    """Resample donors within shared, malignant-only and normal-only strata."""
    rng = np.random.default_rng(SEED)
    common = np.intersect1d(*donor_lists)
    strata = [common] + [np.setdiff1d(ids, common) for ids in donor_lists]
    draws = [np.zeros((repetitions, len(ids)), dtype=int) for ids in donor_lists]
    for ids in strata:
        if len(ids) == 0:
            continue
        counts = rng.multinomial(len(ids), np.full(len(ids), 1 / len(ids)), size=repetitions)
        for group_ids, group_draws in zip(donor_lists, draws):
            if ids[0] in group_ids:
                group_draws[:, np.searchsorted(group_ids, ids)] = counts
    return draws


def summarize(frame, metrics, names, reference, k, repetitions):
    functions = [metrics(frame.loc[frame.group == group]) for group in GROUPS]
    donor_lists = [ids for ids, _ in functions]
    if min(map(len, donor_lists)) < 3:
        raise ValueError("Each group needs at least three donors for the donor bootstrap.")
    draws = donor_resamples(donor_lists, repetitions)
    values = []
    boot = []
    for (ids, evaluate), samples in zip(functions, draws):
        values.append(np.asarray(evaluate(np.ones(len(ids)))))
        boot.append(np.asarray([evaluate(sample) for sample in samples]))
    delta = values[0] - values[1]
    lo, hi = np.quantile(boot[0] - boot[1], [0.025, 0.975], axis=0)
    return [dict(reference=reference, k=k, metric=name,
                 malignant_donors=len(donor_lists[0]), normal_donors=len(donor_lists[1]),
                 malignant=values[0][i], normal=values[1][i], difference=delta[i],
                 ci_low=lo[i], ci_high=hi[i]) for i, name in enumerate(names)]



def shuffled_panel(x, blocks, rng):
    """Shuffle nonzero magnitudes separately by sample and gene, retaining detections."""
    shuffled = x.copy()
    for col, indices in blocks:
        shuffled[indices, col] = rng.permutation(x[indices, col])
    return shuffled


def shuffle_control(selected, genes, reference, repetitions):
    x = normalized_panel(selected, genes)
    sample_ids = selected.sample_id.to_numpy()
    normal = selected.group.to_numpy() == "normal"
    blocks = []
    for sample in np.unique(sample_ids):
        idx = np.flatnonzero(sample_ids == sample)
        for col in range(x.shape[1]):
            nz = idx[x[idx, col] > 0]
            if len(nz) > 1:
                blocks.append((col, nz))
    rng = np.random.default_rng(SEED)
    gaps = []
    with threadpool_limits(limits=1):
        for run in range(repetitions + 1):
            panel = shuffled_panel(x, blocks, rng) if run else x
            differences = []
            for k in (0, 50):
                coords, _, _, _ = project_panel(panel, sample_ids, normal, k, svd_solver="full")
                angles = np.arctan2(coords[:, 1], coords[:, 0])
                frame = selected[["donor_id", "group"]].assign(angle=angles)
                values = []
                for group in GROUPS:
                    ids, evaluate = cell_metrics(frame.loc[frame.group == group])
                    values.append(evaluate(np.ones(len(ids)))[0])
                differences.append(values[0] - values[1])
            gaps.append([*differences, differences[1] - differences[0]])
    gaps = np.array(gaps)
    low, middle, high = np.quantile(gaps[1:], [0.025, 0.5, 0.975], axis=0)
    return [dict(reference=reference, contrast=name, observed=gaps[0, i],
                 shuffle_median=middle[i], shuffle_low=low[i], shuffle_high=high[i],
                 shuffled_ge_observed=int(np.sum(gaps[1:, i] >= gaps[0, i])),
                 shuffles=repetitions) for i, name in enumerate(("V_k0", "V_k50", "V_gain"))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT, help="slides_reproduction directory")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--shuffle-control", action="store_true",
                      help="Refit both pipelines after 99 within-sample magnitude shuffles")
    mode.add_argument("--saved-only", action="store_true",
                        help="Recover R from the earlier k=0 sample summaries")
    parser.add_argument("--bootstrap", type=int, default=2000)
    args = parser.parse_args()
    if args.bootstrap < 100:
        parser.error("--bootstrap must be at least 100")
    root = args.root
    # Match the 17 genes recorded in both supplied Pal k=0 audit.json files.
    genes = [g for g in (ROOT / "slide_clock_genes.txt").read_text().split() if g != "RORB"]
    if len(genes) != 17 or len(set(genes)) != 17:
        raise ValueError("Expected the Pal pilot's 17 distinct panel genes.")
    rows = []
    for tag, reference in REFERENCES.items():
        if args.saved_only:
            path = root / "results" / f"pal_{tag}_tnbc_k0" / "sample_phases.tsv"
            frame = pd.read_csv(path, sep="\t", dtype={"donor_id": str})
            rows.extend(summarize(frame, saved_metrics, ["R"], reference, 0, args.bootstrap))
            continue
        base = root / "data" / "pal"
        paths = [base / f"normal_{tag}.tsv.gz", base / "malignant_tnbc.tsv.gz"]
        for path in paths:
            if not path.is_file():
                parser.error(f"Missing Pal cell export: {path}. Use --saved-only for the prior k=0 R check.")
        raw = load_inputs(paths, genes)
        keep = (((raw.group == "normal") & (raw.cell_type == reference))
                | ((raw.group == "malignant") & (raw.cell_type == "malignant_TNBC")))
        selected = cap_by_sample(raw.loc[keep & (raw[genes].sum(axis=1) > 0)], 500, SEED)
        if set(selected.group) != set(GROUPS):
            raise ValueError(f"Check the exported group and cell type labels for {reference}.")
        if args.shuffle_control:
            rows.extend(shuffle_control(selected, genes, reference, 99))
            continue
        for k in (0, 50):
            coords, _, _, _ = fit_reference_coordinates(selected, genes, k, svd_solver="full")
            phases = selected[["group", "donor_id"]].assign(angle=np.arctan2(coords[:, 1], coords[:, 0]))
            rows.extend(summarize(phases, cell_metrics, ["V", "R"], reference, k, args.bootstrap))
    result = pd.DataFrame(rows)
    out = root / "results" / "slide23_pal"
    out.mkdir(parents=True, exist_ok=True)
    name = "saved_sample_R.tsv" if args.saved_only else "donor_weighted_V_R.tsv"
    if args.shuffle_control:
        name = "within_sample_shuffle_V.tsv"
    result.to_csv(out / name, sep="\t", index=False, float_format="%.8f")
    print(result.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    print(f"\nWrote {out / name}")


if __name__ == "__main__":
    main()
