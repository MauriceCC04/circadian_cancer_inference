"""Positive controls for conditional k=0 peak intervals in the shared-cap cohort.

Jointly permute the two normalized expression columns across cells within donor,
then multiply each by a positive sinusoid. This preserves donor detection counts
and joint zeros exactly. The expected response has known harmonic amplitude and
phase at the saved angles. Permutation removes the original association with
depth and phase. All donors in the current cohort have one sample. For a donor
with multiple samples this generator pools its expression background, while
the fitting and bootstrap retain sample fixed effects and sample sizes.

Use 0.5x, 1x, 2x and 4x each gene's fitted donor amplitude (a noisy benchmark),
plus an unmodulated null. When amplitude exceeds the empirical mean, raise the
intercept enough to keep all originally positive values positive. Report the
intercept and injected amplitude explicitly. Phase orientation varies at random.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from pal_peak_uncertainty import SEED, ROOT, TARGETS, peak_bounds, saved_donor_blocks
from pal_pooled_peaks import fit_peaks


def bootstrap_maps(x, samples, repetitions, rng):
    """Linear maps from responses to harmonic coefficients for paired cell draws."""
    groups = [np.flatnonzero(samples == s) for s in np.unique(samples)]
    maps = np.zeros((repetitions, 2, len(x)))
    valid = np.zeros(repetitions, dtype=bool)
    for i in range(repetitions):
        centered = x.copy()
        weights = np.zeros(len(x))
        for idx in groups:
            n = len(idx)
            w = rng.multinomial(n, np.full(n, 1 / n))
            weights[idx] = w
            centered[idx] -= w @ x[idx] / n
        scale = np.sqrt(weights)
        weighted = scale[:, None] * centered
        if np.linalg.matrix_rank(weighted) == 4:
            maps[i] = np.linalg.pinv(weighted)[-2:] * scale
            valid[i] = True
    return maps, valid


def simulate(block, genes, simulations, bootstraps, rng):
    counts = block[TARGETS].to_numpy(dtype=float)
    depth = block.library_size.to_numpy() - counts.sum(axis=1)
    angle = block.angle_k0_rad.to_numpy()
    samples = block.sample_id.to_numpy()
    y = np.log1p(10000 * counts / depth[:, None])
    mean = y.mean(axis=0)
    x = np.column_stack((np.log(depth), (block[genes] > 0).sum(axis=1), np.cos(angle), np.sin(angle)))
    for s in np.unique(samples):
        x[samples == s] -= x[samples == s].mean(axis=0)
    observed = fit_peaks(x, y, counts, np.ones(len(x)))
    # Centered design columns are orthogonal to sample intercepts.
    base = dict(cells=len(x), observed_status=observed["status"])
    for j, g in enumerate(TARGETS):
        base[g + "_detected"] = int((counts[:, j] > 0).sum())
        base[g + "_observed_amplitude"] = observed[g + "_amplitude"]
    if observed["status"] != "ok":
        return [], base
    point_map = np.linalg.pinv(x)[-2:]
    maps, valid = bootstrap_maps(x, samples, bootstraps, rng)
    observed_amp = np.linalg.norm(point_map @ y, axis=0)
    grid = [(0., np.nan)] + [(a, d) for a in (0.5, 1., 2., 4.) for d in (0., 6., 12.)]
    rows = []
    for multiple, truth in grid:
        amp = multiple * observed_amp
        intercept = np.maximum(mean, 1.01 * amp)
        for rep in range(simulations):
            start = rng.uniform(-np.pi, np.pi)
            lag = 0 if multiple == 0 else rng.choice([-1, 1]) * truth * np.pi / 12
            wave = np.cos(angle[:, None] - np.array([start, start + lag]))
            response = y[rng.permutation(len(y))] * ((intercept + amp * wave) / mean)
            h = point_map @ response
            sep = abs(np.angle(np.exp(1j * np.diff(np.arctan2(h[1], h[0]))[0]))) * 12 / np.pi
            errors = np.linalg.norm(maps @ response - h, axis=1)
            errors[~valid] = np.inf
            radii = np.quantile(errors, 0.975, axis=0, method="higher")
            estimable = (np.linalg.norm(h, axis=0) > 1e-10).all()
            lo, hi, _ = peak_bounds(h, radii, sep) if estimable else (0., 12., None)
            row = dict(multiple=multiple, truth_24=truth, simulation=rep+1, point_ok=estimable,
                       estimate_24=sep if estimable else np.nan, low_24=lo, high_24=hi,
                       width_24=hi-lo, full_range=(lo == 0 and hi == 12),
                       covered=np.nan if multiple == 0 else float(lo <= truth <= hi),
                       # True only if the interval retains the truth and excludes BOTH other grid values.
                       distinguishes=np.nan if multiple == 0 else float(lo <= truth <= hi and
                           all(not lo <= other <= hi for other in (0, 6, 12) if other != truth)))
            for j, g in enumerate(TARGETS):
                row[g + "_injected_amplitude"] = amp[j]
                row[g + "_intercept"] = intercept[j]
            rows.append(row)
    return rows, base


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--simulations", type=int, default=100)
    parser.add_argument("--bootstraps", type=int, default=499)
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    if args.simulations < 1 or args.bootstraps < 100:
        parser.error("Use positive simulations and at least 100 bootstraps.")
    rng = np.random.default_rng(args.seed)
    records, audit = [], []
    with threadpool_limits(limits=1):
        for ref, group, donor, b, genes in saved_donor_blocks(args.root):
            rows, info = simulate(b, genes, args.simulations, args.bootstraps, rng)
            key = dict(reference=ref, group=group, donor=donor, seed=args.seed,
                       simulations=args.simulations, bootstraps=args.bootstraps)
            records.extend(dict(**key, **r) for r in rows)
            audit.append(dict(**key, **info))
    out = args.root / "results/slide25_pal_shared_cap/peak_recovery"
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(audit).to_csv(out / "donors.tsv", sep="\t", index=False)
    table = pd.DataFrame(records)
    if table.empty:
        raise ValueError("No eligible donors. See donors.tsv.")
    table.to_csv(out / "simulations.tsv.gz", sep="\t", index=False)
    summary = table.groupby(["reference", "group", "multiple", "truth_24"], dropna=False).agg(
        donors=("donor", "nunique"), trials=("simulation", "size"), coverage=("covered", "mean"),
        median_width_24=("width_24", "median"), full_range_rate=("full_range", "mean"),
        distinguishes_rate=("distinguishes", "mean")).reset_index()
    summary.to_csv(out / "summary.tsv", sep="\t", index=False)
    print(summary.query("multiple == 1").round(3).to_string(index=False))
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
