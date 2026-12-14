"""Reference-anchored phase: gene rhythms are fixed from a timed reference, not learned.

Model for a unit s (mouse pseudobulk, pool or cell) and clock gene g, on the natural-log scale:

    x[s, g] = m[g] + a[g] cos(theta[s]) + b[g] sin(theta[s]) + noise

a, b come from an independent timed data set (``atger_clock_reference.tsv``), so theta is in
real hours (ZT) with no rotation or reflection to learn, and there is no uniformity term and
nothing that can collapse. Only the gene levels m[g] (platform-specific) are estimated from the
target data, without time labels.

Two estimators
--------------
``projection``  centre every gene across units, then regress each unit on [a, b]. The fitted
                2-vector's angle is the phase and its length the amplitude relative to the
                reference. Centring subtracts the mean phasor, so truly bunched phases are
                pushed apart (the same failure as the learned models).
``anchored``    joint least squares over m and theta with unit amplitude (the reference
                amplitude is trusted). Known amplitude is what makes phase spread identifiable.
                With only two distinct true phases the pair is still ambiguous between two
                mirror solutions with the same gap, so read the gap and R there, not the
                absolute error.

Units: ``pseudobulk`` (one per mouse), ``random`` / ``knn`` pools of k cells from one mouse
(counts summed), ``single`` cells. Expression is ln((count + 0.5) / depth * 1e4).

This is an extension (slide 26 territory), not part of the slides reproduction.
"""

from __future__ import annotations

import argparse
import itertools
import json
import platform
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import cells  # noqa: E402
from benchmark import SCENARIOS, equal_mouse_weights, mouse_means, scenario_rows  # noqa: E402
from features import pool_members  # noqa: E402

UNITS = ("pseudobulk", "random", "knn", "single")
METHODS = ("projection", "anchored")
GRID = np.linspace(0, 2 * np.pi, 720, endpoint=False)


def load_reference(path, min_r2=0.5):
    ref = pd.read_csv(path, sep="\t")
    return ref[ref.partial_r2 >= min_r2].reset_index(drop=True)


def unit_expression(data, rows, cols, unit, k, seed):
    """ln((summed count + 0.5) / summed depth * 1e4) per unit, and each unit's mouse."""
    counts = data.counts[rows][:, cols].toarray().astype(float)
    depth = data.depth[rows]
    mouse = data.mouse[rows]
    if unit == "pseudobulk":
        names = [m for m in data.mice.mouse if m in set(mouse)]
        c = np.vstack([counts[mouse == m].sum(axis=0) for m in names])
        d = np.array([depth[mouse == m].sum() for m in names])
        return np.log((c + 0.5) / d[:, None] * 1e4), np.array(names)
    if unit == "single":
        return np.log((counts + 0.5) / depth[:, None] * 1e4), mouse
    features = np.log1p(1e4 * counts / depth[:, None])  # neighbour search as in the minibulk arms
    c, d = np.empty_like(counts), np.empty_like(depth)
    for m, members in pool_members(features, mouse, unit, k, seed).items():
        c[mouse == m] = counts[members].sum(axis=1)
        d[mouse == m] = depth[members].sum(axis=1)
    return np.log((c + 0.5) / d[:, None] * 1e4), mouse


def projection(x, basis, weights):
    centred = x - np.sum(weights[:, None] * x, axis=0)
    coef, *_ = np.linalg.lstsq(basis, centred.T, rcond=None)
    return np.arctan2(coef[1], coef[0]) % (2 * np.pi), np.hypot(coef[0], coef[1])


def _alternate(x, basis, weights, theta, max_iter=500):
    curves = np.column_stack([np.cos(GRID), np.sin(GRID)]) @ basis.T  # grid x genes
    for _ in range(max_iter):
        fitted = np.column_stack([np.cos(theta), np.sin(theta)]) @ basis.T
        level = np.sum(weights[:, None] * (x - fitted), axis=0)
        resid = x - level
        # squared error to every grid curve, per unit
        sse = (np.sum(resid**2, axis=1)[:, None] - 2 * resid @ curves.T + np.sum(curves**2, axis=1)[None, :])
        new = GRID[np.argmin(sse, axis=1)]
        if np.array_equal(new, theta):
            break
        theta = new
    fitted = np.column_stack([np.cos(theta), np.sin(theta)]) @ basis.T
    level = np.sum(weights[:, None] * (x - fitted), axis=0)
    return theta, float(np.sum(weights[:, None] * (x - level - fitted)**2))


def anchored(x, basis, weights):
    """Unit-amplitude joint fit. Starts: the projection phases, squeezed toward their mean."""
    start, _ = projection(x, basis, weights)
    centre = np.angle(np.sum(weights * np.exp(1j * start)))
    offset = np.angle(np.exp(1j * (start - centre)))
    best = None
    for squeeze in (1.0, 0.75, 0.5, 0.25, 0.1):
        init = GRID[np.argmin(np.abs(np.angle(np.exp(1j * (GRID[None, :] - (centre + squeeze * offset)[:, None])))), axis=1)]
        theta, sse = _alternate(x, basis, weights, init)
        if best is None or sse < best[1] - 1e-12:
            best = (theta, sse, squeeze)
    return best


def circ_err_hours(pred_rad, hours):
    return np.abs((pred_rad * 12 / np.pi - hours + 12) % 24 - 12)


def run_arm(data, ref, scenario, unit, method, *, k=50, seed=20261203, permutations=999, minor_cap=100):
    rows = scenario_rows(data, scenario, minor_cap)
    genes = [g for g in ref.gene if g in set(data.genes)]
    sub = ref.set_index("gene").loc[genes]
    cols = data.gene_index(genes)
    x, mouse = unit_expression(data, rows, cols, unit, k, seed)
    basis = sub[["a_ln", "b_ln"]].to_numpy()
    weights = equal_mouse_weights(mouse)
    if method == "projection":
        theta, amplitude = projection(x, basis, weights)
        extra = dict(median_amplitude_vs_reference=float(np.median(amplitude)))
    else:
        theta, sse, squeeze = anchored(x, basis, weights)
        extra = dict(weighted_sse=sse, selected_start_squeeze=squeeze)
    mice = [m for m in data.mice.mouse if m in set(mouse)]
    hours = data.mice.set_index("mouse").zt.loc[mice].to_numpy(float)
    means = mouse_means(theta, mouse, mice)
    err = circ_err_hours(means, hours)
    # one free constant offset (no reflection): separates a systematic lag from scatter
    offset = np.angle(np.sum(np.exp(1j * (hours * np.pi / 12 - means))))
    err_offset = circ_err_hours(means + offset, hours)
    # With two distinct true phases the unit-amplitude fit has a mirror solution with the same error:
    # reflect about the mean direction and add half a cycle. Reported so the ambiguity is visible.
    centre = np.angle(np.mean(np.exp(1j * means)))
    mirror_err = circ_err_hours(2 * centre - means + np.pi, hours)
    rng = np.random.default_rng(np.random.SeedSequence([seed, 99]))
    null = np.array([circ_err_hours(means, rng.permutation(hours)).mean() for _ in range(permutations)])
    z = {zt: np.mean(np.exp(1j * means[hours == zt])) for zt in np.unique(hours)}
    gap = float(abs(np.angle(z[0] / z[6])) * 12 / np.pi) if 0 in z and 6 in z else np.nan
    within = [abs(np.mean(np.exp(1j * theta[mouse == m]))) for m in mice]
    summary = dict(
        scenario=scenario, unit=unit, method=method, k=k if unit in ("random", "knn") else np.nan, seed=seed,
        mice=len(mice), units=len(x), genes=",".join(genes),
        abs_mae_hours=float(err.mean()), null_median_mae_hours=float(np.median(null)) if permutations else np.nan,
        permutation_p=float((1 + np.sum(null <= err.mean())) / (1 + permutations)) if permutations else np.nan,
        mirror_solution_mae_hours=float(mirror_err.mean()),
        constant_offset_hours=float(offset * 12 / np.pi), mae_after_offset_hours=float(err_offset.mean()),
        true_R_collection_times=float(abs(np.mean(np.exp(1j * hours * np.pi / 12)))),
        inferred_R_mouse_means=float(abs(np.mean(np.exp(1j * means)))),
        zt0_zt6_gap_hours=gap, median_within_mouse_R=float(np.median(within)), **extra)
    per_mouse = pd.DataFrame(dict(scenario=scenario, unit=unit, method=method, mouse=mice, zt=hours,
                                  inferred_zt=(means * 12 / np.pi) % 24, abs_error_hours=err, within_mouse_R=within))
    return summary, per_mouse


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=("droin", "synthetic"), default="droin")
    ap.add_argument("--archive", type=Path, default=cells.REPO / "slides_reproduction/data/GSE145197/GSE145197_RAW.tar")
    ap.add_argument("--reference", type=Path, default=HERE / "atger_clock_reference.tsv")
    ap.add_argument("--min-r2", type=float, default=0.5, help="reference partial R^2 needed to use a gene")
    ap.add_argument("--out", type=Path, default=HERE / "results/droin_anchored_v1")
    ap.add_argument("--k", type=int, default=50)
    ap.add_argument("--seed", type=int, default=20261203)
    ap.add_argument("--permutations", type=int, default=999)
    args = ap.parse_args()
    if args.source == "synthetic":
        data, ref = cells.synthetic(), synthetic_reference()
    else:
        data, ref = cells.read_droin(args.archive), load_reference(args.reference, args.min_r2)
    results = [run_arm(data, ref, sc, unit, method, k=args.k, seed=args.seed, permutations=args.permutations)
               for sc, unit, method in itertools.product(SCENARIOS, UNITS, METHODS)]
    args.out.mkdir(parents=True, exist_ok=True)
    summary = pd.DataFrame([r[0] for r in results])
    summary.to_csv(args.out / "summary.tsv", sep="\t", index=False)
    pd.concat([r[1] for r in results]).to_csv(args.out / "per_mouse.tsv", sep="\t", index=False)
    import scipy
    (args.out / "run_config.json").write_text(json.dumps(dict(
        command=sys.argv, args={k: str(v) for k, v in vars(args).items()}, source=data.source,
        reference=ref.to_dict("records"), cells=int(len(data.mouse)), python=platform.python_version(),
        numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__), indent=1))
    show = ["scenario", "unit", "method", "abs_mae_hours", "permutation_p", "mirror_solution_mae_hours",
            "true_R_collection_times", "inferred_R_mouse_means", "zt0_zt6_gap_hours"]
    print(summary[show].round(2).to_string(index=False))


def synthetic_reference():
    peaks = cells.synthetic_peaks()
    return pd.DataFrame([dict(gene=g, a_ln=np.cos(2 * np.pi * h / 24), b_ln=np.sin(2 * np.pi * h / 24),
                              amplitude_ln=1.0, peak_zt=h, partial_r2=1.0) for g, h in peaks.items()])


if __name__ == "__main__":
    main()
