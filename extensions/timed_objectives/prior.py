"""Reference-prior phase model (option 1: make the timed reference the method).

Every untimed method so far gained nothing from training: the signal came from the gene set and,
when it worked, from a timed reference (Atger liver). ``anchored.py`` already fixes each gene's
rhythm at its reference value (lambda = inf). This module asks whether letting the rhythms move
toward the target data, while shrinking them toward the reference (CYCLOPS 2.0-style acrophase
prior, here a ridge penalty on each gene's cosine/sine coefficients), improves on that.

Model, per training cohort (mouse pseudobulks, equal mouse weights w):
    x[s, g] ~ level[g] + a[g] cos(theta[s]) + b[g] sin(theta[s])
    minimise  sum_s w_s ||x_s - fit_s||^2 + lam * sum_g ||(a_g, b_g) - (a0_g, b0_g)||^2
Alternate: closed-form ridge for (level, a, b) given theta; grid search for theta given rhythms.
Start from the fixed-reference anchored fit. lam = inf reproduces ``anchored.anchored``.

Held-out mouse: phase read from its expression with the training cohort's fitted rhythms only.
No collection time is used for fitting or for choosing lam: lam is chosen by inner leave-one-mouse-out
reconstruction error of the expression (label-free).

Controls:
  * shuffled_prior: the same reference coefficients assigned to random non-reference genes. If this
    still recovers time, the gain is from cohort structure (e.g. processing batch), not the prior.
  * permutation p over whole-mouse labels, ZT0-ZT6 separation and inferred R for bunched times.
"""

from __future__ import annotations

import argparse
import json
import platform
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import anchored  # noqa: E402
import cells  # noqa: E402
from benchmark import SCENARIOS, scenario_rows  # noqa: E402

GRID = anchored.GRID
LAMBDAS = (0.0, 0.03, 0.1, 0.3, 1.0, 3.0, np.inf)
SIZES = (30, 100, 300)


def pseudobulk(data, rows):
    mice = [m for m in data.mice.mouse if np.any(data.mouse[rows] == m)]
    counts = np.vstack([np.asarray(data.counts[rows][data.mouse[rows] == m].sum(axis=0)).ravel() for m in mice])
    depth = counts.sum(axis=1)
    return np.log((counts + 0.5) / depth[:, None] * 1e4), np.array(mice)


def ridge_rhythms(x, theta, w, c0, lam):
    """Weighted LS of x on [1, cos, sin], (a, b) shrunk toward c0 (genes x 2). Returns genes x 3."""
    if np.isinf(lam):
        fitted = np.column_stack([np.cos(theta), np.sin(theta)]) @ c0.T
        return np.column_stack([w @ (x - fitted), c0])
    d = np.column_stack([np.ones(len(theta)), np.cos(theta), np.sin(theta)])
    pen = np.diag([0.0, lam, lam])
    lhs = d.T @ (w[:, None] * d) + pen + 1e-9 * np.eye(3)
    rhs = d.T @ (w[:, None] * x) + pen @ np.vstack([np.zeros(len(c0)), c0.T])
    return np.linalg.solve(lhs, rhs).T


def read_phase(x, coef):
    """Grid phase minimising squared error for each row of x (units x genes)."""
    curves = coef[:, 0][None, :] + np.column_stack([np.cos(GRID), np.sin(GRID)]) @ coef[:, 1:].T
    sse = np.sum(x**2, axis=1)[:, None] - 2 * x @ curves.T + np.sum(curves**2, axis=1)[None, :]
    return GRID[np.argmin(sse, axis=1)], sse.min(axis=1)


def fit(x, c0, lam, max_iter=200):
    w = np.full(len(x), 1 / len(x))
    theta, _, _ = anchored.anchored(x, c0, w)
    for _ in range(max_iter):
        coef = ridge_rhythms(x, theta, w, c0, lam)
        new, _ = read_phase(x, coef)
        if np.array_equal(new, theta):
            break
        theta = new
    return theta, ridge_rhythms(x, theta, w, c0, lam)


def choose_lambda(x, c0, lambdas=LAMBDAS):
    """Label-free: inner leave-one-mouse-out reconstruction error of held-out expression."""
    scores = {}
    for lam in lambdas:
        err = 0.0
        for i in range(len(x)):
            tr = np.arange(len(x)) != i
            _, coef = fit(x[tr], c0, lam)
            _, sse = read_phase(x[i:i + 1], coef)
            err += sse[0]
        scores[lam] = err / len(x)
    return min(scores, key=scores.get), scores


def lomo(x, hours, c0, lam):
    """lam may be 'auto' (nested label-free choice) or a number."""
    pred, chosen = np.full(len(x), np.nan), []
    for i in range(len(x)):
        tr = np.arange(len(x)) != i
        use = choose_lambda(x[tr], c0)[0] if lam == "auto" else lam
        chosen.append(use)
        _, coef = fit(x[tr], c0, use)
        pred[i] = read_phase(x[i:i + 1], coef)[0][0]
    return pred, chosen


def score(pred, hours, rng, permutations):
    err = anchored.circ_err_hours(pred, hours)
    null = np.array([anchored.circ_err_hours(pred, rng.permutation(hours)).mean() for _ in range(permutations)])
    z = np.exp(1j * pred)
    out = dict(heldout_abs_mae_hours=float(err.mean()), heldout_median_error_hours=float(np.median(err)),
               permutation_p=float((1 + np.sum(null <= err.mean())) / (1 + permutations)),
               inferred_R=float(abs(z.mean())), true_R=float(abs(np.exp(1j * hours * np.pi / 12).mean())))
    if set(np.unique(hours)) == {0.0, 6.0}:
        gap = np.angle(z[hours == 6].mean() / z[hours == 0].mean()) * 12 / np.pi
        out["zt0_zt6_gap_hours"] = float(abs(gap))
    return out


def run(data, wide_ref, *, scenarios=SCENARIOS, sizes=SIZES, lambdas=("auto",) + LAMBDAS,
        seed=20261203, permutations=999, shuffled=True):
    rng = np.random.default_rng(np.random.SeedSequence([seed, 91]))
    present = wide_ref[wide_ref.gene.isin(set(data.genes))].reset_index(drop=True)
    ref_genes = set(present.gene)
    zt = data.mice.set_index("mouse").zt
    rows_out, per_mouse = [], []
    for scenario in scenarios:
        logx, mice = pseudobulk(data, scenario_rows(data, scenario))
        hours = zt.loc[mice].to_numpy(float)
        expressed = np.flatnonzero(np.isfinite(logx).all(axis=0) & (logx.min(axis=0) > np.log(0.5 / 1e6 * 1e4) + 1))
        for n in sizes:
            if len(present) < n:
                continue
            ref = present.head(n)
            panels = {"reference": (data.gene_index(list(ref.gene)), ref[["a_ln", "b_ln"]].to_numpy())}
            if shuffled:
                pool = np.array([j for j in expressed if data.genes[j] not in ref_genes])
                panels["shuffled_prior"] = (rng.choice(pool, size=n, replace=False), ref[["a_ln", "b_ln"]].to_numpy())
            for panel, (cols, c0) in panels.items():
                for lam in (lambdas if panel == "reference" else ("auto", np.inf)):
                    pred, chosen = lomo(logx[:, cols], hours, c0, lam)
                    s = score(pred, hours, np.random.default_rng(np.random.SeedSequence([seed, 92])), permutations)
                    lam_name = "auto" if lam == "auto" else ("inf" if np.isinf(lam) else f"{lam:g}")
                    rows_out.append(dict(scenario=scenario, panel=panel, n_genes=n, lam=lam_name, mice=len(mice),
                                         lam_chosen=";".join("inf" if np.isinf(c) else f"{c:g}" for c in chosen),
                                         **s))
                    per_mouse += [dict(scenario=scenario, panel=panel, n_genes=n, lam=lam_name, mouse=m, zt=h,
                                       pred_zt=float(p * 12 / np.pi % 24)) for m, h, p in zip(mice, hours, pred)]
                    print(scenario, panel, n, lam_name, {k: round(v, 3) for k, v in s.items()}, flush=True)
    return pd.DataFrame(rows_out), pd.DataFrame(per_mouse)


def synthetic_setup(seed=7, ref_noise_hours=3.0, ref_amp_scale=(0.3, 2.0)):
    """Synthetic cohort with a deliberately miscalibrated reference (wrong peaks, wrong amplitudes)."""
    data = cells.synthetic(n_rhythmic=300)
    peaks = cells.synthetic_rhythmic_peaks(7, 300)
    rng = np.random.default_rng(seed)
    ref_peaks = (peaks + rng.normal(0, ref_noise_hours, len(peaks))) % 24
    amp = 0.8 * rng.uniform(*ref_amp_scale, len(peaks))
    wide = pd.DataFrame(dict(gene=[f"RHY{i}" for i in range(300)], a_ln=amp * np.cos(2 * np.pi * ref_peaks / 24),
                             b_ln=amp * np.sin(2 * np.pi * ref_peaks / 24), amplitude_ln=amp, peak_zt=ref_peaks,
                             partial_r2=1.0))
    return data, wide


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=("droin", "synthetic"), default="droin")
    ap.add_argument("--archive", type=Path, default=cells.REPO / "slides_reproduction/data/GSE145197/GSE145197_RAW.tar")
    ap.add_argument("--wide-reference", type=Path, default=HERE / "atger_rhythmic_reference.tsv")
    ap.add_argument("--out", type=Path, default=HERE / "results/droin_prior_v1")
    ap.add_argument("--seed", type=int, default=20261203)
    ap.add_argument("--permutations", type=int, default=999)
    ap.add_argument("--sizes", type=int, nargs="+", default=list(SIZES))
    args = ap.parse_args()
    if args.source == "synthetic":
        data, wide = synthetic_setup()
    else:
        data = cells.read_droin(args.archive)
        wide = pd.read_csv(args.wide_reference, sep="\t")
    args.out.mkdir(parents=True, exist_ok=True)
    summary, per_mouse = run(data, wide, sizes=tuple(args.sizes), seed=args.seed, permutations=args.permutations)
    summary.to_csv(args.out / "prior_summary.tsv", sep="\t", index=False)
    per_mouse.to_csv(args.out / "prior_per_mouse.tsv", sep="\t", index=False)
    (args.out / "run_config.json").write_text(json.dumps(dict(
        command=sys.argv, args={k: str(v) for k, v in vars(args).items()}, source=data.source,
        cells=int(len(data.mouse)), genes=int(len(data.genes)), python=platform.python_version(),
        numpy=np.__version__, pandas=pd.__version__), indent=1))
    cols = ["scenario", "panel", "n_genes", "lam", "heldout_abs_mae_hours", "permutation_p", "inferred_R", "true_R",
            "zt0_zt6_gap_hours", "lam_chosen"]
    print(summary.reindex(columns=cols).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
