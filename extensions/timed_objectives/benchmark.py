"""Exploratory benchmark: does the training objective shape the inferred phase distribution?

Arms = scenario x gene set x pooling x objective x seed. For every arm:

1. Leave-one-mouse-out (LOMO). Features are chosen and the model is fitted on
   training mice only; the held-out mouse's phase is the circular mean of its
   cells. Rotation and reflection are learned from training mice' collection
   times only (equal mouse weight), as in
   ``slides_reproduction/validate_timed_hepatocytes.py``. Primary metric: mean
   absolute circular error in hours. Null: whole-mouse permutations of
   collection times, reusing the fitted folds.
2. Full fit on all scenario mice (no time labels). Readouts: inferred phase
   concentration (resultant length R of mouse mean phases and of cells, both
   with equal mouse weight; cell Kuiper V) against the true concentration of
   collection times, plus how well clock genes follow the inferred phase
   (cosinor R^2; independent evidence only for the ``screened`` arm).

Scenarios manipulate the true time distribution: ``balanced`` (all mice),
``half_cycle`` (ZT0 and ZT6 mice only) and ``dominant`` (all mice, ZT0 mice
keep every cell, others keep ``--minor-cap`` cells).

This is an extension (slide 26 future work), not a reproduction of slides 10-25.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
import itertools
import json
import multiprocessing as mp
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from threadpoolctl import threadpool_limits  # noqa: E402

import cells  # noqa: E402
from features import GENE_SETS, POOLINGS, gene_columns, pool  # noqa: E402
from objectives import OBJECTIVES, FitConfig, fit  # noqa: E402
from census_cyclops.circular import kuiper_statistic  # noqa: E402

SCENARIOS = ("balanced", "half_cycle", "dominant")
_DATA = None


def scenario_rows(data, scenario, minor_cap=100, seed=321):
    zt = data.mice.set_index("mouse").zt
    cell_zt = zt.loc[data.mouse].to_numpy()
    if scenario == "balanced":
        return np.arange(len(data.mouse))
    if scenario == "half_cycle":
        return np.flatnonzero(np.isin(cell_zt, (0, 6)))
    if scenario == "dominant":
        rng = np.random.default_rng(seed)
        keep = []
        for m in data.mice.mouse:
            idx = np.flatnonzero(data.mouse == m)
            if zt[m] != 0 and len(idx) > minor_cap:
                idx = np.sort(rng.choice(idx, minor_cap, replace=False))
            keep.append(idx)
        return np.concatenate(keep)
    raise ValueError(scenario)


def register(axes, times):
    """Rows of axes are folds (held-out mouse i); columns are mouse mean angles.

    times: draws x mice in hours. Returns predicted hours, draws x mice.
    """
    truth = np.exp(1j * times * np.pi / 12)
    pred = np.empty(times.shape)
    for i, angles in enumerate(axes):
        train = np.arange(len(angles)) != i
        pos = truth[:, train] @ np.exp(-1j * angles[train])
        neg = truth[:, train] @ np.exp(1j * angles[train])
        forward = abs(pos) >= abs(neg)
        rotation = np.angle(np.where(forward, pos, neg))
        pred[:, i] = ((rotation + np.where(forward, angles[i], -angles[i])) * 12 / np.pi) % 24
    return pred


def in_sample_error(angles, hours):
    truth = np.exp(1j * hours * np.pi / 12)
    best = None
    for sign in (1, -1):
        rotation = np.angle(np.sum(truth * np.exp(-1j * sign * angles)))
        pred = ((rotation + sign * angles) * 12 / np.pi) % 24
        err = np.abs((pred - hours + 12) % 24 - 12).mean()
        best = err if best is None else min(best, err)
    return best


def mouse_means(phases, mouse, mice):
    out = []
    for m in mice:
        p = phases[(mouse == m) & np.isfinite(phases)]
        v = np.mean(np.exp(1j * p)) if len(p) else 0
        out.append(np.angle(v) if abs(v) > 1e-12 else np.nan)
    return np.array(out)


def equal_mouse_weights(mouse):
    s = pd.Series(mouse)
    w = 1.0 / s.map(s.value_counts()).to_numpy(float)
    return w / w.sum()


def run_arm(arm, data=None, *, k=50, permutations=999, fit_overrides=None, n_screen=100, minor_cap=100):
    data = data if data is not None else _DATA
    scenario, gene_set, pooling, objective, seed = arm
    started = time.time()
    rows = scenario_rows(data, scenario, minor_cap)
    mouse = data.mouse[rows]
    mice = [m for m in data.mice.mouse if m in set(mouse)]
    hours = data.mice.set_index("mouse").zt.loc[mice].to_numpy(float)
    cfg = FitConfig(objective=objective, seed=int(seed), **(fit_overrides or {}))

    def features(train_mask):
        cols = gene_columns(data, gene_set, rows[train_mask], n_select=n_screen)
        x = data.log_normalized(rows, cols)
        return cols, pool(x, mouse, pooling, k, seed)

    axes = np.empty((len(mice), len(mice)))
    fold_notes = []
    for i, held in enumerate(mice):
        train = mouse != held
        cols, x = features(train)
        model, diag = fit(x[train], cfg)
        axes[i] = mouse_means(model.predict(x), mouse, mice)
        fold_notes.append(dict(held_out=held, n_features=len(cols), collapsed=diag["collapsed_R_above_0_999"],
                               late=diag["late_improvement_share"], epoch=diag["selected_epoch"]))
    if not np.isfinite(axes).all():
        lomo = dict(lomo_mae_hours=np.nan, lomo_median_error_hours=np.nan, permutation_p=np.nan)
        errors0 = np.full(len(mice), np.nan)
        pred0 = np.full(len(mice), np.nan)
    else:
        rng = np.random.default_rng(np.random.SeedSequence([int(seed), 4242]))
        times = np.vstack([hours] + [rng.permutation(hours) for _ in range(permutations)])
        pred = register(axes, times)
        errors = np.abs((pred - times + 12) % 24 - 12)
        mae = errors.mean(axis=1)
        errors0, pred0 = errors[0], pred[0]
        lomo = dict(lomo_mae_hours=mae[0], lomo_median_error_hours=float(np.median(errors[0])),
                    null_median_mae_hours=float(np.median(mae[1:])) if permutations else np.nan,
                    permutation_p=float((1 + np.sum(mae[1:] <= mae[0])) / (1 + permutations)) if permutations else np.nan)

    # Full fit on every scenario mouse, no labels.
    all_mask = np.ones(len(rows), bool)
    cols, x = features(all_mask)
    model, diag = fit(x, cfg)
    phases = model.predict(x)
    ok = np.isfinite(phases)
    w = equal_mouse_weights(mouse[ok])
    means = mouse_means(phases, mouse, mice)
    true_angles = hours * np.pi / 12
    clock_cols = data.gene_index(cells.clock_panel())
    clock_x = data.log_normalized(rows[ok], clock_cols)
    clock_x = clock_x[:, clock_x.var(axis=0) > 0]
    r2 = np.nan
    if clock_x.shape[1]:
        design = np.column_stack([np.ones(ok.sum()), np.cos(phases[ok]), np.sin(phases[ok])])
        xs = (clock_x - clock_x.mean(0)) / clock_x.std(0)
        beta, *_ = np.linalg.lstsq(design, xs, rcond=None)
        r2 = float(np.mean(1 - np.sum((xs - design @ beta)**2, 0) / np.sum(xs**2, 0)))
    full = dict(
        full_collapsed=diag["collapsed_R_above_0_999"],
        # Convergence: share of the total objective drop that happened in the last quarter of training.
        full_late_improvement_share=diag["late_improvement_share"], full_selected_epoch=diag["selected_epoch"],
        full_gradient_steps_per_restart=diag["gradient_steps_per_restart"], full_objective_trace=diag["objective_trace"],
        max_fold_late_improvement_share=float(max(f["late"] for f in fold_notes)),
        median_fold_selected_epoch=float(np.median([f["epoch"] for f in fold_notes])),
        inferred_R_mouse_means=float(abs(np.nanmean(np.exp(1j * means)))),
        true_R_collection_times=float(abs(np.mean(np.exp(1j * true_angles)))),
        inferred_R_cells_equal_mouse=float(abs(np.sum(w * np.exp(1j * phases[ok])))),
        kuiper_V_cells_equal_mouse=kuiper_statistic(phases[ok], w),
        insample_mae_hours=in_sample_error(means, hours) if np.isfinite(means).all() else np.nan,
        clock_gene_cosinor_r2=r2,
        clock_genes_in_model_input=gene_set != "screened",
        full_fit_features=len(cols),
        invalid_phase_fraction=float(1 - ok.mean()),
    )
    full["inferred_minus_true_R"] = full["inferred_R_mouse_means"] - full["true_R_collection_times"]
    # Cell-count weighting of mouse means: the scale on which `dominant` differs from `balanced`.
    n_cells = np.array([np.sum(mouse == m) for m in mice], float)
    full["true_R_cell_weighted"] = float(abs(np.sum(n_cells * np.exp(1j * true_angles))) / n_cells.sum())
    full["inferred_R_mouse_means_cell_weighted"] = (
        float(abs(np.nansum(n_cells * np.exp(1j * means))) / n_cells.sum()) if np.isfinite(means).all() else np.nan)
    full["full_fit_genes"] = ",".join(data.genes[cols]) if gene_set != "clock" else ""
    summary = dict(scenario=scenario, gene_set=gene_set, pooling=pooling, objective=objective, seed=int(seed),
                   k=k if pooling != "single" else 1, mice=len(mice), cells=len(rows),
                   lomo_collapsed_folds=int(sum(f["collapsed"] for f in fold_notes)),
                   mean_lomo_features=float(np.mean([f["n_features"] for f in fold_notes])),
                   **lomo, **full, seconds=round(time.time() - started, 1))
    per_mouse = pd.DataFrame(dict(scenario=scenario, gene_set=gene_set, pooling=pooling, objective=objective,
                                  seed=int(seed), mouse=mice, zt=hours, lomo_predicted_zt=pred0,
                                  lomo_abs_error_hours=errors0, full_fit_mean_phase_rad=means))
    return summary, per_mouse


def _init(data):
    global _DATA
    _DATA = data


def _worker(args):
    arm, kwargs = args
    with threadpool_limits(limits=1):
        try:
            return run_arm(arm, **kwargs)
        except Exception as error:  # record and continue; never silently drop an arm
            s = dict(zip(("scenario", "gene_set", "pooling", "objective", "seed"), arm))
            return dict(s, error=f"{type(error).__name__}: {error}"), None


def provenance(args, data):
    try:
        commit = subprocess.run(["git", "-C", str(HERE), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
        dirty = bool(subprocess.run(["git", "-C", str(HERE), "status", "--porcelain", "--", "."],
                                    capture_output=True, text=True).stdout.strip())
    except OSError:
        commit, dirty = "unknown", None
    import scipy
    return dict(command=sys.argv, args={k: str(v) for k, v in vars(args).items()}, source=data.source,
                mice=data.mice.to_dict("records"), cells=int(len(data.mouse)), genes=int(len(data.genes)),
                fit_config_defaults=asdict(FitConfig()), git_commit=commit, git_dirty_in_extension=dirty,
                python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__,
                scipy=scipy.__version__, platform=platform.platform())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=("droin", "synthetic"), default="droin")
    ap.add_argument("--archive", type=Path, default=cells.REPO / "slides_reproduction/data/GSE145197/GSE145197_RAW.tar")
    ap.add_argument("--out", type=Path, default=HERE / "results/pilot")
    ap.add_argument("--scenarios", nargs="+", default=list(SCENARIOS), choices=SCENARIOS)
    ap.add_argument("--gene-sets", nargs="+", default=list(GENE_SETS), choices=GENE_SETS)
    ap.add_argument("--poolings", nargs="+", default=list(POOLINGS), choices=POOLINGS)
    ap.add_argument("--objectives", nargs="+", default=list(OBJECTIVES), choices=OBJECTIVES)
    ap.add_argument("--seeds", nargs="+", type=int, default=[20261203])
    ap.add_argument("--k", type=int, default=50)
    ap.add_argument("--n-screen", type=int, default=100)
    ap.add_argument("--minor-cap", type=int, default=100)
    ap.add_argument("--permutations", type=int, default=999)
    ap.add_argument("--epochs", type=int, default=200)
    ap.add_argument("--restarts", type=int, default=3)
    ap.add_argument("--uniformity-weight", type=float, default=0.1)
    ap.add_argument("--distance-weight", type=float, default=1.0)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--task-index", type=int, default=int(os.environ.get("SLURM_ARRAY_TASK_ID", 0)))
    ap.add_argument("--task-count", type=int, default=1, help="shard arms across a SLURM array")
    args = ap.parse_args()

    data = cells.synthetic() if args.source == "synthetic" else cells.read_droin(args.archive)
    arms = list(itertools.product(args.scenarios, args.gene_sets, args.poolings, args.objectives, args.seeds))
    arms = arms[args.task_index::args.task_count]
    kwargs = dict(k=args.k, permutations=args.permutations, n_screen=args.n_screen, minor_cap=args.minor_cap,
                  fit_overrides=dict(epochs=args.epochs, restarts=args.restarts,
                                     uniformity_weight=args.uniformity_weight, distance_weight=args.distance_weight))
    args.out.mkdir(parents=True, exist_ok=True)
    suffix = f"_task{args.task_index:03d}" if args.task_count > 1 else ""
    (args.out / f"run_config{suffix}.json").write_text(json.dumps(provenance(args, data), indent=1, default=str))
    print(f"{len(arms)} arms, {args.workers} workers, source {data.source}", flush=True)
    jobs = [(arm, kwargs) for arm in arms]
    if args.workers > 1:
        with mp.get_context("fork").Pool(args.workers, initializer=_init, initargs=(data,)) as pool_:
            results = []
            for r in pool_.imap_unordered(_worker, jobs):
                results.append(r)
                print(json.dumps({k: r[0].get(k) for k in ("scenario", "gene_set", "pooling", "objective",
                                                           "lomo_mae_hours", "inferred_R_mouse_means", "error")},
                                 default=str), flush=True)
    else:
        _init(data)
        results = [_worker(j) for j in jobs]
    summary = pd.DataFrame([r[0] for r in results]).sort_values(["scenario", "gene_set", "pooling", "objective", "seed"])
    summary.to_csv(args.out / f"summary{suffix}.tsv", sep="\t", index=False)
    per_mouse = [r[1] for r in results if r[1] is not None]
    if per_mouse:
        pd.concat(per_mouse).to_csv(args.out / f"per_mouse{suffix}.tsv", sep="\t", index=False)
    cols = [c for c in ("scenario", "gene_set", "pooling", "objective", "lomo_mae_hours", "permutation_p",
                        "true_R_collection_times", "inferred_R_mouse_means", "kuiper_V_cells_equal_mouse",
                        "clock_gene_cosinor_r2", "error") if c in summary]
    print(summary[cols].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
