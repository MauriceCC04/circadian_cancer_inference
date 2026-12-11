"""Donor-level clock-free phase discovery: DCPR's and PENN's ideas at the level where time lives.

Why this exists
---------------
Every reference-free DCPR/PENN-style attempt on GSE145197 so far was at chance (``droin_v1``
``screened`` arms, ``faithful_methods``). Those screens ranked genes by cell-to-cell variation.
In single-cell data the cells of one donor share (roughly) one clock time, so circadian variation
is mostly *between donors*; the largest within-donor axis in hepatocytes is zonation, and that is
what the old screens followed. DCPR and PENN are bulk methods in which each sample is one
individual. The faithful adaptation is therefore to treat the **donor pseudobulk as the sample**
and to screen genes by how much of their variation is between donors.

Nothing here uses a timed reference or a predefined clock list to estimate phase.

Algorithm, inside every leave-one-mouse-out fold (training mice only)
---------------------------------------------------------------------
0. Hold out clock genes (DCPR): the 25 names in ``clockfree.HELD_OUT_CLOCK`` are removed from the
   candidates before anything is computed. They return only in validation.
1. Donor screen (new): one-way ANOVA F of each candidate's per-cell log1p expression on mouse
   identity, computed on training cells. Keep the ``n_donor`` genes with the largest F. Uses
   mouse identity only, never time.
2. Rough order (DCPR pre-sort, PENN's first pass): PCA of the standardized training pseudobulks
   on those genes; phase = angle of the first two PC scores. The two score vectors have equal
   norm, so the angle is already whitened.
3. PENN screen and cosine model: fit each step-1 gene as level + a cos + b sin of the phase on
   the pseudobulks; keep the ``n_final`` best by R^2 with amplitude >= ``min_amp``.
4. Iterate (optional): re-read each training mouse's phase by least squares on the cosine model,
   whiten the phasors (the gauge; see below), rescreen; stop when phases stop moving.
5. Read the held-out mouse with the final genes and cosines by Poisson likelihood on a phase grid,
   for its pseudobulk, random pools, KNN pools and single cells (``clockfree.read_poisson``).

Gauge. A first-harmonic model identifies phases only up to an affine map of the circle. With four
distinct collection times, many spacings fit equally well (the "zero-loss wrong spacings" of the
synthetic diagnosis). PCA/whitening fixes the gauge by assuming the samples cover the cycle in
balance (zero second circular moment). That is weaker than the slides' uniformity loss (no
penalty on higher moments, nothing is trained toward it) but it is still an assumption, and it will
spread bunched times apart. The ``half_cycle`` scenario documents that limit; it is not a test of
this method.

Scoring (same protocol as ``benchmark.py`` and the slides baseline in ``results/droin_v1``)
-----------------------------------------------------------------------------------------
Rotation and reflection are learned from the training mice's collection times only
(``benchmark.register``); the held-out mouse is scored by absolute circular error in hours.
Null: whole-mouse permutations of collection times, repeating the registration.

Independent validation (clock genes never entered any step)
-----------------------------------------------------------
* ``clock_peak_error_hours``: cosinor of each held-out clock gene on the mouse pseudobulks against
  the registered held-out phases; median distance of its peak from the Atger clock peak.
  ``clock_peak_error_null_hours`` is the same after permuting the gene-to-peak assignment.
* ``clock_relative_peak_error_hours``: the same after removing the best common rotation, i.e. only
  the clock genes' order and spacing relative to each other.
* ``share_selected_rhythmic_in_atger`` vs ``share_candidates_rhythmic_in_atger``: enrichment of the
  selected genes for genes rhythmic in an independent bulk liver series. Mice collected at one
  time were probably processed together, so between-mouse genes may be batch; enrichment and the
  clock-gene checks are what separate rhythm from batch, not the held-out error.

Arms (one factor changed from ``donor``)
----------------------------------------
``donor``        steps 0-5 (n_donor=500, n_final=100).
``donor_once``   no iteration (steps 0-3, 5).
``donor_n300``   n_final = 300.
``cellvar``      step 1 ranks genes by cell-level variance instead of between-mouse F; rest equal.
                 Isolates the screen level (the old failure mode).
``cellorder``    as ``cellvar``, and step 2 also runs on training cells (PCA of cells; each mouse's
                 rough phase is the circular mean of its cells), i.e. the old screen's level for
                 both steps; the cosine model and readout stay at pseudobulk level.
``all_genes``    no step 1: every candidate enters the pseudobulk PCA (DCPR all-gene mode at
                 donor level). Isolates the screen itself.
``random``       step 1 picks ``n_donor`` random candidates.
``clock_panel``  the slides' clock panel replaces steps 1-3 (no screen); same pseudobulk PCA,
                 cosine model and readout. Clock validation is NOT independent in this arm.
``clock_seed``   DCPR's seeded mode without a timed reference: the rough order (step 2) comes from
                 the clock panel's pseudobulk PCA; PENN's cosine screen (step 3) then picks
                 ``n_final`` NON-clock genes, and the held-out mouse is read from those alone.
                 Readout genes are disjoint from the seed, but the clock-gene check is not
                 independent; Atger enrichment of the learned genes is the independent check.
``clock_seed_iterate``  as ``clock_seed`` with step 4.

This is an extension (slide 26 territory), not part of the slides reproduction.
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
from scipy import sparse  # noqa: E402

import cells  # noqa: E402
from benchmark import SCENARIOS, register, scenario_rows  # noqa: E402
from clockfree import HELD_OUT_CLOCK, circ_mean, harmonic_fit, read_lsq, read_poisson, unit_counts  # noqa: E402

UNITS = ("pseudobulk", "random", "knn", "single")
ARMS = {
    "donor": dict(),
    "donor_once": dict(iterate=False),
    "donor_n300": dict(n_final=300),
    "cellvar": dict(stage1="cellvar"),
    "cellorder": dict(stage1="cellvar", order="cells"),
    "all_genes": dict(stage1="all"),
    "random": dict(stage1="random"),
    "clock_panel": dict(stage1="clock_panel"),
    "clock_seed": dict(stage1="all", seed_order=True, iterate=False),
    "clock_seed_iterate": dict(stage1="all", seed_order=True),
}
DEFAULTS = dict(stage1="donor", order="pseudobulk", n_donor=500, n_final=100, min_amp=0.1, min_detected=0.05, min_count=20,
                iterate=True, max_iter=10, seed_order=False)
SLIDES_BASELINE = (("knn", "cyclops_uniformity"), ("random", "cyclops_uniformity"), ("single", "cyclops_uniformity"))


# ------------------------------------------------------------------ building blocks

def cell_stats(data, rows, mice):
    """Per-mouse n, sum and sum of squares of per-cell log1p(1e4 * count / depth), and the
    per-mouse fraction of cells with the gene detected. Sparse throughout."""
    c = data.counts[rows].tocsr().astype(float)
    x = sparse.diags(1e4 / data.depth[rows]) @ c
    x = x.log1p()
    which = pd.Index(mice).get_indexer(data.mouse[rows])
    ind = sparse.csr_matrix((np.ones(len(rows)), (which, np.arange(len(rows)))), shape=(len(mice), len(rows)))
    n = np.asarray(ind.sum(axis=1)).ravel()
    s1 = np.asarray((ind @ x).todense())
    s2 = np.asarray((ind @ x.multiply(x)).todense())
    det = np.asarray((ind @ (c > 0).astype(float)).todense()) / n[:, None]
    return n, s1, s2, det


def anova_f(n, s1, s2):
    """One-way ANOVA F of each gene across mice from per-mouse sufficient statistics."""
    big_n, k = n.sum(), len(n)
    mean_m = s1 / n[:, None]
    grand = s1.sum(axis=0) / big_n
    ss_between = np.sum(n[:, None] * (mean_m - grand) ** 2, axis=0)
    ss_within = np.sum(s2 - n[:, None] * mean_m**2, axis=0)
    return (ss_between / (k - 1)) / np.maximum(ss_within / (big_n - k), 1e-12)


def cell_variance(n, s1, s2):
    big_n = n.sum()
    mean = s1.sum(axis=0) / big_n
    return s2.sum(axis=0) / big_n - mean**2


def pca_phase(x):
    """Angle of the first two PC scores of standardized rows (equal-norm scores: whitened)."""
    xc = x - x.mean(axis=0)
    sd = xc.std(axis=0)
    xc = xc / np.where(sd > 0, sd, 1)
    u, _, _ = np.linalg.svd(xc, full_matrices=False)
    return np.arctan2(u[:, 1], u[:, 0]) % (2 * np.pi)


def whiten_phase(theta):
    """Gauge: affine-normalize the phasors so their 2x2 covariance is isotropic."""
    z = np.column_stack([np.cos(theta), np.sin(theta)])
    z = z - z.mean(axis=0)
    cov = np.cov(z.T) + 1e-9 * np.eye(2)
    vals, vecs = np.linalg.eigh(cov)
    w = z @ vecs @ np.diag(vals**-0.5) @ vecs.T
    return np.arctan2(w[:, 1], w[:, 0]) % (2 * np.pi)


# ------------------------------------------------------------------ one fold

def train_fold(logx_tr, stats_tr, cand, panel_cols, cfg, rng, cell_x=None):
    """Returns (cols, level, a, b, theta_train, diagnostics); everything from training mice only."""
    n, s1, s2, det = stats_tr
    diag = dict(iterations=0)
    if cfg["stage1"] == "clock_panel":
        stage1 = panel_cols
    else:
        ok = cand
        if cfg["stage1"] == "donor":
            score = anova_f(n, s1[:, ok], s2[:, ok])
            stage1 = ok[np.argsort(-score, kind="stable")[:cfg["n_donor"]]]
        elif cfg["stage1"] == "cellvar":
            score = cell_variance(n, s1[:, ok], s2[:, ok])
            stage1 = ok[np.argsort(-score, kind="stable")[:cfg["n_donor"]]]
        elif cfg["stage1"] == "random":
            stage1 = rng.choice(ok, size=min(cfg["n_donor"], len(ok)), replace=False)
        elif cfg["stage1"] == "all":
            stage1 = ok
        else:
            raise ValueError(cfg["stage1"])
    if cfg["order"] == "cells":
        x, cell_mouse = cell_x(stage1)
        th_cells = pca_phase(x)
        theta = np.array([circ_mean(th_cells[cell_mouse == j]) for j in range(len(logx_tr))])
    elif cfg["seed_order"]:
        theta = pca_phase(logx_tr[:, panel_cols])
    else:
        theta = pca_phase(logx_tr[:, stage1])
    diag["stage1_genes"] = len(stage1)

    def screen(theta):
        lvl, a, b, r2 = harmonic_fit(logx_tr[:, stage1], theta)
        if cfg["stage1"] == "clock_panel":
            pick = np.arange(len(stage1))
        else:
            good = np.flatnonzero(np.hypot(a, b) >= cfg["min_amp"])
            if len(good) < 10:
                good = np.arange(len(stage1))
            pick = good[np.argsort(-r2[good], kind="stable")[:cfg["n_final"]]]
        return pick, lvl[pick], a[pick], b[pick], r2[pick]

    pick, lvl, a, b, r2 = screen(theta)
    if cfg["iterate"]:
        for it in range(cfg["max_iter"]):
            new = whiten_phase(read_lsq(logx_tr[:, stage1[pick]], lvl, a, b))
            # keep the frame of the previous step (the gauge can flip or rotate)
            fwd = np.angle(np.sum(np.exp(1j * (theta - new))))
            rev = np.angle(np.sum(np.exp(1j * (theta + new))))
            cand_f, cand_r = (new + fwd) % (2 * np.pi), (-new + rev) % (2 * np.pi)
            new = cand_f if np.mean(np.cos(cand_f - theta)) >= np.mean(np.cos(cand_r - theta)) else cand_r
            moved = float(np.mean(np.abs(np.angle(np.exp(1j * (new - theta))))))
            theta = new
            pick, lvl, a, b, r2 = screen(theta)
            diag["iterations"] = it + 1
            if moved < 1e-3:
                break
    diag["median_selected_r2"] = float(np.median(r2))
    return stage1[pick], lvl, a, b, theta, diag


# ------------------------------------------------------------------ validation

def clock_validation(logx_clock, pred_rad, clock_peak_zt, rng, draws=999):
    d = np.column_stack([np.ones(len(pred_rad)), np.cos(pred_rad), np.sin(pred_rad)])
    coef, *_ = np.linalg.lstsq(d, logx_clock, rcond=None)
    peak = np.arctan2(coef[2], coef[1]) * 12 / np.pi % 24

    def err(p, ref):
        return np.abs((p - ref + 12) % 24 - 12)

    shift = np.angle(np.mean(np.exp(1j * (clock_peak_zt - peak) * np.pi / 12))) * 12 / np.pi
    null = np.array([np.median(err(peak, rng.permutation(clock_peak_zt))) for _ in range(draws)])
    resid = logx_clock - d @ coef
    r2 = 1 - resid.var(axis=0) / np.where(logx_clock.var(axis=0) > 0, logx_clock.var(axis=0), np.inf)
    return dict(clock_peak_error_hours=float(np.median(err(peak, clock_peak_zt))),
                clock_relative_peak_error_hours=float(np.median(err(peak + shift, clock_peak_zt))),
                clock_peak_error_null_hours=float(np.median(null)),
                clock_peak_p=float((1 + np.sum(null <= np.median(err(peak, clock_peak_zt)))) / (1 + draws)),
                clock_cosinor_r2=float(np.median(r2)), clock_genes_validated=int(len(peak)),
                clock_peaks_zt=";".join(f"{p:.1f}" for p in peak))


# ------------------------------------------------------------------ driver

def run(data, wide_ref, clock_ref, *, scenarios=SCENARIOS, arms=tuple(ARMS), units=UNITS, k=50,
        seed=20261203, permutations=999):
    genes = np.asarray(data.genes)
    is_clock = np.isin(genes, list(HELD_OUT_CLOCK))
    rhythmic_ref = set(wide_ref.gene) - HELD_OUT_CLOCK
    clock_ref = clock_ref[clock_ref.gene.isin(set(genes))].reset_index(drop=True)
    clock_cols = data.gene_index(list(clock_ref.gene))
    panel_cols = data.gene_index(cells.clock_panel())
    zt = data.mice.set_index("mouse").zt
    summary, per_mouse, gene_rows = [], [], []
    for scenario in scenarios:
        srows = scenario_rows(data, scenario)
        mice = [m for m in data.mice.mouse if np.any(data.mouse[srows] == m)]
        mouse_rows = {m: srows[data.mouse[srows] == m] for m in mice}
        counts = np.vstack([np.asarray(data.counts[mouse_rows[m]].sum(axis=0)).ravel() for m in mice]).astype(float)
        depth = np.array([data.depth[mouse_rows[m]].sum() for m in mice], dtype=float)
        logx = np.log((counts + 0.5) / depth[:, None] * 1e4)
        hours = zt.loc[mice].to_numpy(float)
        n, s1, s2, det = cell_stats(data, srows, mice)
        for arm in arms:
            cfg = {**DEFAULTS, **ARMS[arm]}
            rng = np.random.default_rng(np.random.SeedSequence([seed, 47, sum(map(ord, arm + scenario))]))
            axes = np.full((len(mice), len(mice)), np.nan)
            unit_pred = {u: np.full(len(mice), np.nan) for u in units}
            within = {u: np.full(len(mice), np.nan) for u in units}
            selected, cand_share, diags = [], [], []
            for i, held in enumerate(mice):
                tr = np.arange(len(mice)) != i
                ntr = n[tr]
                det_tr = (det[tr] * ntr[:, None]).sum(axis=0) / ntr.sum()
                cand = np.flatnonzero(~is_clock & (det_tr >= cfg["min_detected"]) & (counts[tr].min(axis=0) >= cfg["min_count"]))
                train_mice = [m for m, t in zip(mice, tr) if t]
                train_rows = np.concatenate([mouse_rows[m] for m in train_mice])
                cell_mouse = pd.Index(train_mice).get_indexer(data.mouse[train_rows])

                def cell_x(cols_, rows_=train_rows, cm=cell_mouse):
                    return data.log_normalized(rows_, cols_), cm

                cols, lvl, a, b, theta_tr, diag = train_fold(logx[tr], (ntr, s1[tr], s2[tr], det[tr]), cand,
                                                             panel_cols, cfg, rng, cell_x)
                diags.append(diag)
                names = genes[cols]
                selected.append(set(names))
                cand_share.append(np.mean(np.isin(genes[cand], list(rhythmic_ref))))
                gene_rows += [dict(scenario=scenario, arm=arm, held_out=held, rank=r, gene=g,
                                   amplitude=float(np.hypot(aa, bb)), rhythmic_in_atger=g in rhythmic_ref)
                              for r, (g, aa, bb) in enumerate(zip(names, a, b))]
                axes[i, tr] = theta_tr
                for u in units:
                    cu, du = unit_counts(data, mouse_rows[held], cols, u, k, seed, cols)
                    th = read_poisson(cu, du, lvl, a, b)
                    unit_pred[u][i] = circ_mean(th)
                    within[u][i] = abs(np.mean(np.exp(1j * th)))
            perm_rng = np.random.default_rng(np.random.SeedSequence([seed, 92]))
            draws = np.vstack([hours] + [perm_rng.permutation(hours) for _ in range(permutations)])
            for u in units:
                ax = axes.copy()
                ax[np.arange(len(mice)), np.arange(len(mice))] = unit_pred[u]
                pred_h = register(ax, draws)
                err = np.abs((pred_h - draws + 12) % 24 - 12).mean(axis=1)
                obs = np.abs((pred_h[0] - hours + 12) % 24 - 12)
                pred_rad = pred_h[0] * np.pi / 12
                z = np.exp(1j * pred_rad)
                row = dict(scenario=scenario, arm=arm, unit=u, mice=len(mice),
                           lomo_mae_hours=float(err[0]), lomo_median_error_hours=float(np.median(obs)),
                           permutation_p=float((1 + np.sum(err[1:] <= err[0])) / (1 + permutations)),
                           null_median_mae_hours=float(np.median(err[1:])),
                           inferred_R=float(abs(z.mean())), true_R=float(abs(np.exp(1j * hours * np.pi / 12).mean())),
                           median_within_mouse_R=float(np.median(within[u])),
                           genes_used=float(np.mean([len(s) for s in selected])),
                           clock_genes_used=int(max(len(s & HELD_OUT_CLOCK) for s in selected)),
                           genes_in_every_fold=int(len(set.intersection(*selected))),
                           share_selected_rhythmic_in_atger=float(np.mean([np.mean([g in rhythmic_ref for g in s]) for s in selected])),
                           share_candidates_rhythmic_in_atger=float(np.mean(cand_share)),
                           mean_iterations=float(np.mean([d["iterations"] for d in diags])),
                           stage1_genes=float(np.mean([d["stage1_genes"] for d in diags])))
                if 0 in hours and 6 in hours:
                    row["zt0_zt6_gap_hours"] = float(abs(np.angle(z[hours == 6].mean() / z[hours == 0].mean())) * 12 / np.pi)
                row.update(clock_validation(logx[:, clock_cols], pred_rad, clock_ref.peak_zt.to_numpy(),
                                            np.random.default_rng(np.random.SeedSequence([seed, 93]))))
                summary.append(row)
                per_mouse += [dict(scenario=scenario, arm=arm, unit=u, mouse=m, zt=h, lomo_predicted_zt=float(p),
                                   lomo_abs_error_hours=float(e), within_mouse_R=float(r))
                              for m, h, p, e, r in zip(mice, hours, pred_h[0], obs, within[u])]
                print(scenario, arm, u, {kk: (round(v, 3) if isinstance(v, float) else v) for kk, v in row.items()
                                         if kk in ("lomo_mae_hours", "permutation_p", "clock_peak_error_hours",
                                                   "clock_relative_peak_error_hours", "share_selected_rhythmic_in_atger",
                                                   "share_candidates_rhythmic_in_atger")}, flush=True)
    return pd.DataFrame(summary), pd.DataFrame(per_mouse), pd.DataFrame(gene_rows)


def paired_vs_slides(per_mouse, baseline_files, scenario="balanced", boot=9999, seed=5):
    """Per-mouse paired differences against the saved slides-reconstruction runs (same cells, same
    mice, same registration). Baseline error per mouse is averaged over the saved seeds."""
    frames = [pd.read_csv(f, sep="\t") for f in baseline_files if Path(f).exists()]
    if not frames:
        return pd.DataFrame()
    base = pd.concat(frames)
    base = base[(base.scenario == scenario) & (base.gene_set == "clock")]
    rng = np.random.default_rng(seed)
    out = []
    ours = per_mouse[per_mouse.scenario == scenario]
    for (pooling, objective) in SLIDES_BASELINE:
        b = base[(base.pooling == pooling) & (base.objective == objective)]
        if b.empty:
            continue
        b_mouse = b.groupby("mouse").lomo_abs_error_hours.mean()
        for (arm, unit), o in ours.groupby(["arm", "unit"]):
            o = o.set_index("mouse").lomo_abs_error_hours.reindex(b_mouse.index)
            diff = (o - b_mouse).to_numpy()
            if np.isnan(diff).any():
                continue
            bs = np.array([rng.choice(diff, len(diff)).mean() for _ in range(boot)])
            out.append(dict(baseline=f"{pooling}+{objective}", baseline_seeds=int(b.seed.nunique()), arm=arm, unit=unit,
                            ours_mae=float(o.mean()), baseline_mae=float(b_mouse.mean()), mean_diff_hours=float(diff.mean()),
                            ci95_low=float(np.quantile(bs, 0.025)), ci95_high=float(np.quantile(bs, 0.975)),
                            mice_better=int(np.sum(diff < 0)), mice=len(diff)))
    return pd.DataFrame(out)


def synthetic_inputs(seed=11, n_donor_noise=300, donor_sd=0.3, n_rhythmic=300, n_axis=150):
    """``cells.synthetic`` (clock panel, a strong within-mouse non-circadian axis, noise genes and
    300 extra rhythmic genes) plus ``n_donor_noise`` genes with a non-circadian per-mouse effect
    (individual variation), so that a between-mouse screen is not trivially circadian."""
    data = cells.synthetic(n_rhythmic=n_rhythmic, n_axis=n_axis)
    if n_donor_noise:
        rng = np.random.default_rng(seed)
        mice = list(data.mice.mouse)
        effect = rng.normal(0, donor_sd, (len(mice), n_donor_noise))
        base = rng.uniform(0.5, 3, n_donor_noise)
        which = pd.Index(mice).get_indexer(data.mouse)
        lib = data.depth / 5000
        extra = rng.poisson(base[None, :] * np.exp(effect[which]) * lib[:, None])
        data.counts = sparse.hstack([data.counts, sparse.csr_matrix(extra)]).tocsr()
        data.genes = np.concatenate([data.genes, [f"DONOR{i}" for i in range(n_donor_noise)]])
        data.depth = data.depth + extra.sum(axis=1)
    wide = pd.DataFrame(dict(gene=[f"RHY{i}" for i in range(n_rhythmic)]))
    import anchored
    return data, wide, anchored.synthetic_reference()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=("droin", "synthetic"), default="droin")
    ap.add_argument("--archive", type=Path, default=cells.REPO / "slides_reproduction/data/GSE145197/GSE145197_RAW.tar")
    ap.add_argument("--wide-reference", type=Path, default=HERE / "atger_rhythmic_reference.tsv",
                    help="used only to score enrichment of the selected genes, never to fit")
    ap.add_argument("--clock-reference", type=Path, default=HERE / "atger_clock_reference.tsv",
                    help="used only to validate clock-gene peaks, never to fit")
    ap.add_argument("--baseline", nargs="*", type=Path,
                    default=[HERE / "results/droin_v1/per_mouse.tsv", HERE / "results/droin_clock_seeds_v1/per_mouse.tsv"])
    ap.add_argument("--out", type=Path, default=HERE / "results/droin_donorscreen_v1")
    ap.add_argument("--arms", nargs="+", default=list(ARMS), choices=list(ARMS))
    ap.add_argument("--units", nargs="+", default=list(UNITS), choices=list(UNITS))
    ap.add_argument("--scenarios", nargs="+", default=list(SCENARIOS), choices=list(SCENARIOS))
    ap.add_argument("--k", type=int, default=50)
    ap.add_argument("--seed", type=int, default=20261203)
    ap.add_argument("--permutations", type=int, default=999)
    args = ap.parse_args()
    if args.source == "synthetic":
        data, wide, clock_ref = synthetic_inputs()
        args.baseline = []
    else:
        data = cells.read_droin(args.archive)
        wide = pd.read_csv(args.wide_reference, sep="\t")
        clock_ref = pd.read_csv(args.clock_reference, sep="\t")
        clock_ref = clock_ref[clock_ref.partial_r2 >= 0.5]
    args.out.mkdir(parents=True, exist_ok=True)
    summary, per_mouse, genes = run(data, wide, clock_ref, scenarios=tuple(args.scenarios), arms=tuple(args.arms),
                                    units=tuple(args.units), k=args.k, seed=args.seed, permutations=args.permutations)
    paired = paired_vs_slides(per_mouse, args.baseline)
    summary.to_csv(args.out / "donorscreen_summary.tsv", sep="\t", index=False)
    per_mouse.to_csv(args.out / "donorscreen_per_mouse.tsv", sep="\t", index=False)
    genes.to_csv(args.out / "donorscreen_selected_genes.tsv.gz", sep="\t", index=False)
    if not paired.empty:
        paired.to_csv(args.out / "donorscreen_vs_slides.tsv", sep="\t", index=False)
    (args.out / "run_config.json").write_text(json.dumps(dict(
        command=sys.argv, args={kk: str(v) for kk, v in vars(args).items()}, source=data.source,
        held_out_clock=sorted(HELD_OUT_CLOCK), arms={a: {**DEFAULTS, **ARMS[a]} for a in args.arms},
        cells=int(len(data.mouse)), genes=int(len(data.genes)), python=platform.python_version(),
        numpy=np.__version__, pandas=pd.__version__), indent=1, default=str))
    cols = ["scenario", "arm", "unit", "lomo_mae_hours", "permutation_p", "inferred_R", "true_R", "zt0_zt6_gap_hours",
            "clock_peak_error_hours", "clock_relative_peak_error_hours", "clock_peak_error_null_hours",
            "share_selected_rhythmic_in_atger", "share_candidates_rhythmic_in_atger", "median_within_mouse_R",
            "genes_in_every_fold"]
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(summary.reindex(columns=cols).round(2).to_string(index=False))
        if not paired.empty:
            print(paired.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
