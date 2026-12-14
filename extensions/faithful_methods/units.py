"""Shared units, clock-gene hold-out and scoring for the faithful DCPR / PENN comparison.

Units are disjoint same-mouse random pools (pseudobulk of k cells). The earlier
benchmark found random same-mouse pools beat expression-KNN minibulks, and
disjoint pools mean no two units share a cell, so units are not double counted.
DCPR and PENN were designed for bulk samples (tens to hundreds of columns),
which is why they are run on pools and not on single cells.

Clock genes are removed from the gene universe *before* any method sees the
data (screening, PCA/MDE pre-ordering, cosinor targets, fitting, tuning and
phase alignment). They come back only in ``clock_validation``.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
for p in (REPO / "extensions/timed_objectives", REPO / "slides_reproduction"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import cells  # noqa: E402
from benchmark import SCENARIOS, register, scenario_rows  # noqa: E402

# Slides' panel plus the other core-loop and first-tier output genes, so that
# nothing a reviewer would call "a clock gene" can reach the model.
HELD_OUT_CLOCK = sorted(set(cells.clock_panel()) | {
    "ARNTL", "ARNTL2", "CLOCK", "NPAS2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2",
    "RORA", "RORB", "RORC", "DBP", "TEF", "HLF", "NFIL3", "BHLHE40", "BHLHE41", "CIART", "TIMELESS",
    "TIPIN", "CSNK1D", "CSNK1E"})
REFERENCE = REPO / "extensions/timed_objectives/atger_clock_reference.tsv"
RHYTHMIC_REFERENCE = REPO / "extensions/timed_objectives/atger_rhythmic_reference.tsv"


def load_data(source, path=None):
    if source == "droin":
        path = path or REPO / "slides_reproduction/data/GSE145197/GSE145197_RAW.tar"
        return cells.read_droin(path)
    return cells.synthetic(n_rhythmic=300)


def build_units(data, scenario, *, k=50, seed=20261211, min_detected=0.10, minor_cap=100):
    """Disjoint random same-mouse pools. Returns dict with x (units x genes, log CP10k),
    genes, unit_mouse, mice, hours, and the clock matrix kept aside for validation."""
    rows = scenario_rows(data, scenario, minor_cap)
    mouse = data.mouse[rows]
    mice = [m for m in data.mice.mouse if m in set(mouse)]
    hours = data.mice.set_index("mouse").zt.loc[mice].to_numpy(float)
    rng = np.random.default_rng(seed)
    groups, unit_mouse = [], []
    for m in mice:
        idx = rng.permutation(rows[mouse == m])
        n = max(1, len(idx) // k)
        for j in range(n):
            groups.append(idx[j * k:(j + 1) * k] if j < n - 1 else idx[j * k:])
            unit_mouse.append(m)
    counts = data.counts
    summed = np.vstack([np.asarray(counts[g].sum(axis=0)).ravel() for g in groups])
    depth = np.array([data.depth[g].sum() for g in groups])
    x = np.log1p(1e4 * summed / depth[:, None])
    detected = np.asarray((counts[rows] > 0).mean(axis=0)).ravel()
    clock = np.isin(data.genes, HELD_OUT_CLOCK)
    keep = (detected >= min_detected) & ~clock
    keep &= x.var(axis=0) > 0
    clock_cols = np.flatnonzero(clock & (x.var(axis=0) > 0))
    return dict(x=x[:, keep], genes=data.genes[keep], unit_mouse=np.array(unit_mouse), mice=mice,
                hours=hours, clock_x=x[:, clock_cols], clock_genes=data.genes[clock_cols],
                scenario=scenario, k=k, unit_cells=np.array([len(g) for g in groups]))


def save_units(u, path):
    np.savez_compressed(path, **{k: (np.asarray(v) if not isinstance(v, str) else np.array(v)) for k, v in u.items()})


def load_units(path):
    z = np.load(path, allow_pickle=False)
    u = {k: z[k] for k in z.files}
    u["mice"] = list(u["mice"])
    u["scenario"] = str(u["scenario"])
    return u


def mouse_mean_angles(phase, unit_mouse, mice):
    out = []
    for m in mice:
        p = phase[(unit_mouse == m) & np.isfinite(phase)]
        v = np.mean(np.exp(1j * p)) if len(p) else 0
        out.append(np.angle(v) if abs(v) > 1e-12 else np.nan)
    return np.array(out)


def score(fold_phases, full_phase, u, *, permutations=999, seed=0):
    """fold_phases: mice x units (phase of every unit from the fit that held mouse i out,
    or the same joint fit repeated for transductive methods). Alignment (rotation +
    reflection) uses training mice only; scored on the held-out mouse."""
    mice, hours = u["mice"], u["hours"]
    axes = np.vstack([mouse_mean_angles(fp, u["unit_mouse"], mice) for fp in fold_phases])
    out = {}
    if np.isfinite(axes).all():
        rng = np.random.default_rng(np.random.SeedSequence([seed, 4242]))
        times = np.vstack([hours] + [rng.permutation(hours) for _ in range(permutations)])
        pred = register(axes, times)
        err = np.abs((pred - times + 12) % 24 - 12)
        mae = err.mean(axis=1)
        out.update(lomo_mae_hours=float(mae[0]), lomo_median_error_hours=float(np.median(err[0])),
                   null_median_mae_hours=float(np.median(mae[1:])),
                   permutation_p=float((1 + np.sum(mae[1:] <= mae[0])) / (1 + permutations)))
        per_mouse_pred = pred[0]
    else:
        out.update(lomo_mae_hours=np.nan, lomo_median_error_hours=np.nan, null_median_mae_hours=np.nan,
                   permutation_p=np.nan)
        per_mouse_pred = np.full(len(mice), np.nan)
    means = mouse_mean_angles(full_phase, u["unit_mouse"], mice)
    out["inferred_R_mouse_means"] = float(abs(np.nanmean(np.exp(1j * means))))
    out["true_R_collection_times"] = float(abs(np.mean(np.exp(1j * hours * np.pi / 12))))
    out["inferred_minus_true_R"] = out["inferred_R_mouse_means"] - out["true_R_collection_times"]
    out["inferred_R_units"] = float(abs(np.nanmean(np.exp(1j * full_phase))))
    zt = np.asarray(hours)
    if set(zt) >= {0.0, 6.0}:
        a0 = np.angle(np.nanmean(np.exp(1j * means[zt == 0])))
        a6 = np.angle(np.nanmean(np.exp(1j * means[zt == 6])))
        out["zt0_zt6_gap_hours"] = float(abs((a6 - a0 + np.pi) % (2 * np.pi) - np.pi) * 12 / np.pi)
    out.update(clock_validation(full_phase, u))
    per_mouse = pd.DataFrame(dict(mouse=mice, zt=hours, lomo_predicted_zt=per_mouse_pred,
                                  full_fit_mean_phase_rad=means))
    return out, per_mouse


def clock_validation(phase, u):
    """Independent check with genes the method never saw.

    1. Mean cosinor R^2 of held-out clock genes on the inferred phase.
    2. Their fitted peak times against the Atger timed liver reference: after the
       best rotation and reflection (2 df, fitted on clock genes only, never on
       collection times), mean absolute peak error in hours. With 10 genes this
       is a coarse check; chance level is reported for comparison.
    """
    ok = np.isfinite(phase)
    cx, genes = u["clock_x"][ok], np.asarray(u["clock_genes"])
    if cx.shape[1] == 0 or ok.sum() < 4:
        return dict(clock_cosinor_r2=np.nan, clock_peak_error_hours=np.nan)
    design = np.column_stack([np.ones(ok.sum()), np.cos(phase[ok]), np.sin(phase[ok])])
    xs = (cx - cx.mean(0)) / cx.std(0)
    beta, *_ = np.linalg.lstsq(design, xs, rcond=None)
    r2 = 1 - np.sum((xs - design @ beta) ** 2, 0) / np.sum(xs ** 2, 0)
    peak = np.arctan2(beta[2], beta[1])  # inferred-phase angle of each gene's peak
    ref = pd.read_csv(REFERENCE, sep="\t").set_index("gene")
    ref = ref[ref.partial_r2 >= 0.5]
    shared = [i for i, g in enumerate(genes) if g in ref.index]
    res = dict(clock_cosinor_r2=float(np.mean(r2)), clock_genes_validated=len(shared))
    if len(shared) >= 4:
        target = ref.loc[genes[shared], "peak_zt"].to_numpy() * np.pi / 12
        res["clock_peak_error_hours"] = _aligned_error(peak[shared], target)
        rng = np.random.default_rng(1)
        res["clock_peak_error_chance_hours"] = float(np.median(
            [_aligned_error(rng.uniform(0, 2 * np.pi, len(shared)), target) for _ in range(999)]))
    return res


def _aligned_error(angles, target):
    best = np.inf
    for s in (1, -1):
        rot = np.angle(np.sum(np.exp(1j * (target - s * angles))))
        e = np.abs((s * angles + rot - target + np.pi) % (2 * np.pi) - np.pi).mean() * 12 / np.pi
        best = min(best, e)
    return float(best)
