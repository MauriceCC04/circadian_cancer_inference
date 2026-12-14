"""Clock-free anchored screen: DCPR's and PENN's ideas, repaired with a timed reference.

What it takes from each paper
-----------------------------
* DCPR: no predefined clock-gene list. Every clock gene (``HELD_OUT_CLOCK``, the same 25 names as
  ``faithful_methods``) is removed from the data and from the reference before anything is fitted.
  They come back only in ``clock_validation`` (peak times against the Atger clock reference).
* PENN: rhythmic genes are screened from the target data itself, by a cosine fit to the current
  phase, and each gene is modelled directly as level + a cos(theta) + b sin(theta).
* CYCLOPS 2.0: after each re-estimation the time frame is aligned to reference acrophases
  (rotation, reflection allowed), which is how CYCLOPS 2.0 uses its mouse-atlas acrophases.

What it repairs
---------------
Both faithful methods failed here because their first pass followed a non-circadian axis and
nothing fixed the time frame. The first pass here is the anchored estimator on non-clock genes of
the independent Atger liver series (rhythms fixed, so bunched times stay bunched and the answer is
in ZT hours). No collection time of the target data is used for fitting, screening or alignment.

Algorithm, inside every leave-one-mouse-out fold (training mice only)
---------------------------------------------------------------------
1. theta0: anchored fit of training-mouse pseudobulks on the top ``ref_n`` non-clock Atger genes.
2. Screen: fit every candidate gene (non-clock, >= ``min_count`` UMIs in every training mouse) as
   level + a cos + b sin of theta; keep the ``screen_n`` best by R^2 with amplitude >= ``min_amp``.
3. Iterate (optional): re-read each training mouse's phase from the screened genes and their own
   cosines, align the frame to the reference genes, rescreen; stop when the phases stop moving.
4. Read the held-out mouse with the final genes and cosines: Poisson likelihood of its counts on a
   720-point phase grid, for its pseudobulk, random pools, KNN pools and single cells. The mouse
   estimate is the circular mean of its units.

Screening uses biological replicates (mouse pseudobulks), never overlapping pools.

Arms (one factor changed at a time from ``screen_iterate``, ref_n=100, screen_n=300)
-----------------------------------------------------------------------------------
``atger_with_clock``  plain Atger anchoring, clock genes allowed (the earlier 0.8 h comparator).
``atger_noclock``     step 1 only: fixed non-clock reference genes, no screen.
``screen_once``       steps 1, 2, 4.
``screen_iterate``    steps 1-4.
``screen_guarded``    as screen_iterate, but skip screening when the anchored training phases do
                      not cover the cycle (R of theta0 > ``guard_r``). A cosine screen on two
                      bunched times is degenerate: any gene that differs between them fits.
size arms             screen_n 100 / 1000, ref_n 30 / 300.
``shuffled_prior``    reference rhythms put on random non-clock genes, then screen_iterate. If this
                      recovers time, the screen is finding cohort structure (batch), not rhythm.
``random_genes``      real anchoring, then screen_n random candidates fitted the same way.

This is an extension, not part of the slides reproduction.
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
from features import pool_members  # noqa: E402

GRID = anchored.GRID
UNITS = ("pseudobulk", "random", "knn", "single")
HELD_OUT_CLOCK = frozenset({
    "ARNTL", "ARNTL2", "CLOCK", "NPAS2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2",
    "RORA", "RORB", "RORC", "DBP", "TEF", "HLF", "NFIL3", "BHLHE40", "BHLHE41", "CIART", "TIMELESS",
    "TIPIN", "CSNK1D", "CSNK1E"})

ARMS = {
    "atger_with_clock": dict(clock_in_ref=True, screen=False),
    "atger_noclock": dict(screen=False),
    "screen_once": dict(iterate=False),
    "screen_iterate": dict(),
    "screen_guarded": dict(guard=True),
    "screen_iterate_n100": dict(screen_n=100),
    "screen_iterate_n1000": dict(screen_n=1000),
    "screen_iterate_ref30": dict(ref_n=30),
    "screen_iterate_ref300": dict(ref_n=300),
    "shuffled_prior": dict(shuffled=True),
    "random_genes": dict(random_genes=True),
}
DEFAULTS = dict(ref_n=100, screen_n=300, min_count=20, min_amp=0.2, iterate=True, max_iter=10, screen=True,
                clock_in_ref=False, guard=False, guard_r=0.5, shuffled=False, random_genes=False)


# ------------------------------------------------------------------ building blocks

def harmonic_fit(x, theta):
    """Per-gene LS of x (units x genes) on [1, cos, sin]. Returns level, a, b, R^2."""
    d = np.column_stack([np.ones(len(theta)), np.cos(theta), np.sin(theta)])
    beta, *_ = np.linalg.lstsq(d, x, rcond=None)
    resid = x - d @ beta
    tot = np.sum((x - x.mean(0)) ** 2, axis=0)
    r2 = 1 - np.sum(resid**2, axis=0) / np.where(tot > 0, tot, np.inf)
    return beta[0], beta[1], beta[2], r2


def read_lsq(x, level, a, b):
    """Grid phase minimising squared error on the log scale (rows of x are units)."""
    curves = level[None, :] + np.column_stack([np.cos(GRID), np.sin(GRID)]) @ np.vstack([a, b])
    sse = np.sum(x**2, axis=1)[:, None] - 2 * x @ curves.T + np.sum(curves**2, axis=1)[None, :]
    return GRID[np.argmin(sse, axis=1)]


def read_poisson(counts, depth, level, a, b):
    """Grid phase maximising the Poisson likelihood of raw counts (rows are units).
    Expected count = depth / 1e4 * exp(level + a cos + b sin), levels from training pseudobulks."""
    eta = np.clip(level[None, :] + np.column_stack([np.cos(GRID), np.sin(GRID)]) @ np.vstack([a, b]), -30, 30)  # grid x genes
    ll = counts @ eta.T - (depth[:, None] / 1e4) * np.exp(eta).sum(axis=1)[None, :]
    return GRID[np.argmax(ll, axis=1)]


def align_frame(theta, x_ref, ref_peak, ref_amp):
    """CYCLOPS 2.0-style alignment: rotate (and possibly reflect) theta so that the reference genes'
    fitted peaks match their reference peaks (amplitude-weighted cosine distance)."""
    best = None
    for sign in (1, -1):
        t = sign * theta
        _, a, b, _ = harmonic_fit(x_ref, t)
        peak = np.arctan2(b, a)
        w = ref_amp * np.hypot(a, b)
        shift = np.angle(np.sum(w * np.exp(1j * (ref_peak - peak))))
        loss = np.sum(w * (1 - np.cos(peak + shift - ref_peak)))
        if best is None or loss < best[1]:
            best = ((t + shift) % (2 * np.pi), loss)
    return best[0]


def circ_mean(theta):
    return np.angle(np.mean(np.exp(1j * theta))) % (2 * np.pi)


# ------------------------------------------------------------------ one fold

def train_fold(logx_tr, counts_tr, ref_cols, c0, cand_mask, cfg, rng):
    """Returns (genes, level, a, b, diagnostics) fitted on the training mice only."""
    w = np.full(len(logx_tr), 1 / len(logx_tr))
    theta, _, _ = anchored.anchored(logx_tr[:, ref_cols], c0, w)
    ref_peak, ref_amp = np.arctan2(c0[:, 1], c0[:, 0]), np.hypot(c0[:, 0], c0[:, 1])
    coverage_r = float(abs(np.mean(np.exp(1j * theta))))
    diag = dict(theta0_R=coverage_r, iterations=0, screened=False)
    skip = not cfg["screen"] or (cfg["guard"] and coverage_r > cfg["guard_r"])
    if skip:
        fitted = np.column_stack([np.cos(theta), np.sin(theta)]) @ c0.T
        level = np.mean(logx_tr[:, ref_cols] - fitted, axis=0)
        return ref_cols, level, c0[:, 0], c0[:, 1], diag
    cand = np.flatnonzero(cand_mask & (counts_tr.min(axis=0) >= cfg["min_count"]))
    diag["candidates"] = len(cand)

    def screen(theta):
        lvl, a, b, r2 = harmonic_fit(logx_tr[:, cand], theta)
        if cfg["random_genes"]:
            pick = rng.choice(len(cand), size=min(cfg["screen_n"], len(cand)), replace=False)
        else:
            ok = np.flatnonzero(np.hypot(a, b) >= cfg["min_amp"])
            pick = ok[np.argsort(-r2[ok], kind="stable")[:cfg["screen_n"]]]
        return pick, lvl[pick], a[pick], b[pick], r2[pick]

    pick, lvl, a, b, r2 = screen(theta)
    diag["screened"] = True
    if cfg["iterate"] and not cfg["random_genes"]:
        for it in range(cfg["max_iter"]):
            new = read_lsq(logx_tr[:, cand[pick]], lvl, a, b)
            new = align_frame(new, logx_tr[:, ref_cols], ref_peak, ref_amp)
            moved = float(np.mean(np.abs(np.angle(np.exp(1j * (new - theta))))))
            theta = new
            pick, lvl, a, b, r2 = screen(theta)
            diag["iterations"] = it + 1
            if moved < 1e-3:
                break
    diag["median_selected_r2"] = float(np.median(r2))
    return cand[pick], lvl, a, b, diag


def unit_counts(data, rows, cols, unit, k, seed, knn_cols):
    """Summed counts and depth per unit for one mouse's cells (rows)."""
    counts = data.counts[rows][:, cols].toarray().astype(float)
    depth = data.depth[rows].astype(float)
    if unit == "pseudobulk":
        return counts.sum(axis=0, keepdims=True), np.array([depth.sum()])
    if unit == "single":
        return counts, depth
    kc = data.counts[rows][:, knn_cols].toarray().astype(float)
    feats = np.log1p(1e4 * kc / depth[:, None])
    mouse = np.zeros(len(rows), dtype=object)
    mouse[:] = "m"
    members = pool_members(feats, mouse.astype(str), unit, k, seed)["m"]
    return counts[members].sum(axis=1), depth[members].sum(axis=1)


# ------------------------------------------------------------------ scoring

def score(pred, hours, rng, permutations):
    err = anchored.circ_err_hours(pred, hours)
    null = np.array([anchored.circ_err_hours(pred, rng.permutation(hours)).mean() for _ in range(permutations)])
    z = np.exp(1j * pred)
    out = dict(heldout_abs_mae_hours=float(err.mean()), heldout_median_error_hours=float(np.median(err)),
               permutation_p=float((1 + np.sum(null <= err.mean())) / (1 + permutations)),
               inferred_R=float(abs(z.mean())), true_R=float(abs(np.exp(1j * hours * np.pi / 12).mean())))
    if 0 in hours and 6 in hours:
        out["zt0_zt6_gap_hours"] = float(abs(np.angle(z[hours == 6].mean() / z[hours == 0].mean())) * 12 / np.pi)
    return out


def clock_validation(logx_clock, pred, clock_peak_zt):
    """Cosinor of each held-out clock gene (mouse pseudobulks) on the predicted phases. Absolute
    peak error against the Atger clock peaks: no rotation is fitted, the frame is already ZT."""
    d = np.column_stack([np.ones(len(pred)), np.cos(pred), np.sin(pred)])
    coef, *_ = np.linalg.lstsq(d, logx_clock, rcond=None)
    peak = np.arctan2(coef[2], coef[1]) * 12 / np.pi % 24
    err = np.abs((peak - clock_peak_zt + 12) % 24 - 12)
    resid = logx_clock - d @ coef
    r2 = 1 - resid.var(axis=0) / logx_clock.var(axis=0)
    return dict(clock_peak_error_hours=float(np.median(err)), clock_cosinor_r2=float(np.median(r2)),
                clock_genes_validated=int(len(err)))


# ------------------------------------------------------------------ driver

def run(data, wide_ref, clock_ref, *, scenarios=SCENARIOS, arms=tuple(ARMS), units=UNITS, k=50,
        seed=20261203, permutations=999):
    genes = np.asarray(data.genes)
    is_clock = np.isin(genes, list(HELD_OUT_CLOCK))
    wide = wide_ref[wide_ref.gene.isin(set(genes))].reset_index(drop=True)
    wide_noclock = wide[~wide.gene.isin(HELD_OUT_CLOCK)].reset_index(drop=True)
    clock_ref = clock_ref[clock_ref.gene.isin(set(genes))].reset_index(drop=True)
    clock_cols = data.gene_index(list(clock_ref.gene))
    rhythmic_in_ref = set(wide.gene)
    zt = data.mice.set_index("mouse").zt
    rows_out, per_mouse = [], []
    for scenario in scenarios:
        srows = scenario_rows(data, scenario)
        mice = [m for m in data.mice.mouse if np.any(data.mouse[srows] == m)]
        mouse_rows = {m: srows[data.mouse[srows] == m] for m in mice}
        counts = np.vstack([np.asarray(data.counts[mouse_rows[m]].sum(axis=0)).ravel() for m in mice]).astype(float)
        depth = np.array([data.depth[mouse_rows[m]].sum() for m in mice], dtype=float)  # same depth as the reads
        logx = np.log((counts + 0.5) / depth[:, None] * 1e4)
        hours = zt.loc[mice].to_numpy(float)
        for arm in arms:
            cfg = {**DEFAULTS, **ARMS[arm]}
            rng = np.random.default_rng(np.random.SeedSequence([seed, 31, sum(map(ord, arm + scenario))]))
            ref = (wide if cfg["clock_in_ref"] else wide_noclock).head(cfg["ref_n"])
            c0 = ref[["a_ln", "b_ln"]].to_numpy()
            if cfg["shuffled"]:
                pool = np.flatnonzero(~is_clock & ~np.isin(genes, list(rhythmic_in_ref)) & (counts.min(axis=0) >= 20))
                ref_cols = rng.choice(pool, size=len(ref), replace=False)
            else:
                ref_cols = data.gene_index(list(ref.gene))
            cand_mask = ~is_clock
            pred = {u: np.full(len(mice), np.nan) for u in units}
            within = {u: np.full(len(mice), np.nan) for u in units}
            fold_diag, selected = [], []
            for i, held in enumerate(mice):
                tr = np.arange(len(mice)) != i
                cols, level, a, b, diag = train_fold(logx[tr], counts[tr], ref_cols, c0, cand_mask, cfg, rng)
                fold_diag.append(diag)
                names = genes[cols]
                selected.append(set(names))
                for u in units:
                    cu, du = unit_counts(data, mouse_rows[held], cols, u, k, seed, cols)
                    th = read_poisson(cu, du, level, a, b)
                    pred[u][i] = circ_mean(th)
                    within[u][i] = abs(np.mean(np.exp(1j * th)))
            n_sel = np.mean([len(s) for s in selected])
            share_ref = np.mean([np.mean([g in rhythmic_in_ref for g in s]) for s in selected])
            stable = len(set.intersection(*selected)) if selected else 0
            for u in units:
                s = score(pred[u], hours, np.random.default_rng(np.random.SeedSequence([seed, 92])), permutations)
                s.update(clock_validation(logx[:, clock_cols], pred[u], clock_ref.peak_zt.to_numpy()))
                row = dict(scenario=scenario, arm=arm, unit=u, mice=len(mice), ref_n=cfg["ref_n"],
                           screen_n=cfg["screen_n"] if cfg["screen"] else 0, genes_used=float(n_sel),
                           clock_genes_used=int(max(len(s_ & HELD_OUT_CLOCK) for s_ in selected)),
                           share_selected_rhythmic_in_atger=float(share_ref), genes_in_every_fold=stable,
                           median_within_mouse_R=float(np.median(within[u])),
                           mean_iterations=float(np.mean([d["iterations"] for d in fold_diag])),
                           folds_screened=int(sum(d["screened"] for d in fold_diag)),
                           mean_theta0_R=float(np.mean([d["theta0_R"] for d in fold_diag])), **s)
                rows_out.append(row)
                per_mouse += [dict(scenario=scenario, arm=arm, unit=u, mouse=m, zt=h, pred_zt=float(p * 12 / np.pi % 24),
                                   within_mouse_R=float(r)) for m, h, p, r in zip(mice, hours, pred[u], within[u])]
                print(scenario, arm, u, {kk: round(v, 2) for kk, v in s.items()}, flush=True)
    return pd.DataFrame(rows_out), pd.DataFrame(per_mouse)


def synthetic_inputs(seed=7, ref_noise_hours=1.0):
    """Synthetic cells (clock panel + 300 extra rhythmic genes + a non-circadian axis + noise) and a
    slightly miscalibrated reference for the extra genes. Clock genes only validate."""
    data = cells.synthetic(n_rhythmic=300)
    peaks = cells.synthetic_rhythmic_peaks(7, 300)
    rng = np.random.default_rng(seed)
    ref_peaks = (peaks + rng.normal(0, ref_noise_hours, len(peaks))) % 24
    wide = pd.DataFrame(dict(gene=[f"RHY{i}" for i in range(300)], a_ln=0.8 * np.cos(2 * np.pi * ref_peaks / 24),
                             b_ln=0.8 * np.sin(2 * np.pi * ref_peaks / 24), amplitude_ln=0.8, peak_zt=ref_peaks,
                             partial_r2=0.9))
    return data, wide, anchored.synthetic_reference()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=("droin", "synthetic"), default="droin")
    ap.add_argument("--archive", type=Path, default=cells.REPO / "slides_reproduction/data/GSE145197/GSE145197_RAW.tar")
    ap.add_argument("--wide-reference", type=Path, default=HERE / "atger_rhythmic_reference.tsv")
    ap.add_argument("--clock-reference", type=Path, default=HERE / "atger_clock_reference.tsv")
    ap.add_argument("--out", type=Path, default=HERE / "results/droin_clockfree_v1")
    ap.add_argument("--arms", nargs="+", default=list(ARMS), choices=list(ARMS))
    ap.add_argument("--units", nargs="+", default=list(UNITS), choices=list(UNITS))
    ap.add_argument("--scenarios", nargs="+", default=list(SCENARIOS), choices=list(SCENARIOS))
    ap.add_argument("--k", type=int, default=50)
    ap.add_argument("--seed", type=int, default=20261203)
    ap.add_argument("--permutations", type=int, default=999)
    args = ap.parse_args()
    if args.source == "synthetic":
        data, wide, clock_ref = synthetic_inputs()
    else:
        data = cells.read_droin(args.archive)
        wide = pd.read_csv(args.wide_reference, sep="\t")
        clock_ref = pd.read_csv(args.clock_reference, sep="\t")
        clock_ref = clock_ref[clock_ref.partial_r2 >= 0.5]
    args.out.mkdir(parents=True, exist_ok=True)
    summary, per_mouse = run(data, wide, clock_ref, scenarios=tuple(args.scenarios), arms=tuple(args.arms),
                             units=tuple(args.units), k=args.k, seed=args.seed, permutations=args.permutations)
    summary.to_csv(args.out / "clockfree_summary.tsv", sep="\t", index=False)
    per_mouse.to_csv(args.out / "clockfree_per_mouse.tsv", sep="\t", index=False)
    (args.out / "run_config.json").write_text(json.dumps(dict(
        command=sys.argv, args={kk: str(v) for kk, v in vars(args).items()}, source=data.source,
        held_out_clock=sorted(HELD_OUT_CLOCK), arms={a: {**DEFAULTS, **ARMS[a]} for a in args.arms},
        cells=int(len(data.mouse)), genes=int(len(data.genes)), python=platform.python_version(),
        numpy=np.__version__, pandas=pd.__version__), indent=1, default=str))
    cols = ["scenario", "arm", "unit", "heldout_abs_mae_hours", "permutation_p", "inferred_R", "true_R",
            "zt0_zt6_gap_hours", "clock_peak_error_hours", "median_within_mouse_R", "genes_used", "clock_genes_used"]
    print(summary.reindex(columns=cols).round(2).to_string(index=False))


if __name__ == "__main__":
    main()
