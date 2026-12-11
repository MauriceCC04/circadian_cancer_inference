"""Two ways to use more genes than the clock panel, both anchored to real time.

Both take one idea from the papers and repair the part that failed in the first runs.

A. ``panel_size`` (DCPR's seed genes from a timed reference, with the rhythms fixed as well).
   Use the N most rhythmic genes of the independent Atger liver series, with their reference
   cosine/sine coefficients, instead of the ten clock genes. Question: do more reference genes
   make pools or single cells usable, and do they steady the mouse-level estimate?

B. ``anchor_expand`` (PENN's two-stage screen, with a real-time first pass instead of a rough
   embedding). Leave one mouse out. On the other mice: (1) phase from the ten anchored clock
   genes, no labels; (2) fit every other gene as level + cosine + sine of that phase and keep the
   N best; (3) read the held-out mouse's time from those newly found genes alone. The seed-free
   screen failed because its first pass followed a non-circadian axis. Here only ten anchor genes
   need a known rhythm; everything else is learned from the untimed data, and the test is on a
   mouse that took no part in the selection. The clock genes are not among the selected genes, so
   this also gives time evidence that is independent of the anchor panel.

Checks built into B: random gene sets of the same size, whole-mouse label permutations, the
share of selected genes that are rhythmic in the independent reference, and the agreement of
their learned peak times with the reference peak times.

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

import anchored  # noqa: E402
import cells  # noqa: E402

SIZES = (30, 100, 300, 1000)
EXPAND_SIZES = (30, 100, 300)


# ---------------------------------------------------------------- A. panel size

def panel_size(data, clock_ref, wide_ref, *, sizes=SIZES, k=50, seed=20261203, permutations=999):
    present = wide_ref[wide_ref.gene.isin(set(data.genes))].reset_index(drop=True)
    panels = {"clock": clock_ref}
    panels.update({f"top{n}": present.head(n) for n in sizes if len(present) >= n})
    rows = []
    for (name, ref), scenario, unit in itertools.product(panels.items(), anchored.SCENARIOS, anchored.UNITS):
        methods = ("projection", "anchored") if unit == "pseudobulk" else ("projection",)
        for method in methods:
            s, _ = anchored.run_arm(data, ref, scenario, unit, method, k=k, seed=seed, permutations=permutations)
            s.pop("genes")
            rows.append(dict(panel=name, n_genes=len(ref), **s))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- B. anchor, then expand

def mouse_pseudobulk(data):
    mice = list(data.mice.mouse)
    counts = np.vstack([np.asarray(data.counts[data.mouse == m].sum(axis=0)).ravel() for m in mice])
    depth = np.array([data.depth[data.mouse == m].sum() for m in mice])
    return counts, depth, np.array(mice)


def harmonic_fit(x, theta):
    """Per-gene OLS of x (units x genes) on [1, cos, sin]. Returns level, a, b, R^2."""
    design = np.column_stack([np.ones(len(theta)), np.cos(theta), np.sin(theta)])
    beta, *_ = np.linalg.lstsq(design, x, rcond=None)
    resid = x - design @ beta
    total = np.sum((x - x.mean(axis=0))**2, axis=0)
    r2 = 1 - np.divide(np.sum(resid**2, axis=0), total, out=np.ones_like(total), where=total > 0)
    return beta[0], beta[1], beta[2], r2


def read_phase(x, level, a, b):
    coef, *_ = np.linalg.lstsq(np.column_stack([a, b]), x - level, rcond=None)
    return float(np.arctan2(coef[1], coef[0]) % (2 * np.pi)), float(np.hypot(coef[0], coef[1]))


def anchor_expand(data, clock_ref, wide_ref, *, sizes=EXPAND_SIZES, min_count=20, min_amplitude=0.2,
                  seed=20261203, permutations=999, random_sets=200):
    counts, depth, mice = mouse_pseudobulk(data)
    hours = data.mice.set_index("mouse").zt.loc[mice].to_numpy(float)
    logx = np.log((counts + 0.5) / depth[:, None] * 1e4)
    anchor_genes = [g for g in clock_ref.gene if g in set(data.genes)]
    anchor_cols = data.gene_index(anchor_genes)
    basis = clock_ref.set_index("gene").loc[anchor_genes, ["a_ln", "b_ln"]].to_numpy()
    is_anchor = np.isin(data.genes, anchor_genes)
    reference_rhythmic = set(wide_ref.gene)
    reference_peak = wide_ref.set_index("gene").peak_zt
    rng = np.random.default_rng(np.random.SeedSequence([seed, 77]))
    variants = ["anchor_only"] + [f"learned_top{n}" for n in sizes] + [f"random{n}" for n in sizes]
    predictions = {v: np.full(len(mice), np.nan) for v in variants if not v.startswith("random")}
    random_errors = {n: [] for n in sizes}
    fold_rows, gene_rows = [], []
    for i, held in enumerate(mice):
        train = np.arange(len(mice)) != i
        weights = np.full(train.sum(), 1 / train.sum())
        theta, _, _ = anchored.anchored(logx[train][:, anchor_cols], basis, weights)
        # anchor genes: levels from training mice, then read the held-out mouse
        fitted = np.column_stack([np.cos(theta), np.sin(theta)]) @ basis.T
        level = np.mean(logx[train][:, anchor_cols] - fitted, axis=0)
        predictions["anchor_only"][i], _ = read_phase(logx[i, anchor_cols], level, basis[:, 0], basis[:, 1])
        # candidates: every non-anchor gene with enough counts in every training mouse
        candidate = np.flatnonzero(~is_anchor & (counts[train].min(axis=0) >= min_count))
        lvl, a, b, r2 = harmonic_fit(logx[train][:, candidate], theta)
        amplitude = np.hypot(a, b)
        eligible = np.flatnonzero(amplitude >= min_amplitude)
        order = eligible[np.argsort(-r2[eligible], kind="stable")]
        base_rate = float(np.mean([g in reference_rhythmic for g in data.genes[candidate]]))
        for n in sizes:
            pick = order[:n]
            predictions[f"learned_top{n}"][i], amp = read_phase(logx[i, candidate[pick]], lvl[pick], a[pick], b[pick])
            names = data.genes[candidate[pick]]
            in_ref = np.array([g in reference_rhythmic for g in names])
            learned_peak = (np.arctan2(b[pick], a[pick]) * 12 / np.pi) % 24
            peak_gap = [abs((learned_peak[j] - reference_peak[g] + 12) % 24 - 12)
                        for j, g in enumerate(names) if g in reference_rhythmic]
            fold_rows.append(dict(held_out=held, zt=hours[i], n=n, candidates=len(candidate), eligible=len(eligible),
                                  selected=len(pick), min_selected_r2=float(r2[pick].min()),
                                  share_rhythmic_in_reference=float(in_ref.mean()),
                                  candidate_base_rate=base_rate,
                                  median_peak_gap_vs_reference_hours=float(np.median(peak_gap)) if peak_gap else np.nan,
                                  held_out_amplitude=amp))
            gene_rows += [dict(held_out=held, n=n, gene=g, train_r2=float(r2[p]), amplitude_ln=float(amplitude[p]),
                               learned_peak_zt=float(lp), rhythmic_in_reference=bool(r))
                          for g, p, lp, r in zip(names, pick, learned_peak, in_ref)]
            errs = []
            for _ in range(random_sets):
                rp = rng.choice(len(candidate), size=min(n, len(candidate)), replace=False)
                ph, _ = read_phase(logx[i, candidate[rp]], lvl[rp], a[rp], b[rp])
                errs.append(anchored.circ_err_hours(np.array([ph]), hours[i:i + 1])[0])
            random_errors[n].append(np.mean(errs))
    perm_rng = np.random.default_rng(np.random.SeedSequence([seed, 78]))
    summary = []
    for v in variants:
        if v.startswith("random"):
            n = int(v[6:])
            summary.append(dict(variant=v, n_genes=n, heldout_abs_mae_hours=float(np.mean(random_errors[n])),
                                note=f"mean over {random_sets} random candidate sets per fold, same fitting"))
            continue
        pred = predictions[v]
        err = anchored.circ_err_hours(pred, hours)
        null = np.array([anchored.circ_err_hours(pred, perm_rng.permutation(hours)).mean() for _ in range(permutations)])
        summary.append(dict(variant=v, n_genes=len(anchor_genes) if v == "anchor_only" else int(v[11:]),
                            heldout_abs_mae_hours=float(err.mean()), heldout_median_error_hours=float(np.median(err)),
                            heldout_max_error_hours=float(err.max()),
                            null_median_mae_hours=float(np.median(null)) if permutations else np.nan,
                            permutation_p=float((1 + np.sum(null <= err.mean())) / (1 + permutations)) if permutations else np.nan))
    per_mouse = pd.DataFrame({"mouse": mice, "zt": hours, **{v: (p * 12 / np.pi) % 24 for v, p in predictions.items()}})
    return pd.DataFrame(summary), pd.DataFrame(fold_rows), pd.DataFrame(gene_rows), per_mouse


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=("droin", "synthetic"), default="droin")
    ap.add_argument("--archive", type=Path, default=cells.REPO / "slides_reproduction/data/GSE145197/GSE145197_RAW.tar")
    ap.add_argument("--clock-reference", type=Path, default=HERE / "atger_clock_reference.tsv")
    ap.add_argument("--wide-reference", type=Path, default=HERE / "atger_rhythmic_reference.tsv")
    ap.add_argument("--out", type=Path, default=HERE / "results/droin_expand_v1")
    ap.add_argument("--seed", type=int, default=20261203)
    ap.add_argument("--permutations", type=int, default=999)
    args = ap.parse_args()
    if args.source == "synthetic":
        data = cells.synthetic(n_rhythmic=200)
        clock_ref = anchored.synthetic_reference()
        peaks = cells.synthetic_rhythmic_peaks(7, 200)
        wide_ref = pd.DataFrame(dict(gene=[f"RHY{i}" for i in range(200)], a_ln=0.8 * np.cos(2 * np.pi * peaks / 24),
                                     b_ln=0.8 * np.sin(2 * np.pi * peaks / 24), amplitude_ln=0.8, peak_zt=peaks,
                                     partial_r2=1.0))
    else:
        data = cells.read_droin(args.archive)
        clock_ref = anchored.load_reference(args.clock_reference)
        wide_ref = pd.read_csv(args.wide_reference, sep="\t")
    args.out.mkdir(parents=True, exist_ok=True)
    size = panel_size(data, clock_ref, wide_ref, seed=args.seed, permutations=args.permutations)
    size.to_csv(args.out / "panel_size.tsv", sep="\t", index=False)
    summary, folds, genes, per_mouse = anchor_expand(data, clock_ref, wide_ref, seed=args.seed,
                                                     permutations=args.permutations)
    summary.to_csv(args.out / "anchor_expand_summary.tsv", sep="\t", index=False)
    folds.to_csv(args.out / "anchor_expand_folds.tsv", sep="\t", index=False)
    genes.to_csv(args.out / "anchor_expand_genes.tsv", sep="\t", index=False)
    per_mouse.to_csv(args.out / "anchor_expand_per_mouse.tsv", sep="\t", index=False)
    import scipy
    (args.out / "run_config.json").write_text(json.dumps(dict(
        command=sys.argv, args={k: str(v) for k, v in vars(args).items()}, source=data.source,
        cells=int(len(data.mouse)), genes=int(len(data.genes)), python=platform.python_version(),
        numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__), indent=1))
    show = size[(size.scenario == "balanced") & (size.method == "projection")]
    print(show.pivot(index="panel", columns="unit", values="abs_mae_hours").round(2).to_string())
    print(summary.round(2).to_string(index=False))
    print(folds.groupby("n")[["share_rhythmic_in_reference", "candidate_base_rate",
                              "median_peak_gap_vs_reference_hours"]].mean().round(2).to_string())


if __name__ == "__main__":
    main()
