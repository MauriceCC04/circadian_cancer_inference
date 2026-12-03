"""Measure how often expression/detection-matched panels beat the Atger panel.

Fixed design: 99 panels; 32 matched slots plus the 15 core genes; the same
ten mice, 36 joint holdouts and core-gene KNN graph. The primary metric is
the k=50 PCA mean circular error of the signed ZT18-to-ZT0 step.
Matching pools expression from the benchmark cohort without any time labels.
Specificity in this cohort is descriptive; this is not a permutation p-value.
"""
import argparse
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analyze_single_cell import knn_within_samples
from timed_four_mouse_holdout import TIMES, pca_directions, wrap
from validate_timed_hepatocytes import ROOT, SEED, read_archive


def get_profiles(archive, core):
    samples = []

    def collect(counts, depth):
        counts = counts.groupby(level=0).sum()
        normalized = np.log1p(counts.div(depth, axis=1) * 10000)
        samples.append(pd.DataFrame({"detection": (counts > 0).mean(axis=1),
                                     "expression": normalized.mean(axis=1)}))

    read_archive(archive, core, selected_counts_callback=collect)
    # Give each mouse equal weight, counting absent features as zero.
    return pd.concat(samples).groupby(level=0).sum() / len(samples)


def draw_panels(profiles, targets, excluded, draws, rng):
    observed = profiles.reindex(targets, fill_value=0)
    pool = profiles.loc[(profiles.detection > 0) & ~profiles.index.isin(excluded)].sort_index()
    if len(pool) < len(targets):
        raise ValueError("Too few detected non-panel genes for distinct controls.")
    # Rank by the distance in the two marginal percentiles, which puts
    # detection and expression on comparable scales despite their skew.
    def coordinates(frame):
        return np.column_stack([np.searchsorted(np.sort(pool[c]), frame[c], side="right") / len(pool)
                                for c in ("detection", "expression")])

    distances = np.linalg.norm(coordinates(observed)[:, None] - coordinates(pool)[None], axis=2)
    order = np.argsort(distances, axis=1, kind="stable")
    panels, matches = [], []
    for draw in range(1, draws + 1):
        chosen = list(targets)
        used = set()
        for i in rng.permutation(len(targets)):
            gene = targets[i]
            if observed.iloc[i].detection == 0:
                # The actual zero column has no predictive information in either arm.
                control, distance = gene, 0.
            else:
                nearest = [j for j in order[i, :20 + len(targets)] if j not in used][:20]
                j = rng.choice(nearest)
                used.add(j)
                control, distance = pool.index[j], distances[i, j]
            chosen[i] = control
            stats = profiles.reindex([control], fill_value=0).iloc[0]
            matches.append(dict(draw=draw, target=gene, control=control, percentile_distance=distance,
                                target_detection=observed.iloc[i].detection, control_detection=stats.detection,
                                target_expression=observed.iloc[i].expression, control_expression=stats.expression))
        panels.append(chosen)
    return panels, pd.DataFrame(matches)


def run(archive, out, draws, seed):
    if draws < 1:
        raise ValueError("Use at least one control panel.")
    deck = (ROOT / "slide_clock_genes.txt").read_text().split()
    core = [g for g in deck if g not in {"CSNK1D", "CSNK1E", "RORB"}]
    targets = pd.read_csv(ROOT / "atger_liver_panel.tsv", sep="\t").gene.tolist()
    profiles = get_profiles(archive, core)
    panels, matches = draw_panels(profiles, targets, set(deck + targets), draws, np.random.default_rng(seed))
    panels.insert(0, targets)
    genes = list(dict.fromkeys(core + [g for panel in panels for g in panel]))
    frame, audit = read_archive(archive, genes, eligibility_genes=core)
    mice, times, labels = audit.mouse.to_numpy(), audit.zt.to_numpy(), frame.mouse.to_numpy()
    strata = [np.flatnonzero(times == t) for t in TIMES]
    folds = [np.array(held) for held in product(*strata)]
    raw, neighbors = frame[genes].to_numpy(), frame[core].to_numpy()
    scores = []
    for k in (0, 50):
        smooth, _ = knn_within_samples(raw, labels, k, neighbor_features=neighbors)
        for draw, extra in enumerate(panels):
            x = smooth[:, pd.Index(genes).get_indexer(core + extra)]
            predictions = np.stack([pca_directions(x, labels, mice, times, test) for test in folds])
            hours = predictions * 12 / np.pi
            row = dict(k=k, draw=draw, seed=seed, valid_predictions=np.isfinite(hours).sum(),
                       mae=np.abs(wrap(hours - TIMES)).mean())
            for key, a, b in [("zt18_to_0", 3, 0), ("zt6_to_12", 1, 2)]:
                error = np.abs(wrap(hours[:, b] - hours[:, a] - 6))
                row[key] = error.mean()
            scores.append(row)
    scores = pd.DataFrame(scores)
    rows = []
    for k, block in scores.groupby("k"):
        reference = block.loc[block.draw == 0].iloc[0]
        for metric in ("zt18_to_0", "zt6_to_12", "mae"):
            values = block.loc[block.draw > 0, metric].dropna()
            if not np.isfinite(reference[metric]) or values.empty:
                raise ValueError(f"No complete comparison for k={k}, {metric}.")
            n = int((values <= reference[metric] + 1e-10).sum())
            rows.append(dict(k=k, metric=metric, atger_hours=reference[metric],
                             control_median_hours=values.median(), control_q025=values.quantile(.025),
                             control_q975=values.quantile(.975), controls_as_good=n,
                             valid_controls=len(values), requested_controls=draws, fraction_as_good=n/len(values)))
    summary = pd.DataFrame(rows)
    out.mkdir(parents=True, exist_ok=True)
    for name, table in [("summary", summary), ("panel_scores", scores), ("gene_matches", matches)]:
        table.to_csv(out / f"{name}.tsv", sep="\t", index=False)
    print(summary.round(4).to_string(index=False))
    print(f"Wrote {out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ROOT / "data/GSE145197/GSE145197_RAW.tar")
    parser.add_argument("--out", type=Path, default=ROOT / "results/timed_matched_panel_controls")
    parser.add_argument("--draws", type=int, default=99)
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        run(args.archive, args.out, args.draws, args.seed)
