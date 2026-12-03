"""Paired core-15 vs liver-47 ridge comparison on the original 36 mouse splits.

Primary endpoint: reduction in circular error of the signed ZT18-to-ZT0
six-hour step. Positive improvement favors the expanded panel. The endpoint
was chosen after inspecting the core-panel benchmark. The 36 splits overlap.
Selection, eligibility and neighbors are frozen before expanded-panel fitting.
"""
import argparse
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analyze_single_cell import knn_within_samples
from timed_four_mouse_holdout import TIMES, predict_fold, ridge_directions, wrap
from validate_timed_hepatocytes import ROOT, read_archive


def run(archive, out, compare_methods=False):
    core = [g for g in (ROOT / "slide_clock_genes.txt").read_text().split()
            if g not in {"CSNK1D", "CSNK1E", "RORB"}]
    additions = pd.read_csv(ROOT / "atger_liver_panel.tsv", sep="\t").gene.tolist()
    genes = core + additions
    if len(genes) != 47 or len(set(genes)) != 47:
        raise ValueError("Expected 15 distinct core genes and 32 distinct additions.")
    frame, audit = read_archive(archive, genes, eligibility_genes=core)
    mice, times = audit.mouse.to_numpy(), audit.zt.to_numpy()
    strata = [np.flatnonzero(times == t) for t in TIMES]
    labels = frame.mouse.to_numpy()
    raw = frame[genes].to_numpy()
    neighbors = frame[core].to_numpy()
    predictions, pairs, features = [], [], []
    for k in (0, 50):
        smooth, _ = knn_within_samples(raw, labels, k, neighbor_features=neighbors)
        for fold, held in enumerate(product(*strata), start=1):
            test = np.array(held)
            train = ~np.isin(labels, mice[test])
            estimates = {}
            for name, panel in [("core", core), ("expanded", genes)]:
                x = smooth[:, :len(panel)]
                active = x[train].var(axis=0) >= 1e-12
                features.append(dict(k=k, fold=fold, panel=name, used=int(active.sum()),
                                     excluded=",".join(np.array(panel)[~active])))
                if compare_methods:
                    methods = predict_fold(x, labels, mice, times, test)
                else:
                    methods = {"ridge": ridge_directions(x, labels, mice, times, test) * 12 / np.pi % 24}
                estimates[name] = methods
                for method, pred in methods.items():
                    for mouse, zt, value in zip(mice[test], times[test], pred):
                        predictions.append(dict(k=k, fold=fold, panel=name, method=method, mouse=mouse, zt=zt,
                                                predicted_zt=value, error_hours=abs(wrap(value-zt))))
            for method in estimates["core"]:
                for a, b in [(3, 0), (1, 2)]:
                    row = dict(k=k, method=method, fold=fold, pair=f"ZT{TIMES[a]}_to_ZT{TIMES[b]}",
                               first_mouse=mice[test[a]], last_mouse=mice[test[b]])
                    for name, methods in estimates.items():
                        pred = methods[method]
                        step = wrap(pred[b] - pred[a])
                        row[name + "_step"] = step
                        row[name + "_error"] = abs(wrap(step - 6))
                    row["improvement_hours"] = row["core_error"] - row["expanded_error"]
                    pairs.append(row)
    pairs = pd.DataFrame(pairs)
    predictions = pd.DataFrame(predictions)
    summary = []
    for (k, method, pair), group in pairs.groupby(["k", "method", "pair"], sort=False):
        valid = group.dropna(subset=["improvement_hours"])
        row = dict(k=k, method=method, pair=pair, scheduled=len(group), valid_pairs=len(valid),
                   unique_mouse_pairs=len(valid.drop_duplicates(["first_mouse", "last_mouse"])),
                   mean_improvement_hours=valid.improvement_hours.mean())
        for name in ("core", "expanded"):
            row[name + "_median_signed_step"] = valid[name + "_step"].median()
            row[name + "_mean_step_error"] = valid[name + "_error"].mean()
            row[name + "_within_3h"] = (valid[name + "_error"] <= 3).mean()
        summary.append(row)
    endpoints = pd.DataFrame(summary)
    scores = predictions.groupby(["k", "method", "panel"]).error_hours.agg(
        scheduled="size", valid_predictions="count", time_balanced_mae="mean").reset_index()
    if not compare_methods:
        for table in (endpoints, scores, pairs, predictions):
            table.drop(columns="method", inplace=True)
    out.mkdir(parents=True, exist_ok=True)
    for name, table in [("pair_summary", endpoints), ("summary", scores), ("paired_folds", pairs),
                        ("predictions", predictions), ("training_features", pd.DataFrame(features))]:
        table.to_csv(out / f"{name}.tsv", sep="\t", index=False)
    print(endpoints.round(3).to_string(index=False))
    print(scores.round(3).to_string(index=False))
    print(f"Wrote {out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ROOT / "data/GSE145197/GSE145197_RAW.tar")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--compare-methods", action="store_true",
                        help="Run training-calibrated PCA and ridge on both panels and shared folds.")
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        folder = "timed_liver_panel_methods" if args.compare_methods else "timed_liver_panel_comparison"
        run(args.archive, args.out or ROOT / "results" / folder, args.compare_methods)
