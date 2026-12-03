"""Compare the PCA angle and supervised sine/cosine ridge on joint ZT holdouts.

Input is the same cached GSE145197 archive as validate_timed_hepatocytes.py.
Enumerate all ways to hold out one mouse at each of ZT0, 6, 12 and 18.
Fit each method on the remaining six mice; both methods circular-average
per-cell directions within each held-out mouse. Splits overlap, so all
summaries are descriptive. No tuning or interval estimates across folds.
"""

import argparse
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

from analyze_single_cell import knn_within_samples, project_panel
from validate_timed_hepatocytes import ROOT, read_archive

TIMES = (0, 6, 12, 18)
RIDGE_ALPHA = 1.0


def wrap(hours):
    return (hours + 12) % 24 - 12


def mouse_directions(coords, labels, mice):
    # A zero vector has no direction. Record a missing prediction if all
    # directions vanish or if the circular average cancels.
    z = coords[:, 0] + 1j * coords[:, 1]
    units = np.divide(z, abs(z), out=np.zeros_like(z), where=abs(z) > 1e-12)
    means = np.array([units[labels == mouse].mean() for mouse in mice])
    return np.where(abs(means) > 1e-12, np.angle(means), np.nan)


def pca_directions(x, labels, mice, times, test):
    train_mouse = ~np.isin(np.arange(len(mice)), test)
    train_cell = np.isin(labels, mice[train_mouse])
    keep = x[train_cell].var(axis=0) >= 1e-12
    x = x[:, keep]
    if x.shape[1] < 2:
        raise ValueError("Too few training-variable panel genes.")
    coords, pca, _, _ = project_panel(x, labels, train_cell, 0, svd_solver="full")
    if pca.explained_variance_[1] < 1e-12:
        raise ValueError("Training PCA has no second axis.")
    phase = mouse_directions(coords, labels, mice)
    t = times[train_mouse] * np.pi / 12
    train_angles = phase[train_mouse]
    align = np.array([np.exp(1j * (t - sign * train_angles)).mean() for sign in (1, -1)])
    j = np.argmax(abs(align))
    pca_angle = (1, -1)[j] * phase[test] + np.angle(align[j])
    if not np.isfinite(align).all() or abs(align[j]) < 1e-12:
        pca_angle[:] = np.nan

    return pca_angle


def predict_fold(x, labels, mice, times, test):
    pca_angle = pca_directions(x, labels, mice, times, test)
    ridge_angle = ridge_directions(x, labels, mice, times, test)
    return {"pca": pca_angle * 12 / np.pi % 24, "ridge": ridge_angle * 12 / np.pi % 24}


def ridge_directions(x, labels, mice, times, test):
    train_mouse = ~np.isin(np.arange(len(mice)), test)
    train_cell = np.isin(labels, mice[train_mouse])
    x = x[:, x[train_cell].var(axis=0) >= 1e-12]
    t = times[train_mouse] * np.pi / 12
    # Same training-cell standardization and retained genes as PCA. Each
    # mouse contributes total weight one to the supervised objective.
    scaler = StandardScaler().fit(x[train_cell])
    standardized = scaler.transform(x)
    train_ids = labels[train_cell]
    angle_by_id = dict(zip(mice[train_mouse], t))
    angles = np.array([angle_by_id[m] for m in train_ids])
    _, inverse, counts = np.unique(train_ids, return_inverse=True, return_counts=True)
    model = Ridge(alpha=RIDGE_ALPHA, solver="svd").fit(
        standardized[train_cell], np.column_stack((np.cos(angles), np.sin(angles))),
        sample_weight=1 / counts[inverse])
    ridge_angle = mouse_directions(model.predict(standardized[~train_cell]), labels[~train_cell], mice[test])
    return ridge_angle



def run(archive, out):
    genes = [g for g in (ROOT / "slide_clock_genes.txt").read_text().split()
             if g not in {"CSNK1D", "CSNK1E", "RORB"}]
    frame, audit = read_archive(archive, genes)
    mice, times = audit.mouse.to_numpy(), audit.zt.to_numpy()
    strata = [np.flatnonzero(times == t) for t in TIMES]
    if min(map(len, strata)) < 2:
        raise ValueError("Each time needs a training and a held-out mouse.")
    labels = frame.mouse.to_numpy()
    predictions, pairs = [], []
    for k in (0, 50):
        x, _ = knn_within_samples(frame[genes].to_numpy(), labels, k)
        for fold, held in enumerate(product(*strata), start=1):
            test = np.array(held)
            for method, pred in predict_fold(x, labels, mice, times, test).items():
                key = dict(k=k, method=method, fold=fold)
                for mouse, zt, estimate in zip(mice[test], times[test], pred):
                    predictions.append(dict(**key, mouse=mouse, zt=zt, predicted_zt=estimate,
                                            error_hours=abs(wrap(estimate - zt))))
                for first, last in [(1, 2), (3, 0)]:
                    step = wrap(pred[last] - pred[first])
                    pairs.append(dict(**key, pair=f"ZT{TIMES[first]}_to_ZT{TIMES[last]}",
                                      first_mouse=mice[test[first]], last_mouse=mice[test[last]],
                                      signed_step_hours=step, step_error_hours=abs(wrap(step - 6))))
    predictions = pd.DataFrame(predictions)
    pairs = pd.DataFrame(pairs)
    keys = ["k", "method"]
    scores = predictions.groupby(keys).agg(folds=("fold", "nunique"), mice=("mouse", "nunique"),
        scheduled_predictions=("zt", "size"), valid_predictions=("error_hours", "count"),
        time_balanced_mae=("error_hours", "mean")).reset_index()
    pair_summary = pairs.groupby(keys + ["pair"]).agg(
        scheduled_pairs=("fold", "size"), valid_pairs=("signed_step_hours", "count"),
        median_signed_step=("signed_step_hours", "median"), mean_step_error=("step_error_hours", "mean"),
        within_3h_of_true_step=("step_error_hours", lambda x: (x.dropna() <= 3).mean())).reset_index()
    out.mkdir(parents=True, exist_ok=True)
    for name, table in [("summary", scores), ("pair_summary", pair_summary),
                        ("predictions", predictions), ("pairs", pairs)]:
        table.to_csv(out / f"{name}.tsv", sep="\t", index=False)
    print(scores.round(3).to_string(index=False))
    print(pair_summary.round(3).to_string(index=False))
    print(f"Wrote {out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ROOT / "data/GSE145197/GSE145197_RAW.tar")
    parser.add_argument("--out", type=Path, default=ROOT / "results/timed_four_mouse_holdout")
    args = parser.parse_args()
    if not args.archive.is_file():
        parser.error("Supply --archive or first run validate_timed_hepatocytes.py to cache GSE145197.")
    with threadpool_limits(limits=1):
        run(args.archive, args.out)
