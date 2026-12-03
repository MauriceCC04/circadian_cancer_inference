"""Held-out-mouse recovery of the four collection ZTs in Droin et al., GSE145197.

Each GSM is a separate mouse. ZT0 is lights on. One time per terminal sample.
Axis calibration uses only training mice, with equal weight per mouse.
The null shuffles complete mouse labels and recalibrates every fold.
"""

import argparse
import gzip
import shutil
import tarfile
import tempfile
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analyze_single_cell import knn_within_samples, project_panel
from pal_phase_contrast import ROOT, SEED

URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE145nnn/GSE145197/suppl/GSE145197_RAW.tar"
TITLES = ["ZT00A", "ZT00B", "ZT00C", "ZT06A", "ZT06B", "ZT12A", "ZT12B", "ZT12C", "ZT18A", "ZT18B"]


def read_archive(path, genes, *, eligibility_genes=None, selected_counts_callback=None):
    frames, audit = [], []
    rng = np.random.default_rng(SEED)
    with tarfile.open(path) as archive:
        members = {Path(m.name).name: m for m in archive.getmembers() if m.isfile()}
        for i, title in enumerate(TITLES):
            gsm = f"GSM{4308343 + i}"
            name = f"{gsm}_UMI_tab_{title}.txt.gz"
            if name not in members:
                raise ValueError(f"Missing expected GEO file {name}. Available files: {list(members)}")
            with gzip.open(archive.extractfile(members[name]), "rt") as handle:
                matrix = pd.read_csv(handle, sep="\t", index_col=0)
            values = matrix.to_numpy()
            if not np.isfinite(values).all() or (values < 0).any():
                raise ValueError(f"{name}: expected finite nonnegative UMI table.")
            fractional = bool((values != np.floor(values)).any())
            depth = matrix.sum()
            detected = (matrix > 0).sum()
            # Mouse nomenclature includes Arntl (Bmal1). Other panel symbols
            # have the same spelling ignoring capitalization.
            symbols = matrix.index.astype(str).str.upper().to_numpy(copy=True)
            symbols[symbols == "BMAL1"] = "ARNTL"
            matrix.index = symbols
            panel = matrix[matrix.index.isin(genes)].groupby(level=0).sum().reindex(genes, fill_value=0).T
            qc = depth.between(1000, 10000) & (detected > 500)
            eligible_panel = panel if eligibility_genes is None else panel[eligibility_genes]
            eligible = panel.index[qc & (eligible_panel.sum(axis=1) > 0)]
            indices = np.sort(rng.choice(len(eligible), size=min(len(eligible), 500), replace=False))
            selected = eligible[indices]
            if len(selected) < 2:
                raise ValueError(f"{name}: only {len(selected)} eligible cells.")
            if selected_counts_callback is not None:
                selected_counts_callback(matrix.loc[:, selected], depth.loc[selected])
            x = np.log1p(panel.loc[selected].div(depth.loc[selected], axis=0) * 10000)
            frames.append(x.assign(mouse=gsm))
            audit.append(dict(mouse=gsm, title=title, fractional_values=fractional, zt=int(title[2:4]), input_cells=len(depth),
                              qc_cells=qc.sum(), panel_positive_qc=len(eligible), used=len(x),
                              detected_panel_genes=",".join(x.columns[(x > 0).any()])))
    return pd.concat(frames), pd.DataFrame(audit)


def mouse_axes(x, labels, mice, k):
    smooth, _ = knn_within_samples(x, labels, k)
    axes = np.empty((len(mice), len(mice)))
    lengths = np.empty_like(axes)
    active = []
    for i, mouse in enumerate(mice):
        train = labels != mouse
        keep = smooth[train].var(axis=0) >= 1e-12
        if keep.sum() < 2:
            raise ValueError(f"{mouse}: fewer than two variable training genes.")
        coords, pca, _, _ = project_panel(smooth[:, keep], labels, train, 0, svd_solver="full")
        if pca.explained_variance_[1] < 1e-12:
            raise ValueError(f"{mouse}: training PCA has no second axis.")
        active.append(keep)
        unit = np.exp(1j * np.arctan2(coords[:, 1], coords[:, 0]))
        for j, other in enumerate(mice):
            v = unit[labels == other].mean()
            if abs(v) < 1e-12:
                raise ValueError(f"{other}: undefined mean phase.")
            axes[i, j], lengths[i, j] = np.angle(v), abs(v)
    return axes, lengths.diagonal(), active


def predict(axes, times):
    # times is draws by mouse. Rows of axes are held-out folds.
    truth = np.exp(1j * times * np.pi / 12)
    pred = np.empty(times.shape)
    for i, angles in enumerate(axes):
        train = np.arange(len(angles)) != i
        # Maximize training mean cosine agreement over rotation and reflection.
        pos = truth[:, train] @ np.exp(-1j * angles[train])
        neg = truth[:, train] @ np.exp(1j * angles[train])
        forward = abs(pos) >= abs(neg)
        rotation = np.angle(np.where(forward, pos, neg))
        pred[:, i] = ((rotation + np.where(forward, angles[i], -angles[i])) * 12 / np.pi) % 24
    return pred


def run(path, out, repetitions):
    genes = [g for g in (ROOT / "slide_clock_genes.txt").read_text().split()
             if g not in {"CSNK1D", "CSNK1E", "RORB"}]
    frame, audit = read_archive(path, genes)
    mice, zt = audit.mouse.to_numpy(), audit.zt.to_numpy()
    rng = np.random.default_rng(SEED)
    times = np.vstack([zt] + [rng.permutation(zt) for _ in range(repetitions)])
    rows, folds, scores = [], [], []
    for k in (0, 50):
        axes, lengths, active = mouse_axes(frame[genes].to_numpy(), frame.mouse.to_numpy(), mice, k)
        pred = predict(axes, times)
        errors = abs((pred - times + 12) % 24 - 12)
        mae = errors.mean(axis=1)
        scores.append(mae)
        rows.append(dict(k=k, mice=len(mice), cells=len(frame), mae_hours=mae[0],
                         median_error_hours=np.median(errors[0]), null_median_mae=np.median(mae[1:]),
                         permutation_p=(1 + (mae[1:] <= mae[0]).sum()) / len(mae),
                         permutations=repetitions, seed=SEED))
        folds.append(audit.assign(k=k, predicted_zt=pred[0], absolute_error_hours=errors[0],
                                  phase_resultant=lengths, training_genes=[",".join(np.array(genes)[m]) for m in active]))
    improvement = scores[0] - scores[1]
    out.mkdir(parents=True, exist_ok=True)
    pd.concat(folds).to_csv(out / "heldout_mice.tsv", sep="\t", index=False)
    summary = pd.DataFrame(rows)
    summary.to_csv(out / "summary.tsv", sep="\t", index=False)
    pd.DataFrame([dict(mae_improvement_hours=improvement[0], null_median=np.median(improvement[1:]),
                       paired_label_null_p=(1 + (improvement[1:] >= improvement[0]).sum()) / len(improvement))]).to_csv(
                           out / "knn_comparison.tsv", sep="\t", index=False)
    print(summary.round(4).to_string(index=False))
    print(f"Wrote {out}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ROOT / "data/GSE145197/GSE145197_RAW.tar")
    parser.add_argument("--out", type=Path, default=ROOT / "results/timed_hepatocytes")
    parser.add_argument("--permutations", type=int, default=9999)
    args = parser.parse_args()
    if args.permutations < 1:
        parser.error("--permutations must be positive")
    if not args.archive.is_file():
        args.archive.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=args.archive.parent) as temp:
            path = Path(temp) / "download.tar"
            with urlopen(URL, timeout=90) as src, path.open("wb") as dst:
                shutil.copyfileobj(src, dst)
            with tarfile.open(path) as archive:
                archive.getmembers()
            path.replace(args.archive)
    with threadpool_limits(limits=1):
        run(args.archive, args.out, args.permutations)


if __name__ == "__main__":
    main()
