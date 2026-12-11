"""Timed single-cell inputs: Droin et al. hepatocytes (GSE145197) and a synthetic stand-in.

Cell eligibility and the per-mouse 500-cell sample repeat
``slides_reproduction/validate_timed_hepatocytes.py`` (same QC, same seed 321,
same clock-panel eligibility), so the existing PCA benchmark and this one use
the same cells. Unlike that script, all genes are kept (as sparse counts) so
that seed-free gene selection is possible.
"""

from __future__ import annotations

from dataclasses import dataclass
import gzip
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE145nnn/GSE145197/suppl/GSE145197_RAW.tar"
TITLES = ["ZT00A", "ZT00B", "ZT00C", "ZT06A", "ZT06B", "ZT12A", "ZT12B", "ZT12C", "ZT18A", "ZT18B"]
SAMPLING_SEED = 321  # validate_timed_hepatocytes.py / pal_phase_contrast.SEED
REPO = Path(__file__).resolve().parents[2]


def clock_panel():
    """Slides' 18-name text panel minus kinases and RORB, as in the existing timed benchmark."""
    genes = (REPO / "slides_reproduction/slide_clock_genes.txt").read_text().split()
    return [g for g in genes if g not in {"CSNK1D", "CSNK1E", "RORB"}]


@dataclass
class TimedCells:
    counts: sparse.csr_matrix  # cells x genes, raw UMIs
    depth: np.ndarray  # whole-transcriptome UMI total per cell
    genes: np.ndarray  # upper-case symbols, Bmal1 -> ARNTL
    mouse: np.ndarray  # per cell
    mice: pd.DataFrame  # mouse, title, zt
    source: str

    def log_normalized(self, rows, columns):
        x = self.counts[rows][:, columns].toarray().astype(float)
        return np.log1p(1e4 * x / self.depth[rows, None])

    def gene_index(self, names):
        lookup = {g: i for i, g in enumerate(self.genes)}
        return np.array([lookup[g] for g in names if g in lookup], dtype=int)


def read_droin(path, *, cap=500, min_detected_fraction=0.01):
    panel = clock_panel()
    rng = np.random.default_rng(SAMPLING_SEED)
    blocks, depths, mice_rows, cell_mouse, gene_sets = [], [], [], [], []
    with tarfile.open(path) as archive:
        members = {Path(m.name).name: m for m in archive.getmembers() if m.isfile()}
        for i, title in enumerate(TITLES):
            gsm = f"GSM{4308343 + i}"
            name = f"{gsm}_UMI_tab_{title}.txt.gz"
            if name not in members:
                raise ValueError(f"missing {name} in archive")
            with gzip.open(archive.extractfile(members[name]), "rt") as handle:
                m = pd.read_csv(handle, sep="\t", index_col=0)
            symbols = m.index.astype(str).str.upper().to_numpy(copy=True)
            symbols[symbols == "BMAL1"] = "ARNTL"
            m.index = symbols
            m = m.groupby(level=0).sum()
            depth = m.sum()
            detected = (m > 0).sum()
            panel_sum = m.reindex(panel, fill_value=0).sum()
            qc = depth.between(1000, 10000) & (detected > 500)
            eligible = m.columns[qc & (panel_sum > 0)]
            pick = np.sort(rng.choice(len(eligible), size=min(len(eligible), cap), replace=False))
            chosen = eligible[pick]
            blocks.append(m[chosen])
            depths.append(depth[chosen].to_numpy(float))
            cell_mouse += [gsm] * len(chosen)
            mice_rows.append(dict(mouse=gsm, title=title, zt=int(title[2:4]), cells=len(chosen)))
            gene_sets.append(set(m.index))
    genes = sorted(set.union(*gene_sets))
    mats = [sparse.csr_matrix(b.reindex(genes, fill_value=0).to_numpy().T) for b in blocks]
    counts = sparse.vstack(mats).tocsr()
    keep = np.asarray((counts > 0).mean(axis=0)).ravel() >= min_detected_fraction
    keep |= np.isin(genes, panel)
    return TimedCells(counts[:, keep], np.concatenate(depths), np.array(genes)[keep],
                      np.array(cell_mouse), pd.DataFrame(mice_rows), f"GSE145197 ({path})")


def synthetic_peaks():
    """Peak ZT of each simulated clock gene (log-rate amplitude 1.0)."""
    panel = clock_panel()
    peaks = {g: h for g, h in zip(panel, np.linspace(0, 24, len(panel), endpoint=False))}
    for g, h in {"ARNTL": 23, "CLOCK": 22, "NPAS2": 23, "NFIL3": 22, "PER1": 12, "PER2": 14, "PER3": 10,
                 "CRY1": 18, "CRY2": 10, "NR1D1": 7, "NR1D2": 8, "DBP": 10, "RORA": 17}.items():
        peaks[g] = h
    return peaks


def synthetic_rhythmic_peaks(seed, n):
    """Peak ZT of the optional extra rhythmic genes RHY0..RHY{n-1} (log-rate amplitude 0.8)."""
    return np.random.default_rng(np.random.SeedSequence([seed, 55])).uniform(0, 24, n)


def synthetic(seed=7, cells_per_mouse=300, zts=(0, 0, 0, 6, 6, 12, 12, 12, 18, 18), *,
              n_noise=400, n_axis=150, desync_hours=2.0, clock_scale=1.0, n_rhythmic=0):
    """Poisson cells with a 24-h clock, a strong non-circadian axis (zonation-like) and noise genes.

    The axis is a continuous cell-state gradient unrelated to time, so seed-free
    screening can be checked for picking it up instead of the clock.
    """
    rng = np.random.default_rng(seed)
    panel = clock_panel()
    peaks = synthetic_peaks()
    genes = panel + [f"AXIS{i}" for i in range(n_axis)] + [f"NOISE{i}" for i in range(n_noise)]
    base = np.concatenate([rng.uniform(0.3, 1.5, len(panel)) * clock_scale,
                           rng.uniform(0.5, 3, n_axis), rng.uniform(0.2, 3, n_noise)])
    axis_load = rng.normal(0, 1.2, n_axis)
    if n_rhythmic:
        extra_peaks = synthetic_rhythmic_peaks(seed, n_rhythmic)
        extra_rng = np.random.default_rng(np.random.SeedSequence([seed, 56]))
        extra_base = extra_rng.uniform(0.5, 3, n_rhythmic)
        genes = genes + [f"RHY{i}" for i in range(n_rhythmic)]
    rows, mouse, depth, mice = [], [], [], []
    for i, zt in enumerate(zts):
        name = f"SIM{i:02d}"
        hours = zt + rng.normal(0, desync_hours, cells_per_mouse)
        axis = rng.uniform(-1, 1, cells_per_mouse)
        lib = rng.uniform(1500, 6000, cells_per_mouse)
        log_rate = np.log(base)[None, :].repeat(cells_per_mouse, 0)
        for j, g in enumerate(panel):
            log_rate[:, j] += 1.0 * np.cos(2 * np.pi * (hours - peaks[g]) / 24)
        log_rate[:, len(panel):len(panel) + n_axis] += np.outer(axis, axis_load)
        rate = np.exp(log_rate) * (lib / 5000)[:, None]
        block = rng.poisson(rate)
        if n_rhythmic:  # separate stream, so the default output is unchanged
            extra_rate = extra_base * np.exp(0.8 * np.cos(2 * np.pi * (hours[:, None] - extra_peaks[None, :]) / 24))
            block = np.hstack([block, extra_rng.poisson(extra_rate * (lib / 5000)[:, None])])
        rows.append(block)
        mouse += [name] * cells_per_mouse
        depth.append(lib)
        mice.append(dict(mouse=name, title=f"ZT{zt:02d}", zt=zt, cells=cells_per_mouse))
    counts = sparse.csr_matrix(np.vstack(rows))
    # Whole-transcriptome depth must exceed the modelled genes' counts.
    total = np.concatenate(depth) + np.asarray(counts.sum(axis=1)).ravel()
    return TimedCells(counts, total, np.array(genes), np.array(mouse), pd.DataFrame(mice),
                      f"synthetic(seed={seed}, desync_hours={desync_hours})")
