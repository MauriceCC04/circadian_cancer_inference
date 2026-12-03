"""Rebuild the frozen independent panel from the pinned Atger WT ad-libitum table.

Run with the path to atger_al_wt_FromPaper.txt from naef-lab/Circadian-zonation,
commit f580c28b5e928a0f4639b36b1e687e39c1a5c2e5, Datasets/Atger/.
Use all 48 exon expression values on their supplied scale. Fit a 24h harmonic
with replicate-series intercepts. Rank by partial R-squared, require R² >= .25,
and take eight additional genes per six-hour peak bin. No Droin data enter.
"""
import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent


def select(table):
    cols = [c for c in table if re.fullmatch(r"Exon_WT_ZT\d+\.[a-d]", c)]
    times = np.array([int(c.split("ZT")[1].split(".")[0]) for c in cols])
    reps = np.array([c[-1] for c in cols])
    if len(cols) != 48 or len(set(zip(times, reps))) != 48 or set(times) != set(range(0, 24, 2)):
        raise ValueError("Expected 12 two-hour time points in each of four WT exon series.")
    y = table[cols].to_numpy(dtype=float)
    for rep in sorted(set(reps)):
        mask = reps == rep
        y[:, mask] -= y[:, mask].mean(axis=1, keepdims=True)
    t = times * np.pi / 12
    h = y @ np.column_stack((np.cos(t), np.sin(t))) / 24
    total = np.sum(y*y, axis=1)
    r2 = np.divide(24 * (h*h).sum(axis=1), total, out=np.zeros_like(total), where=total > 0)
    phase = (np.arctan2(h[:, 1], h[:, 0]) * 12 / np.pi) % 24
    out = pd.DataFrame(dict(gene=table.Gene_Symbol.str.upper().replace({"BMAL1":"ARNTL"}),
                            ensembl=table.Gene_Ensembl, partial_r2=r2, peak_zt=phase))
    excluded = set((ROOT / "slide_clock_genes.txt").read_text().split())
    out = out.loc[out.gene.notna() & ~out.gene.isin(excluded) & (out.partial_r2 >= .25)].copy()
    out["peak_bin_start"] = (out.peak_zt // 6).astype(int) * 6
    out = out.sort_values(["partial_r2", "gene", "ensembl"], ascending=[False, True, True]).drop_duplicates("gene")
    chosen = out.groupby("peak_bin_start", sort=True).head(8).sort_values(["peak_bin_start","partial_r2"], ascending=[True,False])
    if len(chosen) != 32:
        raise ValueError("Fewer than eight qualifying additions in at least one phase bin.")
    return chosen


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path)
    parser.add_argument("--out", type=Path, default=ROOT / "atger_liver_panel.tsv")
    args = parser.parse_args()
    select(pd.read_csv(args.table, sep="\t")).to_csv(args.out, sep="\t", index=False, float_format="%.9g")
