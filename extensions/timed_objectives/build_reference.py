"""Clock-gene reference rhythms from an independent timed bulk liver series (Atger et al. 2015).

Input: atger_al_wt_FromPaper.txt from naef-lab/Circadian-zonation, commit
f580c28b5e928a0f4639b36b1e687e39c1a5c2e5, Datasets/Atger/ (wild type, ad libitum, exon signal,
log2 scale, ZT0-22 every 2 h, four series a-d; ZT0 = lights on, as in Droin et al.).

For every gene of the slides' clock panel (minus CSNK1D/E and RORB, as in the timed benchmark) fit
    y(t) = series intercept + a cos(2 pi t / 24) + b sin(2 pi t / 24)
and write a, b in natural-log units, peak time and partial R^2. No Droin data enter.
"""
import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
URL = ("https://raw.githubusercontent.com/naef-lab/Circadian-zonation/"
       "f580c28b5e928a0f4639b36b1e687e39c1a5c2e5/Datasets/Atger/atger_al_wt_FromPaper.txt")


def harmonic_reference(table, genes):
    cols = [c for c in table if re.fullmatch(r"Exon_WT_ZT\d+\.[a-d]", c)]
    times = np.array([int(c.split("ZT")[1].split(".")[0]) for c in cols])
    reps = np.array([c[-1] for c in cols])
    if len(cols) != 48 or set(times) != set(range(0, 24, 2)):
        raise ValueError("expected 12 two-hour time points in each of four WT exon series")
    symbols = table.Gene_Symbol.astype(str).str.upper().replace({"BMAL1": "ARNTL"})
    t = times * np.pi / 12
    rows = []
    for gene in genes:
        hit = table.loc[symbols == gene, cols]
        if len(hit) != 1:
            continue  # absent or ambiguous in the reference: not used
        y = hit.to_numpy(float).ravel() * np.log(2)
        for rep in np.unique(reps):
            y[reps == rep] -= y[reps == rep].mean()
        a, b = 2 * np.mean(y * np.cos(t)), 2 * np.mean(y * np.sin(t))
        fitted = a * np.cos(t) + b * np.sin(t)
        rows.append(dict(gene=gene, a_ln=a, b_ln=b, amplitude_ln=float(np.hypot(a, b)),
                         peak_zt=float((np.arctan2(b, a) * 12 / np.pi) % 24),
                         partial_r2=float(1 - np.sum((y - fitted)**2) / np.sum(y**2))))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    import sys
    sys.path.insert(0, str(HERE))
    from cells import clock_panel
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("table", type=Path, help=f"download from {URL}")
    ap.add_argument("--out", type=Path, default=HERE / "atger_clock_reference.tsv")
    args = ap.parse_args()
    table = pd.read_csv(args.table, sep="\t")
    harmonic_reference(table, clock_panel()).to_csv(args.out, sep="\t", index=False, float_format="%.6g")
    # Genome-wide table for the panel-size experiment: every uniquely named gene with partial R^2 >= 0.5.
    symbols = table.Gene_Symbol.astype(str).str.upper().replace({"BMAL1": "ARNTL"})
    unique = sorted(g for g, n in symbols.value_counts().items() if n == 1 and g != "NAN")
    wide = harmonic_reference(table, unique)
    wide = wide[wide.partial_r2 >= 0.5].sort_values(["partial_r2", "gene"], ascending=[False, True])
    wide.to_csv(args.out.with_name("atger_rhythmic_reference.tsv"), sep="\t", index=False, float_format="%.6g")
