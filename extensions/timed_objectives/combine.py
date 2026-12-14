"""Concatenate summary_task*.tsv / per_mouse_task*.tsv from an array run."""
import sys
from pathlib import Path

import pandas as pd

out = Path(sys.argv[1])
for stem in ("summary", "per_mouse"):
    parts = sorted(out.glob(f"{stem}_task*.tsv"))
    if parts:
        pd.concat(pd.read_csv(p, sep="\t") for p in parts).to_csv(out / f"{stem}.tsv", sep="\t", index=False)
        print(f"{stem}.tsv from {len(parts)} tasks")
