"""Search Census audit strata for combinations that reproduce the slide 14-16 cell counts.

For each release and cell type, enumerate every subset of (dataset, disease, assay, suspension,
primary) strata from audit_census.py and report the subset whose total is closest to the printed
count. With many strata, near-exact sums arise by chance (2^n subsets), so a close sum is not
evidence of identification unless it holds for all six cell types with few strata.

Run from slides_reproduction/:
    python validation_summary/census_strata_search.py
"""
import glob, itertools
from pathlib import Path
import pandas as pd

TARGETS = {"luminal adaptive secretory precursor cell of mammary gland": 34284,
           "luminal hormone-sensing cell of mammary gland": 24923, "lactocyte": 763,
           "progenitor cell of mammary luminal epithelium": 678,
           "basal-myoepithelial cell of mammary gland": 14493, "malignant cell": 134563}
OUT = Path(__file__).resolve().parent / "outputs/census_strata_search.tsv"
rows = []
for f in sorted(glob.glob("results/census_audit_releases*/*/strata.tsv")):
    s = pd.read_csv(f, sep="\t")
    for ct, target in TARGETS.items():
        g = s[s.cell_type == ct].reset_index(drop=True)
        row = dict(audit=Path(f).parent.parent.name, release=Path(f).parent.name, cell_type=ct,
                   slide_count=target, strata=len(g), census_total=int(g.cells.sum()) if len(g) else 0)
        if len(g):
            best = min((abs(int(g.cells[list(c)].sum()) - target), c)
                       for r in range(1, len(g) + 1) for c in itertools.combinations(range(len(g)), r))
            v = int(g.cells[list(best[1])].sum())
            row.update(best_subset_total=v, relative_error=abs(v - target) / target, subsets_searched=2 ** len(g) - 1,
                       best_subset="; ".join(f"{g.dataset_id[i]}|{g.disease[i]}|{g.assay[i]}|{g.suspension_type[i]}|"
                                             f"primary={g.is_primary_data[i]}|{g.cells[i]}" for i in best[1]))
        rows.append(row)
t = pd.DataFrame(rows)
OUT.parent.mkdir(parents=True, exist_ok=True)
t.to_csv(OUT, sep="\t", index=False)
print(t.drop(columns="best_subset").to_string(index=False))
