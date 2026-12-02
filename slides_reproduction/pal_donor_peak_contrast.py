"""Donor uncertainty for the unsmoothed shared-cap kinase peak contrast.

Use the same donor multiplicities across references. For each reference, take
the median of estimable peak separations in each group and subtract malignant
from normal. Percentile intervals are conditional on the fitted phases and
peak estimates. Leave-one-out omits an identity everywhere it occurs.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from pal_phase_contrast import REFERENCES, ROOT, SEED, donor_resamples


def donor_tables(data):
    data = data.loc[data.k == 0].copy()
    references = list(REFERENCES.values())
    if set(data.reference) != set(references) or set(data.group) != {"normal", "malignant"}:
        raise ValueError("Expected both normal references and both groups at k=0.")
    if data[["donor", "status"]].isna().any().any():
        raise ValueError("Missing donor identity or fit status.")
    ok = data.status == "ok"
    if not data.loc[ok, "separation_24"].between(0, 12).all():
        raise ValueError("Estimable peak separations must be finite and in [0, 12].")
    data.loc[~ok, "separation_24"] = np.nan
    tables = []
    for group in ("normal", "malignant"):
        block = data.loc[data.group == group]
        if (block.groupby("donor").reference.nunique() != len(references)).any():
            raise ValueError(f"Missing reference row for a {group} donor.")
        table = block.pivot(index="donor", columns="reference", values="separation_24")
        table = table.reindex(columns=references).sort_index()
        if (table.count() < 2).any():
            raise ValueError(f"Need at least two estimable {group} donors per reference.")
        tables.append(table)
    return tables


def bootstrap_medians(table, counts):
    result = np.full((len(counts), len(table.columns)), np.nan)
    for col, ref in enumerate(table.columns):
        values = table[ref].dropna().sort_values()
        weights = counts[:, table.index.get_indexer(values.index)]
        cumulative = np.cumsum(weights, axis=1)
        total = cumulative[:, -1]
        valid = total > 0
        # A median averages the two middle order statistics for an even draw.
        left = (total[valid] - 1) // 2
        right = total[valid] // 2
        ends = cumulative[valid]
        x = values.to_numpy()
        result[valid, col] = (x[(ends <= left[:, None]).sum(axis=1)]
                              + x[(ends <= right[:, None]).sum(axis=1)]) / 2
    return result


def analyze(data, repetitions):
    if repetitions < 2:
        raise ValueError("Need at least two bootstrap replicates.")
    normal, malignant = donor_tables(data)
    weights = donor_resamples([normal.index.to_numpy(), malignant.index.to_numpy()], repetitions)
    boot = bootstrap_medians(normal, weights[0]) - bootstrap_medians(malignant, weights[1])
    observed = normal.median() - malignant.median()
    omissions = []
    for donor in normal.index.union(malignant.index):
        n = normal.drop(donor, errors="ignore")
        m = malignant.drop(donor, errors="ignore")
        for ref, delta in (n.median() - m.median()).items():
            omissions.append(dict(reference=ref, omitted_donor=donor,
                                  normal_donors=n[ref].count(), malignant_donors=m[ref].count(),
                                  contrast=delta, change=delta - observed[ref]))
    omissions = pd.DataFrame(omissions)
    rows = []
    for j, ref in enumerate(normal.columns):
        low, high = np.nanquantile(boot[:, j], [0.025, 0.975])
        loo = omissions.loc[omissions.reference == ref, "contrast"]
        rows.append(dict(reference=ref, normal_donors=normal[ref].count(),
                         malignant_donors=malignant[ref].count(), normal_median=normal[ref].median(),
                         malignant_median=malignant[ref].median(), contrast=observed[ref],
                         ci_low=low, ci_high=high, loo_min=loo.min(), loo_max=loo.max(),
                         valid_bootstraps=np.isfinite(boot[:, j]).sum(), repetitions=repetitions,
                         seed=SEED))
    return pd.DataFrame(rows), omissions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--donors", type=Path,
                        default=ROOT / "results/slide25_pal_shared_cap/donors.tsv")
    parser.add_argument("--out", type=Path, help="Defaults to donor_contrast beside input.")
    parser.add_argument("--repetitions", type=int, default=20000)
    args = parser.parse_args()
    data = pd.read_csv(args.donors, sep="\t", dtype={"donor": str})
    summary, omissions = analyze(data, args.repetitions)
    out = args.out or args.donors.parent / "donor_contrast"
    out.mkdir(parents=True, exist_ok=True)
    summary.to_csv(out / "summary.tsv", sep="\t", index=False)
    omissions.to_csv(out / "leave_one_out.tsv", sep="\t", index=False)
    print(summary.to_string(index=False))
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
