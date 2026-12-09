"""Audit Census metadata against the breast cell counts on deck slides 14–16."""
import argparse
from importlib.metadata import version
import json
from pathlib import Path

import pandas as pd

# Labels transcribed from the plot titles and legends, not inferred from counts.
TARGETS = {
    "luminal adaptive secretory precursor cell of mammary gland": (14, 34284),
    "luminal hormone-sensing cell of mammary gland": (14, 24923),
    "lactocyte": (15, 763),
    "progenitor cell of mammary luminal epithelium": (15, 678),
    "basal-myoepithelial cell of mammary gland": (16, 14493),
    "malignant cell": (16, 134563),
}
COLUMNS = [
    "dataset_id", "donor_id", "cell_type", "cell_type_ontology_term_id",
    "tissue", "tissue_general", "disease", "assay", "suspension_type",
    "is_primary_data",
]
UNKNOWN_DONOR = {"", "unknown", "na", "n/a", "nan", "none", "not available", "not applicable", "redacted"}


def summarize(frame, keys):
    return (
        frame.groupby(keys, observed=True, dropna=False)
        .agg(
            cells=("dataset_id", "size"),
            dataset_scoped_donors=("donor_key", "nunique"),
            cells_without_donor=("donor_key", lambda values: values.isna().sum()),
        )
        .reset_index()
    )


def audit_release(client, requested, output, tissues, include_non_primary):
    release = client.get_census_version_description(requested)["release_build"]
    # Query the six labels only. Disease and assay are reported independently
    # because the deck does not provide inclusion criteria for either field.
    tissue_values = ", ".join(json.dumps(value) for value in tissues)
    cell_values = ", ".join(json.dumps(value) for value in TARGETS)
    query = f"tissue_general in [{tissue_values}] and cell_type in [{cell_values}]"
    if not include_non_primary:
        query += " and is_primary_data == True"
    with client.open_soma(census_version=release) as census:
        cells = client.get_obs(census, "homo_sapiens", value_filter=query, column_names=COLUMNS)
        # Older releases (e.g. 2023-07-25) lack some columns such as dataset_version_id; read what exists.
        table = census["census_info"]["datasets"]
        wanted = ["dataset_id", "dataset_title", "collection_id", "dataset_version_id"]
        present = [name for name in wanted if name in table.schema.names]
        datasets = table.read(column_names=present).concat().to_pandas()
        for name in wanted:
            if name not in datasets:
                datasets[name] = pd.NA
    donor = cells["donor_id"].astype("string").str.strip()
    known = donor.notna() & ~donor.str.lower().isin(UNKNOWN_DONOR)
    cells["donor_key"] = (cells["dataset_id"].astype("string") + "/" + donor).where(known)

    targets = pd.DataFrame(
        [(label, slide, count) for label, (slide, count) in TARGETS.items()],
        columns=["cell_type", "slide", "deck_cells"],
    )
    totals = targets.merge(summarize(cells, ["cell_type"]), how="left", on="cell_type")
    for field in ("cells", "dataset_scoped_donors", "cells_without_donor"):
        totals[field] = totals[field].fillna(0).astype(int)
    totals["difference_from_deck"] = totals["cells"] - totals["deck_cells"]

    by_dataset = summarize(cells, ["cell_type", "dataset_id"])
    by_dataset = by_dataset.merge(datasets, on="dataset_id", how="left", validate="many_to_one")
    by_dataset = by_dataset.merge(targets, on="cell_type", validate="many_to_one")
    by_dataset["difference_from_deck"] = by_dataset["cells"] - by_dataset["deck_cells"]
    by_dataset["absolute_difference"] = by_dataset["difference_from_deck"].abs()
    by_dataset = by_dataset.sort_values(["slide", "cell_type", "absolute_difference", "dataset_id"])
    strata = summarize(cells, [
        "cell_type", "dataset_id", "cell_type_ontology_term_id", "tissue_general",
        "tissue", "disease", "assay", "suspension_type", "is_primary_data",
    ])
    directory = output / release
    directory.mkdir(parents=True, exist_ok=True)
    totals.to_csv(directory / "deck_counts.tsv", sep="\t", index=False)
    by_dataset.to_csv(directory / "dataset_counts.tsv", sep="\t", index=False)
    strata.to_csv(directory / "strata.tsv", sep="\t", index=False)
    info = {
        "requested_version": requested,
        "release_build": release,
        "client_version": version("cellxgene-census"),
        "organism": "homo_sapiens",
        "obs_filter": query,
        "observations": len(cells),
        "datasets": int(cells["dataset_id"].nunique()),
        "donor_unit": "(dataset_id, donor_id); reuse across datasets is unresolved",
        "unknown_donor_labels": sorted(UNKNOWN_DONOR),
    }
    (directory / "run_info.json").write_text(json.dumps(info, indent=2) + "\n")
    print(f"Census {release}: {len(cells):,} matching observations; wrote {directory}")
    print(totals[["cell_type", "deck_cells", "cells", "dataset_scoped_donors"]].to_string(index=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="append", help="Census build or alias. Repeat to compare builds.")
    parser.add_argument("--tissue", action="append", help="Exact tissue_general label. Repeat to include multiple labels.")
    parser.add_argument("--include-non-primary", action="store_true", help="Include secondary representations, which can duplicate cells.")
    parser.add_argument("--out", type=Path, default=Path("results/census_audit"))
    args = parser.parse_args()
    try:
        import cellxgene_census
    except ModuleNotFoundError as error:
        if error.name != "cellxgene_census":
            raise
        parser.exit(2, "Run the Census audit from this directory with: sh run_census.sh\n")

    for requested in args.version or ["stable"]:
        audit_release(
            cellxgene_census, requested, args.out,
            args.tissue or ["breast", "mammary gland"], args.include_non_primary,
        )


if __name__ == "__main__":
    main()
