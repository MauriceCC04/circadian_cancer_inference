"""Audit source overlap and panel eligibility before interpreting slides 20--25.

This is a validation diagnostic, separate from the original reconstruction.
No phase fitting, batch correction, cell-level tests, or biological p-values are
performed. A successful audit can report that the proposed contrast is not
identifiable after accounting for source. That is a finding, not a program error.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .cohort import (_as_bool, _read_table, load_frozen, sha256_file,
                     verify_frozen)
from .pipeline import (DEFAULT_CONFIG, POPULATIONS, configuration_hash,
                       implementation_fingerprint, load_config,
                       population_mask, validate_feature_availability, write_json)


GROUPS = ("normal", "malignant")


def _validate_observations(obs):
    required = {"cell_id", "dataset_id", "collection_id", "donor_key",
                "cell_type", "normal_pool", "raw_sum"}
    if required - set(obs):
        raise ValueError(f"Missing audit columns: {sorted(required - set(obs))}")
    if obs.cell_id.isna().any() or obs.cell_id.astype(str).duplicated().any():
        raise ValueError("Audit requires unique, nonmissing frozen cell identities")
    for field in ("dataset_id", "collection_id"):
        if obs[field].isna().any() or obs[field].astype(str).str.strip().eq("").any():
            raise ValueError(f"Missing source identifiers in {field}; cannot audit overlap")
    if obs.normal_pool.dtype != bool:
        raise ValueError("normal_pool must be a validated boolean")
    malignant = obs.cell_type.eq(POPULATIONS["malignant"]).to_numpy()
    normal = obs.normal_pool.to_numpy()
    if np.any(malignant & normal):
        raise ValueError("Malignant cells cannot also be in the healthy-normal pool")
    if not malignant.any() or not normal.any():
        raise ValueError("Both malignant and healthy-normal cells are required")
    depth = obs.raw_sum.to_numpy(float)
    if not np.isfinite(depth).all() or np.any(depth <= 0):
        raise ValueError("Whole-transcriptome raw_sum must be finite and positive")
    if obs.groupby("dataset_id", observed=True).collection_id.nunique().gt(1).any():
        raise ValueError("A frozen dataset maps to more than one collection")
    selected = obs.loc[malignant | normal].copy().reset_index(drop=True)
    for field in ("dataset_id", "collection_id"):
        selected[field] = selected[field].astype(str)
    selected["comparison_group"] = np.where(
        selected.cell_type.eq(POPULATIONS["malignant"]), "malignant", "normal")
    selected["known_donor"] = (selected.donor_key.notna()
                               & selected.donor_key.astype("string").str.strip().ne(""))
    return selected


def source_overlap(obs, source):
    """Exact design-identifiability check, without constructing a huge design.

    The malignancy indicator lies in the span of source intercepts iff every
    source is pure. At least one mixed source makes the coefficient algebraically
    identifiable, but does not remove other confounding or ensure replication.
    """
    cells = pd.crosstab(obs[source], obs.comparison_group).reindex(
        columns=list(GROUPS), fill_value=0)
    cells.columns = [f"{group}_cells" for group in GROUPS]
    known = obs.loc[obs.known_donor]
    donors = known.groupby([source, "comparison_group"], observed=True).donor_key.nunique()
    for group in GROUPS:
        if len(donors) and group in donors.index.get_level_values("comparison_group"):
            values = donors.xs(group, level="comparison_group")
            cells[f"{group}_donor_labels"] = values.reindex(cells.index, fill_value=0)
        else:
            cells[f"{group}_donor_labels"] = 0
    cells["both_groups_present"] = cells.normal_cells.gt(0) & cells.malignant_cells.gt(0)
    shared = cells.index[cells.both_groups_present].astype(str).tolist()
    total = cells.normal_cells + cells.malignant_cells
    # This is sum((condition - its source-specific mean)**2), not a test.
    residual_ss = float((cells.normal_cells * (cells.malignant_cells / total)).sum())
    identifiable = bool(shared)
    both_groups = bool(cells.normal_cells.sum() and cells.malignant_cells.sum())
    summary = {
        "source_field": source,
        "sources": len(cells),
        "normal_cells": int(cells.normal_cells.sum()),
        "malignant_cells": int(cells.malignant_cells.sum()),
        "normal_sources": int(cells.normal_cells.gt(0).sum()),
        "malignant_sources": int(cells.malignant_cells.gt(0).sum()),
        "shared_sources": len(shared), "shared_source_ids": shared,
        "normal_cells_in_shared_sources": int(cells.loc[shared, "normal_cells"].sum()),
        "malignant_cells_in_shared_sources": int(cells.loc[shared, "malignant_cells"].sum()),
        "condition_residual_sum_squares_after_source_intercepts": residual_ss,
        "malignancy_coefficient_identifiable_with_source_intercepts": identifiable,
        "source_intercept_plus_condition_design_rank": len(cells) + int(identifiable),
        "source_intercept_plus_condition_design_columns": len(cells) + 1,
        "status": ("some_within_source_contrast_available" if identifiable else
                   "complete_source_separation" if both_groups else "insufficient_comparison_groups"),
        "interpretation": (
            "At least one source has both groups. Cell identity, donor, assay, treatment, and sampling still require assessment."
            if identifiable else
            "Malignancy and source effects cannot be separately estimated with unrestricted source intercepts in this cohort. "
            "Batch correction, cell-count balancing, or more cells cannot supply the missing within-source comparison."
        ) if both_groups else "One or both comparison groups have no retained cells; this selection cannot support the contrast.",
    }
    return cells.reset_index(), summary


def describe_cohort(obs):
    selected = _validate_observations(obs)
    tables, overlap = {}, {}
    for source in ("dataset_id", "collection_id"):
        tables[source], overlap[source] = source_overlap(selected, source)
    known = selected.loc[selected.known_donor]
    donor_counts = known.groupby("donor_key", observed=True).agg(
        cells=("cell_id", "size"), datasets=("dataset_id", "nunique"),
        collections=("collection_id", "nunique"),
        groups=("comparison_group", "nunique"))
    if donor_counts.collections.gt(1).any():
        raise ValueError("A collection-scoped donor key occurs in multiple collections")
    donor_review = donor_counts.loc[donor_counts.datasets.gt(1)].reset_index()
    donor_review["review_reason"] = "same reported donor label spans datasets; inspect original sample/cell identities"
    covariates = [c for c in ("assay", "suspension_type", "tissue", "tissue_type", "disease") if c in selected]
    covariate_rows = []
    for name in covariates:
        for (group, value), block in selected.groupby(["comparison_group", name], dropna=False, observed=True):
            covariate_rows.append({"variable": name, "value": str(value),
                                   "comparison_group": group, "cells": len(block),
                                   "donor_labels": block.loc[block.known_donor, "donor_key"].nunique()})
    summary = {
        "input_cells": len(obs), "compared_cells": len(selected),
        "cells_outside_compared_groups": len(obs) - len(selected),
        "normal_cells": int(selected.comparison_group.eq("normal").sum()),
        "malignant_cells": int(selected.comparison_group.eq("malignant").sum()),
        "known_collection_scoped_donor_labels": len(donor_counts),
        "cells_without_known_donor": int((~selected.known_donor).sum()),
        "donor_labels_in_both_groups": int(donor_counts.groups.gt(1).sum()),
        "donor_labels_spanning_datasets": len(donor_review),
        "cells_in_donor_labels_spanning_datasets": int(donor_review.cells.sum()),
        "donor_identity_verified_by_this_audit": False,
        "repeated_cell_identity_resolved_by_this_audit": False,
        "donor_review_interpretation": "Cross-dataset donor labels flag source review; they do not establish duplicated cells.",
        "covariates_available": covariates,
        "covariates_unavailable": sorted(set(["assay", "suspension_type", "tissue", "tissue_type", "disease"]) - set(covariates)),
        "source_overlap": overlap,
        "independent_biological_replicates_are_not_cell_counts": True,
        "circadian_time_or_clock_function_validated": False,
    }
    return summary, tables, donor_review, pd.DataFrame(covariate_rows,
        columns=["variable", "value", "comparison_group", "cells", "donor_labels"])


def panel_eligibility(obs, counts, genes, cfg):
    """Record selection changes using raw nonzero detection, before fitting."""
    counts = np.asarray(counts)
    if counts.shape != (len(obs), len(genes)) or len(set(genes)) != len(genes):
        raise ValueError("Count axes disagree with observation/gene identities")
    if not np.isfinite(counts).all() or np.any(counts < 0):
        raise ValueError("Raw counts must be finite and nonnegative")
    eligibility, available = {}, {}
    for panel in ("core", "expanded"):
        intended = cfg[f"{panel}_panel"]
        available[panel] = [gene for gene in intended if gene in genes]
        if len(available[panel]) < 2:
            raise ValueError(f"Fewer than two available {panel} genes")
        columns = [genes.index(gene) for gene in available[panel]]
        eligibility[panel] = np.any(counts[:, columns] > 0, axis=1)
    eligibility["common_eligible"] = eligibility["core"] & eligibility["expanded"]
    eligibility["expanded_only"] = eligibility["expanded"] & ~eligibility["core"]
    eligibility["core_only"] = eligibility["core"] & ~eligibility["expanded"]
    eligibility["neither"] = ~eligibility["core"] & ~eligibility["expanded"]
    rows, source_rows, depth_rows = [], [], []
    for population in POPULATIONS:
        mask = population_mask(obs, population)
        if not mask.any():
            continue
        n = int(mask.sum())
        for label, keep in eligibility.items():
            rows.append({"population": population, "selection": label,
                         "input_cells": n, "selected_cells": int((mask & keep).sum()),
                         "fraction_selected": float((mask & keep).sum() / n)})
        for panel in ("core", "expanded"):
            for selected in (False, True):
                ix = mask & (eligibility[panel] == selected)
                depth = obs.loc[ix, "raw_sum"].to_numpy(float)
                depth_rows.append({"population": population, "panel": panel,
                    "selection": "retained" if selected else "excluded_zero_panel",
                    "cells": int(ix.sum()),
                    "raw_sum_q25": float(np.quantile(depth, .25)) if len(depth) else np.nan,
                    "raw_sum_median": float(np.median(depth)) if len(depth) else np.nan,
                    "raw_sum_q75": float(np.quantile(depth, .75)) if len(depth) else np.nan})
    # Avoid double-counting pooled normals and their component populations.
    for population in ("malignant", "epithelial_all"):
        mask = population_mask(obs, population)
        for source in ("dataset_id", "collection_id"):
            block = obs.loc[mask, [source]].copy()
            for label, keep in eligibility.items():
                block[label] = keep[mask].astype(int)
            for identity, group in block.groupby(source, sort=True, observed=True):
                source_rows.append({"population": population, "source_field": source,
                    "source_id": identity, "input_cells": len(group),
                    **{label + "_cells": int(group[label].sum()) for label in eligibility}})
    compared = _validate_observations(obs)
    compared_mask = population_mask(obs, "malignant") | population_mask(obs, "epithelial_all")
    post_filter_overlap = {}
    for selection in ("core", "expanded", "common_eligible"):
        retained = compared.loc[eligibility[selection][compared_mask]]
        post_filter_overlap[selection] = {
            source: source_overlap(retained, source)[1]
            for source in ("dataset_id", "collection_id")}
    return (pd.DataFrame(rows), pd.DataFrame(source_rows), pd.DataFrame(depth_rows),
            {"actual_panels": available,
             "unavailable_features": {panel: sorted(set(cfg[f"{panel}_panel"]) - set(genes))
                                      for panel in ("core", "expanded")},
             "selection_rule": "at least one nonzero raw count in the measured panel",
             "source_overlap_after_panel_eligibility": post_filter_overlap,
             "missing_feature_is_not_a_measured_zero": True,
             "selection_is_fixed_before_any_phase_or_outcome_is_computed": True})


def run(frozen, out, *, config_path=DEFAULT_CONFIG, metadata_only=False, allow_synthetic=False):
    frozen, out = Path(frozen), Path(out)
    if out.is_symlink() or (out.exists() and any(out.iterdir())):
        raise FileExistsError("Audit output must be a new or empty directory; preserve earlier evidence")
    if metadata_only:
        manifest = verify_frozen(frozen, allow_synthetic=allow_synthetic)
        obs = _read_table(frozen / "obs.tsv.gz")
        obs["normal_pool"] = _as_bool(obs["normal_pool"], "normal_pool")
        counts, genes, cfg = None, None, None
        provenance = {"freeze": manifest, "evidence_kind": manifest["evidence_kind"]}
        availability = None
    else:
        obs, counts, genes, provenance = load_frozen(frozen, allow_synthetic=allow_synthetic)
        cfg = load_config(config_path)
        availability = validate_feature_availability(cfg, genes, provenance)
    summary, tables, donors, covariates = describe_cohort(obs)
    out.mkdir(parents=True, exist_ok=True)
    summary.update({"status": "executed_cohort_audit", "evidence_kind": provenance["evidence_kind"],
        "metadata_only": metadata_only, "provenance": provenance,
        "configuration_sha256": configuration_hash(cfg) if cfg else None,
        "feature_availability": availability,
        "code_fingerprint": {**implementation_fingerprint(), "cohort_audit.py": sha256_file(__file__)},
        "counts_and_embedded_axes_verified": not metadata_only,
        "panel_eligibility_audited": not metadata_only,
        "original_presentation_cohort_recovered": False})
    for source, table in tables.items():
        table.to_csv(out / f"source_overlap_{source}.tsv", sep="\t", index=False)
    donors.to_csv(out / "donor_identity_review.tsv", sep="\t", index=False)
    covariates.to_csv(out / "source_covariate_counts.tsv", sep="\t", index=False)
    if counts is not None:
        populations, sources, depth, eligibility = panel_eligibility(obs, counts, genes, cfg)
        populations.to_csv(out / "panel_eligibility.tsv", sep="\t", index=False)
        sources.to_csv(out / "panel_eligibility_by_source.tsv", sep="\t", index=False)
        depth.to_csv(out / "panel_eligibility_library_depth.tsv", sep="\t", index=False)
        summary["panel_eligibility"] = eligibility
    summary["output_sha256"] = {path.name: sha256_file(path) for path in sorted(out.glob("*.tsv"))}
    write_json(out / "cohort_audit.json", summary)
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--metadata-only", action="store_true",
                        help="Verify frozen metadata and source overlap without loading expression")
    parser.add_argument("--allow-synthetic", action="store_true")
    args = parser.parse_args(argv)
    summary = run(args.frozen, args.out, config_path=args.config,
                  metadata_only=args.metadata_only, allow_synthetic=args.allow_synthetic)
    for field, result in summary["source_overlap"].items():
        print(f"{field}: {result['status']}; shared sources={result['shared_sources']}")


if __name__ == "__main__":
    main()
