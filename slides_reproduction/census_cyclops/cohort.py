"""Recover, freeze and export the prespecified breast Census reconstruction.

No Census dependency is imported until a live read is requested. A cohort is
frozen only after actual observation IDs AND dataset-version provenance exist.
The original presentation cohort is never claimed to have been recovered.

load_frozen(directory) -> (obs DataFrame, raw X ndarray, genes list, metadata dict)
"""

from __future__ import annotations

import argparse
import hashlib
from importlib.metadata import PackageNotFoundError, version
import json
from pathlib import Path
import re
import shutil
import sys
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd


DEFAULT_SPEC = Path(__file__).with_name("census_cohort.json")
EVIDENCE_KINDS = {"biological", "synthetic_fixture"}
UNKNOWN_DONOR = {
    "", "unknown", "na", "n/a", "nan", "none", "null", "not available",
    "not applicable", "not reported", "not provided", "redacted", "pooled",
    "multiple", "multiple donors", "ambiguous",
}
OBS_REQUIRED = {
    "soma_joinid", "dataset_id", "donor_id", "cell_type", "tissue",
    "tissue_general", "disease", "assay", "is_primary_data", "raw_sum",
}
OBS_REQUESTED = [
    "soma_joinid", "observation_joinid", "dataset_id", "donor_id", "cell_type",
    "cell_type_ontology_term_id", "tissue", "tissue_ontology_term_id",
    "tissue_general", "tissue_general_ontology_term_id", "tissue_type",
    "disease", "disease_ontology_term_id", "assay", "assay_ontology_term_id",
    "is_primary_data", "suspension_type", "sex", "sex_ontology_term_id",
    "development_stage", "development_stage_ontology_term_id",
    "self_reported_ethnicity", "self_reported_ethnicity_ontology_term_id",
    "raw_sum", "nnz", "n_measured_vars", "raw_mean_nnz", "raw_variance_nnz",
]
DATASET_REQUIRED = {
    "dataset_id", "dataset_version_id", "collection_id", "dataset_soma_joinid",
}


class CohortError(ValueError):
    """An unsafe, incomplete, or inconsistent cohort must not proceed to fitting."""


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def canonical_hash(value: Any) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True, default=str) + "\n")
    temporary.replace(path)


def _write_table(path: Path, frame: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    compression = {"method": "gzip", "mtime": 0} if path.suffix == ".gz" else None
    frame.to_csv(path, sep="\t", index=False, na_rep="", compression=compression)


def _read_table(path: Path) -> pd.DataFrame:
    # Keep identifiers such as "NA" as literal strings. Donor knownness is
    # assessed explicitly below; a generic NA parser must not invent IDs.
    identifier_columns = {
        name: "string" for name in (
            "cell_id", "dataset_id", "dataset_version_id", "collection_id",
            "donor_id", "donor_key", "sample_key", "feature_id", "gene",
            "feature_name", "cell_type", "population", "disease", "assay",
        )
    }
    return pd.read_csv(path, sep="\t", keep_default_na=False, dtype=identifier_columns)


def _require_columns(frame: pd.DataFrame, fields: set[str], what: str) -> None:
    missing = fields.difference(frame.columns)
    if missing:
        raise CohortError(f"{what} missing required columns: {sorted(missing)}")


def _as_bool(values: pd.Series, field: str) -> pd.Series:
    if values.dtype == bool:
        return values
    converted = values.astype("string").str.lower().map(
        {"true": True, "false": False, "1": True, "0": False}
    )
    if converted.isna().any():
        raise CohortError(f"{field} contains unknown boolean values")
    return converted.astype(bool)


def _id_strings(values: pd.Series) -> pd.Series:
    return values.astype("string").fillna("").str.strip()


def split_multivalue(value: Any) -> tuple[str, ...]:
    """Census 2.4 disease values may be delimited by ' || '."""
    if value is None or pd.isna(value):
        return ()
    return tuple(token.strip() for token in str(value).split("||") if token.strip())


def read_spec(spec: str | Path | Mapping[str, Any] = DEFAULT_SPEC) -> dict:
    value = dict(spec) if isinstance(spec, Mapping) else json.loads(Path(spec).read_text())
    release = value.get("census_version", "")
    if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", release):
        raise CohortError("Use an explicit Census build date, never stable/latest aliases")
    if value.get("organism") != "homo_sapiens" or value.get("modality") != "census_data":
        raise CohortError("This reproduction is restricted to non-spatial human Census RNA")
    if value.get("measurement") != "RNA" or not value.get("primary_data_only"):
        raise CohortError("This reconstruction requires RNA and is_primary_data == True")
    if value.get("original_cohort_recovered") is not False:
        raise CohortError("The slide cohort is unresolved; do not declare it recovered")
    if value.get("count_matching_or_subsampling") is not False:
        raise CohortError("Cohort freezing must not match counts by subsampling")
    labels = value.get("cell_type_to_population", {})
    if len(labels) != 9 or len(set(labels.values())) != 9:
        raise CohortError("Expected the nine distinct slide labels; pooled all is derived")
    if value.get("malignant_label") not in labels:
        raise CohortError("Missing malignant label")
    if value.get("normal_disease_policy") != "exact_token_set_only":
        raise CohortError("Healthy-normal selection must explicitly handle disease multivalues")
    assay = value.get("assay_policy", {})
    if assay.get("kind") != "explicit_umi_label_families" or not assay.get("allowed_prefixes"):
        raise CohortError("Raw count normalization requires a declared UMI assay guard")
    if not set(assay["allowed_prefixes"]).issubset({"10x 3'", "10x 5'"}):
        raise CohortError("This raw-CP10K workflow supports only the documented 10x 3'/5' UMI assay families")
    if not value.get("tissue_labels") or set(value.get("tissue_filter_fields", [])) != {
        "tissue", "tissue_general"
    }:
        raise CohortError("Expected explicit breast/mammary labels over tissue and tissue_general")
    return value


def metadata_query(spec: Mapping[str, Any]) -> str:
    spec = read_spec(spec)
    labels = json.dumps(list(spec["cell_type_to_population"]), ensure_ascii=False)
    tissues = json.dumps(spec["tissue_labels"], ensure_ascii=False)
    return (
        f"(tissue_general in {tissues} or tissue in {tissues}) "
        f"and cell_type in {labels} and is_primary_data == True"
    )


def _normalize_datasets(datasets: pd.DataFrame) -> pd.DataFrame:
    datasets = datasets.copy()
    if "soma_joinid" in datasets and "dataset_soma_joinid" not in datasets:
        datasets = datasets.rename(columns={"soma_joinid": "dataset_soma_joinid"})
    _require_columns(datasets, DATASET_REQUIRED, "Dataset provenance")
    for column in ("dataset_id", "dataset_version_id", "collection_id"):
        datasets[column] = _id_strings(datasets[column])
        if datasets[column].str.lower().isin(UNKNOWN_DONOR).any():
            raise CohortError(f"Dataset provenance has missing {column}")
    if datasets.dataset_id.duplicated().any():
        raise CohortError("Dataset IDs are not unique in source provenance")
    ids = pd.to_numeric(datasets.dataset_soma_joinid, errors="raise")
    if (ids < 0).any() or (ids != np.floor(ids)).any() or ids.duplicated().any():
        raise CohortError("Invalid or duplicated dataset soma_joinid")
    datasets["dataset_soma_joinid"] = ids.astype(np.int64)
    return datasets.sort_values("dataset_id", kind="stable").reset_index(drop=True)


def _validate_obs(obs: pd.DataFrame, datasets: pd.DataFrame) -> pd.DataFrame:
    obs = obs.copy()
    _require_columns(obs, OBS_REQUIRED, "Cell metadata")
    ids = pd.to_numeric(obs.soma_joinid, errors="raise")
    if (ids < 0).any() or (ids != np.floor(ids)).any() or ids.duplicated().any():
        raise CohortError("Invalid or duplicated observation soma_joinid")
    obs["soma_joinid"] = ids.astype(np.int64)
    obs["dataset_id"] = _id_strings(obs.dataset_id)
    unknown = set(obs.dataset_id).difference(datasets.dataset_id)
    if unknown:
        raise CohortError(f"Observations lack dataset-version provenance: {sorted(unknown)}")
    obs["raw_sum"] = pd.to_numeric(obs.raw_sum, errors="raise")
    if not np.isfinite(obs.raw_sum.to_numpy(dtype=float)).all() or (obs.raw_sum < 0).any():
        raise CohortError("Whole-transcriptome raw_sum must be finite and nonnegative")
    obs["is_primary_data"] = _as_bool(obs.is_primary_data, "is_primary_data")
    return obs.sort_values("soma_joinid", kind="stable").reset_index(drop=True)


def write_metadata_bundle(
    obs: pd.DataFrame,
    datasets: pd.DataFrame,
    out: str | Path,
    spec: str | Path | Mapping[str, Any] = DEFAULT_SPEC,
    *,
    evidence_kind: str,
    release_description: Mapping[str, Any] | None = None,
    read_details: Mapping[str, Any] | None = None,
) -> dict:
    """Persist actual obs, not only summaries. Tests must use synthetic_fixture."""
    spec = read_spec(spec)
    if evidence_kind not in EVIDENCE_KINDS:
        raise CohortError(f"Unknown evidence_kind {evidence_kind!r}")
    out = Path(out)
    if (out / "metadata.json").exists():
        raise FileExistsError(f"Completed metadata bundle already exists: {out}")
    datasets = _normalize_datasets(datasets)
    obs = _validate_obs(obs, datasets)
    if not len(obs):
        raise CohortError("No observations recovered; an empty table cannot be frozen")
    datasets = datasets[datasets.dataset_id.isin(obs.dataset_id)].copy()
    out.mkdir(parents=True, exist_ok=True)
    _write_table(out / "observations.tsv.gz", obs)
    _write_table(out / "datasets.tsv", datasets)
    _write_json(out / "spec.json", spec)
    files = ["observations.tsv.gz", "datasets.tsv", "spec.json"]
    info = {
        "format_version": 1,
        "status": "metadata_recovered_not_frozen",
        "evidence_kind": evidence_kind,
        "release_build": spec["census_version"],
        "release_description": dict(release_description or {}),
        "original_cohort_recovered": False,
        "specification_sha256": canonical_hash(spec),
        "obs_query": metadata_query(spec),
        "observations": len(obs),
        "datasets": len(datasets),
        "files": {name: sha256_file(out / name) for name in files},
        "read_details": dict(read_details or {}),
    }
    _write_json(out / "metadata.json", info)
    return info


def _client():
    try:
        import cellxgene_census
    except ModuleNotFoundError as error:
        raise CohortError(
            "Census dependencies unavailable. Install requirements-census.txt in a "
            "Python >=3.11 environment; this is a technical dependency failure, "
            "not irrecoverable biological data."
        ) from error
    return cellxgene_census


def _package_versions() -> dict[str, str]:
    versions = {}
    for package in ("cellxgene-census", "tiledbsoma", "anndata", "pyarrow", "numpy", "pandas"):
        try:
            versions[package] = version(package)
        except PackageNotFoundError:
            versions[package] = "not_installed"
    return versions


def recover_metadata(
    out: str | Path,
    spec: str | Path | Mapping[str, Any] = DEFAULT_SPEC,
    *,
    client=None,
) -> dict:
    """Live metadata recovery, with fixed release and every queried observation saved."""
    spec = read_spec(spec)
    out = Path(out)
    if (out / "metadata.json").exists():
        raise FileExistsError(f"Completed metadata bundle already exists: {out}")
    out.mkdir(parents=True, exist_ok=True)
    try:
        client = client or _client()
        description = client.get_census_version_description(spec["census_version"])
        if description.get("release_build") != spec["census_version"]:
            raise CohortError("Resolved Census release differs from the requested pinned build")
        with client.open_soma(census_version=spec["census_version"]) as census:
            experiment = census[spec["modality"]][spec["organism"]]
            available = set(experiment.obs.schema.names)
            if not OBS_REQUIRED.issubset(available):
                raise CohortError(f"Census schema lacks required obs fields: {sorted(OBS_REQUIRED - available)}")
            columns = [field for field in OBS_REQUESTED if field in available]
            obs = client.get_obs(
                census, spec["organism"], value_filter=metadata_query(spec), column_names=columns
            )
            datasets = census["census_info"]["datasets"].read().concat().to_pandas()
        return write_metadata_bundle(
            obs, datasets, out, spec, evidence_kind="biological",
            release_description=description,
            read_details={
                "package_versions": _package_versions(),
                "obs_columns_fetched": columns,
                "optional_columns_unavailable": sorted(set(OBS_REQUESTED) - available),
                "implementation_sha256": sha256_file(__file__),
            },
        )
    except Exception as error:
        _write_json(out / "metadata_attempt.json", {
            "status": "blocked_metadata_recovery",
            "evidence_kind": "no_biological_execution",
            "release_build": spec["census_version"],
            "exception_type": type(error).__name__,
            "message": str(error)[:2000],
            "interpretation": "Technical/read/schema failure; no cohort membership is frozen",
        })
        raise


def select_cohort(obs: pd.DataFrame, datasets: pd.DataFrame, spec: Mapping[str, Any]):
    """Apply declared inclusion rules and derive identities; no count matching."""
    spec = read_spec(spec)
    datasets = _normalize_datasets(datasets)
    obs = _validate_obs(obs, datasets)
    # Always derive dataset provenance from the independent datasets table.
    for column in ("collection_id", "dataset_version_id", "dataset_soma_joinid"):
        if column in obs:
            obs = obs.drop(columns=column)
    obs = obs.merge(
        datasets[["dataset_id", "dataset_version_id", "collection_id", "dataset_soma_joinid"]],
        on="dataset_id", how="left", validate="many_to_one", sort=False,
    )
    obs["cell_id"] = spec["census_version"] + ":" + obs.soma_joinid.astype(str)
    obs["population"] = obs.cell_type.map(spec["cell_type_to_population"]).fillna("")
    disease_tokens = obs.disease.map(split_multivalue)
    disease_sets = disease_tokens.map(lambda values: {value.casefold() for value in values})
    healthy = {label.casefold() for label in spec["healthy_disease_labels"]}
    # A multi-disease row containing 'normal' AND a disease is not a healthy control.
    obs["healthy_normal_disease"] = disease_sets.map(lambda values: bool(values) and values == healthy)
    obs["disease_multivalued"] = disease_tokens.map(len) > 1
    malignant = obs.cell_type.eq(spec["malignant_label"])
    obs["malignant_annotation_disease_conflict"] = malignant & obs.healthy_normal_disease
    obs["normal_pool"] = ~malignant & obs.healthy_normal_disease & obs.population.ne("")
    obs["comparison_group"] = np.where(malignant, "malignant", np.where(obs.normal_pool, "normal", "excluded"))

    donors = _id_strings(obs.donor_id)
    obs["donor_known"] = ~donors.str.casefold().isin(UNKNOWN_DONOR)
    obs["donor_key"] = (obs.collection_id.astype(str) + "::" + donors).where(obs.donor_known, "")
    obs["donor_identity_scope"] = "collection_id_and_reported_donor_id"
    # A label is known, but independent biological identity is not verified by Census.
    obs["donor_identity_verified"] = False
    known = obs.loc[obs.donor_known]
    cross = known.groupby("donor_key", observed=True).dataset_id.nunique()
    obs["donor_cross_dataset_ambiguity"] = obs.donor_key.map(cross).fillna(0).gt(1)
    obs["sample_key"] = ""
    obs["sample_identity_verified"] = False

    prefixes = tuple(spec["assay_policy"]["allowed_prefixes"])
    obs["umi_assay_accepted"] = obs.assay.astype(str).str.startswith(prefixes)
    tissue = obs.tissue.isin(spec["tissue_labels"]) | obs.tissue_general.isin(spec["tissue_labels"])
    reason = pd.Series("", index=obs.index, dtype="string")
    rules = [
        (~obs.is_primary_data, "not_primary_data"),
        (~tissue, "outside_prespecified_tissue_labels"),
        (obs.population.eq(""), "outside_prespecified_cell_labels"),
        (~malignant & ~obs.healthy_normal_disease, "nonmalignant_cell_not_healthy_normal_disease"),
        (~obs.umi_assay_accepted, "assay_outside_declared_umi_families"),
        (obs.raw_sum.le(0), "nonpositive_whole_transcriptome_raw_sum"),
    ]
    for mask, label in rules:
        selected = mask & reason.eq("")
        reason.loc[selected] = label
    obs["exclusion_reason"] = reason
    included = obs.loc[reason.eq("")].copy().sort_values("soma_joinid", kind="stable")
    excluded = obs.loc[reason.ne("")].copy().sort_values("soma_joinid", kind="stable")
    return included.reset_index(drop=True), excluded.reset_index(drop=True)


def _verify_files(directory: Path, hashes: Mapping[str, str]) -> None:
    for name, expected in hashes.items():
        path = directory / name
        if not path.is_file() or sha256_file(path) != expected:
            raise CohortError(f"Missing or altered frozen file: {path}")


def _membership_digest(obs: pd.DataFrame) -> str:
    fields = ["cell_id", "dataset_id", "dataset_version_id", "collection_id", "population"]
    # Stream rows instead of allocating millions of dictionaries for an atlas.
    digest = hashlib.sha256()
    digest.update(json.dumps(fields, separators=(",", ":")).encode("utf-8"))
    for row in obs[fields].astype(str).itertuples(index=False, name=None):
        digest.update(b"\n")
        digest.update(json.dumps(row, ensure_ascii=False, separators=(",", ":")).encode("utf-8"))
    return digest.hexdigest()


def freeze_cohort(
    metadata: str | Path,
    spec: str | Path | Mapping[str, Any],
    out: str | Path,
) -> dict:
    """Freeze membership only after a complete, hash-verified metadata recovery."""
    metadata, out = Path(metadata), Path(out)
    spec = read_spec(spec)
    if (out / "freeze.json").exists():
        raise FileExistsError(f"Cohort is already frozen: {out}; use a new directory")
    if not (metadata / "metadata.json").is_file():
        raise CohortError("A completed metadata bundle with actual observations is required")
    recovered = json.loads((metadata / "metadata.json").read_text())
    if recovered.get("status") != "metadata_recovered_not_frozen":
        raise CohortError("Metadata recovery did not complete")
    if recovered.get("evidence_kind") not in EVIDENCE_KINDS:
        raise CohortError("Missing explicit biological versus synthetic provenance")
    _verify_files(metadata, recovered["files"])
    if recovered["specification_sha256"] != canonical_hash(spec):
        raise CohortError("Freeze specification differs from metadata recovery specification")
    if recovered["release_build"] != spec["census_version"]:
        raise CohortError("Metadata release differs from freeze specification")
    datasets = _normalize_datasets(_read_table(metadata / "datasets.tsv"))
    included, excluded = select_cohort(_read_table(metadata / "observations.tsv.gz"), datasets, spec)
    if not len(included) or not {"normal", "malignant"}.issubset(set(included.comparison_group)):
        raise CohortError("The frozen reconstruction requires both malignant and healthy-normal cells")
    sources = datasets.loc[datasets.dataset_id.isin(included.dataset_id)].copy()
    out.mkdir(parents=True, exist_ok=True)
    _write_table(out / "obs.tsv.gz", included)
    _write_table(out / "source_datasets.tsv", sources)
    _write_table(out / "excluded_observations.tsv.gz", excluded)
    _write_json(out / "cohort_spec.json", spec)
    counts = included.groupby(["population", "dataset_id", "collection_id"], observed=True).agg(
        cells=("cell_id", "size"),
        cells_without_donor=("donor_known", lambda x: int((~x).sum())),
    ).reset_index()
    _write_table(out / "cohort_counts.tsv", counts)
    files = ["obs.tsv.gz", "source_datasets.tsv", "excluded_observations.tsv.gz", "cohort_spec.json", "cohort_counts.tsv"]
    info = {
        "format_version": 1,
        "status": "membership_frozen",
        "membership_frozen": True,
        "expression_export_complete": False,
        "evidence_kind": recovered["evidence_kind"],
        "original_cohort_recovered": False,
        "reconstruction_status": spec["reconstruction_status"],
        "release_build": spec["census_version"],
        "obs_query": recovered["obs_query"],
        "specification_sha256": canonical_hash(spec),
        "membership_sha256": _membership_digest(included),
        "observations": len(included),
        "recovered_observations": recovered["observations"],
        "excluded_observations": len(excluded),
        "excluded_by_reason": excluded.exclusion_reason.value_counts().to_dict(),
        "population_counts": included.population.value_counts().to_dict(),
        "normal_pool_count": int(included.normal_pool.sum()),
        "missing_populations": sorted(set(spec["cell_type_to_population"].values()) - set(included.population)),
        "datasets": len(sources),
        "collections": int(included.collection_id.nunique()),
        "known_collection_scoped_donor_labels": int(included.loc[included.donor_known, "donor_key"].nunique()),
        "cells_without_known_donor": int((~included.donor_known).sum()),
        "cells_with_cross_dataset_donor_ambiguity": int(included.donor_cross_dataset_ambiguity.sum()),
        "malignant_normal_disease_conflicts": int(included.malignant_annotation_disease_conflict.sum()),
        "sample_identity": "unknown; dataset IDs are not sample IDs",
        "source_hashes": {**recovered["files"], "metadata.json": sha256_file(metadata / "metadata.json")},
        "source_recovery_details": recovered.get("read_details", {}),
        "files": {name: sha256_file(out / name) for name in files},
        "assumptions": [
            "Cell-type malignant annotation defines the malignant group; collection time is unknown",
            "Only exact healthy disease token-set normal defines healthy normal comparison cells",
            "UMI assay restriction and exact tissue labels are reconstructed choices, not original methods",
            "Collection-scoped donor labels may not resolve cross-dataset identity; sample identity unknown",
            "No cell-count matching, subsampling, ontology-descendant expansion or phase-based selection",
        ],
    }
    _write_json(out / "freeze.json", info)
    return info


def verify_frozen(directory: str | Path, *, allow_synthetic: bool = False) -> dict:
    directory = Path(directory)
    path = directory / "freeze.json"
    if not path.is_file():
        raise CohortError("No completed freeze.json; model fitting is prohibited")
    info = json.loads(path.read_text())
    if info.get("status") != "membership_frozen" or info.get("membership_frozen") is not True:
        raise CohortError("Membership has not been frozen")
    if info.get("evidence_kind") != "biological" and not (
        allow_synthetic and info.get("evidence_kind") == "synthetic_fixture"
    ):
        raise CohortError("Synthetic fixture cannot be loaded as biological evidence")
    _verify_files(directory, info["files"])
    obs = _read_table(directory / "obs.tsv.gz")
    if len(obs) != info["observations"] or _membership_digest(obs) != info["membership_sha256"]:
        raise CohortError("Frozen membership/order does not match manifest")
    spec = read_spec(directory / "cohort_spec.json")
    if canonical_hash(spec) != info["specification_sha256"]:
        raise CohortError("Frozen specification does not match manifest")
    return info


def resolve_features(
    var: pd.DataFrame,
    genes: Sequence[str],
    overrides: Mapping[str, str] | None = None,
    *,
    missing_policy: str = "error",
) -> pd.DataFrame:
    """Map symbols to unique Ensembl IDs; never silently sum colliding symbols."""
    _require_columns(var, {"soma_joinid", "feature_id", "feature_name"}, "Census features")
    if len(genes) != len(set(genes)) or not genes:
        raise CohortError("Requested gene symbols must be a nonempty ordered unique list")
    if missing_policy not in {"error", "drop-features"}:
        raise CohortError("Unknown missing-measurement policy")
    if var.feature_id.duplicated().any() or var.soma_joinid.duplicated().any():
        raise CohortError("Feature IDs or feature joinids are duplicated")
    overrides = dict(overrides or {})
    unknown_overrides = set(overrides) - set(genes)
    if unknown_overrides:
        raise CohortError(f"Feature overrides not requested: {sorted(unknown_overrides)}")
    rows = []
    for position, symbol in enumerate(genes):
        candidates = var.loc[var.feature_name.eq(symbol)]
        if symbol in overrides:
            candidates = var.loc[var.feature_id.eq(overrides[symbol])]
        if len(candidates) > 1:
            raise CohortError(
                f"Ambiguous symbol {symbol}: {candidates.feature_id.tolist()}; "
                "supply an independently justified symbol-to-feature_id override"
            )
        if not len(candidates):
            if symbol in overrides or missing_policy == "error":
                raise CohortError(f"Requested feature unavailable: {symbol}, override={overrides.get(symbol)}")
            rows.append({"requested_position": position, "gene": symbol, "feature_id": "", "feature_soma_joinid": -1, "mapping_status": "absent_feature_dropped"})
            continue
        match = candidates.iloc[0]
        rows.append({
            "requested_position": position, "gene": symbol,
            "feature_id": str(match.feature_id), "feature_soma_joinid": int(match.soma_joinid),
            "feature_length": int(match.feature_length) if "feature_length" in match and pd.notna(match.feature_length) else None,
            "mapping_status": "mapped_explicit_override" if symbol in overrides else "mapped_unique_symbol",
        })
    return pd.DataFrame(rows)


def presence_table(
    sources: pd.DataFrame,
    mapping: pd.DataFrame,
    sparse_entries: pd.DataFrame,
) -> pd.DataFrame:
    """Decode presence by soma_joinid, never positional dataframe row number."""
    sources = _normalize_datasets(sources)
    mapped = mapping.loc[mapping.feature_soma_joinid.ge(0)]
    _require_columns(sparse_entries, {"soma_dim_0", "soma_dim_1", "soma_data"}, "Presence array")
    pairs = {
        (int(row.soma_dim_0), int(row.soma_dim_1))
        for row in sparse_entries.itertuples() if bool(row.soma_data)
    }
    rows = []
    for source in sources.itertuples():
        for feature in mapped.itertuples():
            present = (int(source.dataset_soma_joinid), int(feature.feature_soma_joinid)) in pairs
            rows.append({
                "dataset_id": source.dataset_id,
                "dataset_soma_joinid": int(source.dataset_soma_joinid),
                "gene": feature.gene, "feature_id": feature.feature_id,
                "feature_soma_joinid": int(feature.feature_soma_joinid),
                "present_in_source": present,
                "status": "available_in_source" if present else "absent_or_unavailable_in_source",
            })
    return pd.DataFrame(rows)


def _aligned_chunk(adata, obs_ids: np.ndarray, feature_ids: Sequence[str]) -> np.ndarray:
    _require_columns(adata.obs, {"soma_joinid"}, "Returned expression obs")
    _require_columns(adata.var, {"feature_id"}, "Returned expression var")
    got_obs = pd.Index(adata.obs.soma_joinid.to_numpy(dtype=np.int64))
    got_var = pd.Index(adata.var.feature_id.astype(str))
    if got_obs.has_duplicates or got_var.has_duplicates:
        raise CohortError("Expression query returned duplicated axes")
    rows, cols = got_obs.get_indexer(obs_ids), got_var.get_indexer(feature_ids)
    if len(got_obs) != len(obs_ids) or len(got_var) != len(feature_ids) or (rows < 0).any() or (cols < 0).any():
        raise CohortError("Expression query did not return exactly the frozen rows and mapped features")
    raw = adata.X[rows, :][:, cols]
    return np.asarray(raw.toarray() if hasattr(raw, "toarray") else raw, dtype=np.float32)


def _validate_count_array(X: np.ndarray, obs: pd.DataFrame, genes: Sequence[str]) -> None:
    if X.shape != (len(obs), len(genes)) or X.ndim != 2:
        raise CohortError("Exported raw-count matrix dimensions do not match frozen axes")
    if not np.isfinite(X).all() or np.any(X < 0):
        raise CohortError("Raw counts must be finite and nonnegative")
    total = obs.raw_sum.to_numpy(dtype=float)
    if not np.isfinite(total).all() or np.any(total <= 0):
        raise CohortError("Positive whole-transcriptome raw_sum is required; panel sums are not substitutes")
    if np.any(X.sum(axis=1, dtype=np.float64) > total * (1 + 1e-5) + 1e-4):
        raise CohortError("Panel count sum exceeds whole-transcriptome raw_sum; axes or normalization are wrong")


def write_expression_bundle(
    frozen: str | Path,
    X: np.ndarray,
    genes: Sequence[str],
    mapping: pd.DataFrame,
    presence: pd.DataFrame,
    *,
    requested_genes: Sequence[str],
    missing_policy: str,
    allow_synthetic: bool = False,
    export_details: Mapping[str, Any] | None = None,
) -> dict:
    """Write verified raw matrix and axis identities; helper also supports explicit fixtures."""
    frozen = Path(frozen)
    info = verify_frozen(frozen, allow_synthetic=allow_synthetic)
    if (frozen / "export.json").exists():
        raise FileExistsError("Expression export already completed; use a new frozen directory")
    obs = _read_table(frozen / "obs.tsv.gz")
    genes = list(genes)
    X = np.asarray(X, dtype=np.float32)
    if len(set(genes)) != len(genes) or not genes:
        raise CohortError("Expression export needs unique, nonempty genes")
    _validate_count_array(X, obs, genes)
    ordered = mapping.set_index("gene").loc[genes]
    if ordered.feature_id.astype(str).str.len().eq(0).any():
        raise CohortError("Exported gene lacks a mapped feature ID")
    for gene in genes:
        rows = presence.loc[presence.gene.eq(gene)]
        if set(rows.dataset_id) != set(obs.dataset_id) or not _as_bool(rows.present_in_source, "present_in_source").all():
            raise CohortError(f"Exported gene {gene} is absent/unavailable in a source dataset")
    np.savez_compressed(
        frozen / "counts.npz", X=X,
        cell_id=obs.cell_id.astype(str).to_numpy(dtype=str),
        feature_id=ordered.feature_id.astype(str).to_numpy(dtype=str),
        genes=np.asarray(genes, dtype=str),
    )
    _write_json(frozen / "genes.json", genes)
    _write_table(frozen / "feature_mapping.tsv", mapping)
    _write_table(frozen / "gene_presence.tsv", presence)
    names = ["counts.npz", "genes.json", "feature_mapping.tsv", "gene_presence.tsv"]
    manifest = {
        "format_version": 1,
        "status": "expression_export_complete",
        "evidence_kind": info["evidence_kind"],
        "original_cohort_recovered": False,
        "release_build": info["release_build"],
        "membership_sha256": info["membership_sha256"],
        "freeze_manifest_sha256": sha256_file(frozen / "freeze.json"),
        "observations": len(obs), "genes": genes,
        "requested_genes": list(requested_genes),
        "dropped_genes": [gene for gene in requested_genes if gene not in genes],
        "missing_measurement_policy": missing_policy,
        "matrix_layer": "raw",
        "normalization_denominator": "obs.raw_sum from all Census RNA features, not selected panel counts",
        "absence_semantics": "False presence conservatively means absent/unavailable, including source-wide zero features; never equated to an observed zero",
        "files": {name: sha256_file(frozen / name) for name in names},
        "export_details": dict(export_details or {}),
    }
    _write_json(frozen / "export.json", manifest)
    return manifest


def export_counts(
    frozen: str | Path,
    genes: Sequence[str],
    *,
    missing_policy: str = "error",
    feature_overrides: Mapping[str, str] | None = None,
    chunk_size: int = 50000,
    out: str | Path | None = None,
    client=None,
) -> dict:
    """Export live raw counts by frozen joinids; no independent re-selection of cells."""
    frozen = Path(frozen)
    info = verify_frozen(frozen)
    if out is not None and Path(out).resolve() != frozen.resolve():
        destination = Path(out)
        if (destination / "freeze.json").exists():
            raise FileExistsError(f"Destination already contains a frozen cohort: {destination}")
        destination.mkdir(parents=True, exist_ok=True)
        for name in [*info["files"], "freeze.json"]:
            shutil.copy2(frozen / name, destination / name)
        frozen = destination
    if (frozen / "export.json").exists():
        raise FileExistsError("Expression export already complete")
    if chunk_size < 1:
        raise CohortError("chunk_size must be positive")
    if missing_policy not in {"error", "drop-features"}:
        raise CohortError("Unknown missing-measurement policy")
    obs = _read_table(frozen / "obs.tsv.gz")
    sources = _normalize_datasets(_read_table(frozen / "source_datasets.tsv"))
    spec = read_spec(frozen / "cohort_spec.json")
    try:
        client = client or _client()
        with client.open_soma(census_version=info["release_build"]) as census:
            # Confirm dataset versions still match the immutable frozen identifiers.
            current = _normalize_datasets(census["census_info"]["datasets"].read().concat().to_pandas())
            frozen_versions = sources.set_index("dataset_id").dataset_version_id
            current_versions = current.set_index("dataset_id").dataset_version_id.reindex(frozen_versions.index)
            if not frozen_versions.equals(current_versions):
                raise CohortError("Census dataset versions differ from frozen provenance")
            experiment = census[spec["modality"]][spec["organism"]]
            feature_filter = f"feature_name in {json.dumps(list(genes))}"
            if feature_overrides:
                ids = json.dumps(list(feature_overrides.values()))
                feature_filter += f" or feature_id in {ids}"
            var = experiment.ms["RNA"].var.read(
                value_filter=feature_filter
            ).concat().to_pandas()
            mapping = resolve_features(var, genes, feature_overrides, missing_policy=missing_policy)
            mapped = mapping.loc[mapping.feature_soma_joinid.ge(0)]
            if not len(mapped):
                raise CohortError("No requested features available; cannot export an empty panel")
            entries = experiment.ms["RNA"]["feature_dataset_presence_matrix"].read(
                coords=(
                    sources.dataset_soma_joinid.to_numpy(dtype=np.int64),
                    mapped.feature_soma_joinid.to_numpy(dtype=np.int64),
                )
            ).tables().concat().to_pandas()
            presence = presence_table(sources, mapping, entries)
            unavailable = set(presence.loc[~presence.present_in_source, "gene"])
            if unavailable and missing_policy == "error":
                _write_table(frozen / "feature_mapping_failed_export.tsv", mapping)
                _write_table(frozen / "gene_presence_failed_export.tsv", presence)
                raise CohortError(
                    f"Genes absent/unavailable in one or more sources: {sorted(unavailable)}. "
                    "Do not treat as measured zeros; an explicit --missing-measurement "
                    "drop-features sensitivity changes the panel for every population."
                )
            selected = mapped.loc[~mapped.gene.isin(unavailable)].copy()
            if not len(selected):
                raise CohortError("No genes remain after explicit availability filtering")
            dropped = mapping.gene.isin(unavailable)
            mapping.loc[dropped, "mapping_status"] = "absent_or_unavailable_in_source_dropped"
            kept_genes = selected.gene.tolist()
            X = np.empty((len(obs), len(selected)), dtype=np.float32)
            feature_ids = selected.feature_id.astype(str).tolist()
            for start in range(0, len(obs), chunk_size):
                stop = min(start + chunk_size, len(obs))
                joinids = obs.soma_joinid.iloc[start:stop].to_numpy(dtype=np.int64)
                adata = client.get_anndata(
                    census, organism=spec["organism"], measurement_name="RNA", X_name="raw",
                    obs_coords=joinids,
                    var_coords=selected.feature_soma_joinid.to_numpy(dtype=np.int64),
                    column_names={
                        "obs": ["soma_joinid", "dataset_id", "raw_sum"],
                        "var": ["soma_joinid", "feature_id", "feature_name"],
                    },
                )
                X[start:stop] = _aligned_chunk(adata, joinids, feature_ids)
                returned = adata.obs.set_index("soma_joinid").loc[joinids]
                if not np.array_equal(returned.dataset_id.astype(str), obs.dataset_id.iloc[start:stop].astype(str)):
                    raise CohortError("Expression query dataset identities differ from frozen observations")
                if not np.allclose(returned.raw_sum.to_numpy(dtype=float), obs.raw_sum.iloc[start:stop].to_numpy(dtype=float), rtol=1e-6):
                    raise CohortError("Expression whole-transcriptome totals differ from frozen metadata")
        return write_expression_bundle(
            frozen, X, kept_genes, mapping, presence, requested_genes=genes,
            missing_policy=missing_policy,
            export_details={"package_versions": _package_versions(), "chunk_size": chunk_size,
                            "feature_overrides": dict(feature_overrides or {}),
                            "implementation_sha256": sha256_file(__file__)},
        )
    except Exception as error:
        _write_json(frozen / "export_attempt.json", {
            "status": "blocked_expression_export", "evidence_kind": "no_expression_execution",
            "exception_type": type(error).__name__, "message": str(error)[:2000],
            "membership_remains_frozen": True, "expression_export_complete": False,
        })
        raise


def load_frozen(directory: str | Path, *, allow_synthetic: bool = False):
    """Return (obs, X, genes, metadata), checking hashes AND row/feature identity."""
    directory = Path(directory)
    frozen = verify_frozen(directory, allow_synthetic=allow_synthetic)
    if not (directory / "export.json").is_file():
        raise CohortError("Expression has not been exported; metadata alone cannot support model fitting")
    exported = json.loads((directory / "export.json").read_text())
    if exported.get("status") != "expression_export_complete":
        raise CohortError("Expression export did not complete")
    if exported.get("evidence_kind") != frozen["evidence_kind"]:
        raise CohortError("Evidence kind changed between metadata and expression export")
    if exported.get("freeze_manifest_sha256") != sha256_file(directory / "freeze.json"):
        raise CohortError("Frozen manifest changed after expression export")
    if exported.get("membership_sha256") != frozen["membership_sha256"]:
        raise CohortError("Export membership differs from frozen membership")
    _verify_files(directory, exported["files"])
    obs = _read_table(directory / "obs.tsv.gz")
    for field in ("normal_pool", "donor_known", "donor_cross_dataset_ambiguity", "sample_identity_verified", "umi_assay_accepted"):
        obs[field] = _as_bool(obs[field], field)
    genes = json.loads((directory / "genes.json").read_text())
    if genes != exported["genes"]:
        raise CohortError("Exported gene manifest is inconsistent")
    mapping = _read_table(directory / "feature_mapping.tsv").set_index("gene")
    with np.load(directory / "counts.npz", allow_pickle=False) as data:
        X = data["X"]
        if not np.array_equal(data["cell_id"].astype(str), obs.cell_id.astype(str).to_numpy()):
            raise CohortError("Raw expression row identities/order differ from frozen observations")
        if not np.array_equal(data["genes"].astype(str), genes):
            raise CohortError("Raw expression gene order differs from genes.json")
        if not np.array_equal(data["feature_id"].astype(str), mapping.loc[genes].feature_id.astype(str)):
            raise CohortError("Raw expression feature IDs differ from the mapped unique IDs")
    _validate_count_array(X, obs, genes)
    return obs, X, genes, {"freeze": frozen, "export": exported, "evidence_kind": frozen["evidence_kind"]}


def write_synthetic_fixture(
    out: str | Path,
    obs: pd.DataFrame,
    X: np.ndarray,
    genes: Sequence[str],
    *,
    spec: str | Path | Mapping[str, Any] = DEFAULT_SPEC,
) -> dict:
    """Explicit synthetic fixture ONLY; exercises actual metadata/freeze/export gates.

    Required obs columns: cell_type, raw_sum. donor_id may be blank/omitted.
    X is in the caller's row order and is reordered to the frozen soma_joinids.
    Missing fixture identifiers below are synthetic labels, never biological IDs.
    A dataset_id can be supplied to test donor ambiguity across synthetic datasets.
    raw_sum is NEVER filled from panel counts: the caller must supply its synthetic
    whole-transcriptome library totals explicitly.
    """
    out = Path(out)
    spec = read_spec(spec)
    obs = obs.copy()
    _require_columns(obs, {"cell_type", "raw_sum"}, "Synthetic fixture observations")
    X = np.asarray(X, dtype=np.float32)
    if X.shape != (len(obs), len(genes)):
        raise CohortError("Synthetic fixture shape disagrees with supplied axes")
    if "soma_joinid" not in obs:
        obs["soma_joinid"] = np.arange(len(obs), dtype=np.int64)
    for column, default in {
        "dataset_id": "synthetic_dataset", "donor_id": "",
        "tissue": "breast", "tissue_general": "breast", "assay": "10x 3' v3",
        "is_primary_data": True,
    }.items():
        if column not in obs:
            obs[column] = default
    if "disease" not in obs:
        obs["disease"] = np.where(obs.cell_type.eq(spec["malignant_label"]), "breast carcinoma", "normal")
    if "collection_id" not in obs:
        obs["collection_id"] = "synthetic_collection"
    identity = obs[["dataset_id", "collection_id"]].drop_duplicates()
    if identity.dataset_id.duplicated().any():
        raise CohortError("Synthetic dataset maps to multiple collections")
    datasets = identity.copy().reset_index(drop=True)
    datasets["dataset_version_id"] = "synthetic_version_1"
    datasets["dataset_soma_joinid"] = np.arange(len(datasets), dtype=np.int64)
    row_positions = pd.Series(np.arange(len(obs)), index=obs.soma_joinid)
    # Retain this source bundle under the output for synthetic provenance.
    metadata = out / "synthetic_source_metadata"
    write_metadata_bundle(obs, datasets, metadata, spec, evidence_kind="synthetic_fixture")
    freeze_cohort(metadata, spec, out)
    frozen_obs = _read_table(out / "obs.tsv.gz")
    X = X[row_positions.loc[frozen_obs.soma_joinid].to_numpy(dtype=int)]
    var = pd.DataFrame({
        "soma_joinid": np.arange(len(genes), dtype=np.int64),
        "feature_id": [f"SYNTHETIC_FEATURE_{i:04d}" for i in range(len(genes))],
        "feature_name": list(genes),
    })
    mapping = resolve_features(var, genes)
    sources = _read_table(out / "source_datasets.tsv")
    entries = pd.DataFrame([
        {"soma_dim_0": int(dataset), "soma_dim_1": i, "soma_data": True}
        for dataset in sources.dataset_soma_joinid for i in range(len(genes))
    ])
    presence = presence_table(sources, mapping, entries)
    return write_expression_bundle(
        out, X, genes, mapping, presence, requested_genes=genes,
        missing_policy="error", allow_synthetic=True,
        export_details={"fixture_only": True, "whole_transcriptome_totals": "explicitly supplied by caller"},
    )


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    metadata = sub.add_parser("metadata", help="Recover full metadata and dataset versions; no model fitting")
    metadata.add_argument("--out", type=Path, required=True)
    metadata.add_argument("--spec", type=Path, default=DEFAULT_SPEC)
    freeze = sub.add_parser("freeze", help="Freeze exact cells from a completed metadata recovery")
    freeze.add_argument("--metadata", type=Path, required=True)
    freeze.add_argument("--spec", type=Path, default=DEFAULT_SPEC)
    freeze.add_argument("--out", type=Path, required=True)
    export = sub.add_parser("export", help="Export raw counts for frozen cells and explicitly requested genes")
    export.add_argument("--frozen", type=Path, required=True)
    export.add_argument("--genes", type=Path, required=True, help="JSON ordered list of unique symbols")
    export.add_argument("--missing-measurement", choices=["error", "drop-features"], default="error")
    export.add_argument("--feature-overrides", type=Path, help="Justified JSON symbol to unique feature_id mapping")
    export.add_argument("--chunk-size", type=int, default=50000)
    export.add_argument("--out", type=Path)
    verify = sub.add_parser("verify", help="Verify frozen membership and, if present, expression hashes")
    verify.add_argument("--frozen", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "metadata":
            result = recover_metadata(args.out, args.spec)
        elif args.command == "freeze":
            result = freeze_cohort(args.metadata, args.spec, args.out)
        elif args.command == "export":
            genes = json.loads(args.genes.read_text())
            if not isinstance(genes, list) or not all(isinstance(gene, str) for gene in genes):
                raise CohortError("--genes must contain an ordered JSON list of symbol strings")
            overrides = json.loads(args.feature_overrides.read_text()) if args.feature_overrides else None
            result = export_counts(
                args.frozen, genes, missing_policy=args.missing_measurement,
                feature_overrides=overrides, chunk_size=args.chunk_size, out=args.out,
            )
        else:
            result = verify_frozen(args.frozen)
            if (args.frozen / "export.json").exists():
                _, _, _, result = load_frozen(args.frozen)
        print(json.dumps(result, indent=2, default=str))
    except (CohortError, FileExistsError) as error:
        parser.exit(2, f"Cohort workflow stopped: {error}\n")


if __name__ == "__main__":
    main()
