"""One frozen Census export -> three actual circular-autoencoder stages."""
from __future__ import annotations

import argparse
from copy import deepcopy
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform

import numpy as np
import pandas as pd

from .aggregation import aggregate, normalize_counts
from .downstream import phase_metrics, save_population

ROOT = Path(__file__).resolve().parent
DEFAULT_CONFIG = ROOT / "analysis_config.json"
POPULATIONS = {
    "malignant": "malignant cell",
    "basal": "basal cell",
    "basal_myoepithelial": "basal-myoepithelial cell of mammary gland",
    "lactocyte": "lactocyte",
    "luminal_secretory": "luminal adaptive secretory precursor cell of mammary gland",
    "luminal_epithelial": "luminal epithelial cell of mammary gland",
    "luminal_hormone_sensing": "luminal hormone-sensing cell of mammary gland",
    "mammary_epithelial": "mammary gland epithelial cell",
    "luminal_progenitor": "progenitor cell of mammary luminal epithelium",
    "epithelial_all": "Epithelial (all)",
}
STAGES = ("core_single_cell", "core_minibulk", "expanded_minibulk")


def json_ready(value):
    if isinstance(value, dict):
        return {str(k): json_ready(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_ready(v) for v in value]
    if isinstance(value, np.ndarray):
        return json_ready(value.tolist())
    if isinstance(value, (np.integer, np.bool_)):
        return value.item()
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, Path):
        return str(value)
    return value


def write_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(json_ready(value), indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def configuration_hash(config):
    return hashlib.sha256(json.dumps(config, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def implementation_fingerprint():
    """Code identities required for fit/resume/comparison integrity."""
    names = ("model.py", "circular.py", "cohort.py", "aggregation.py", "downstream.py", "pipeline.py")
    return {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in names}


def _file_hash(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _output_hashes(directory):
    directory = Path(directory)
    return {str(path.relative_to(directory)): _file_hash(path)
            for path in sorted(directory.rglob("*")) if path.is_file()
            and path.name not in {"fit_complete.json", "blocked.json"}}


def _verify_resume_outputs(directory, completion):
    hashes = completion.get("output_sha256")
    if not isinstance(hashes, dict) or not hashes:
        raise ValueError(f"Prior fit lacks verified output hashes at {directory}; rerun in a new directory.")
    for name, digest in hashes.items():
        path = Path(directory) / name
        if not path.is_file() or _file_hash(path) != digest:
            raise ValueError(f"Prior fit output missing/altered: {path}")


def validate_feature_availability(config, genes, provenance):
    """Availability changes require an explicit pre-fit rule bound to this export."""
    declared = set(config["core_panel"] + config["expanded_panel"] + config["window_genes"]
                   + config.get("core_text_sensitivity_panel", []))
    missing = sorted(declared - set(genes))
    mode = config.get("feature_availability_mode", "strict")
    if mode not in {"strict", "common_measured_feature_intersection"}:
        raise ValueError(f"Unknown feature availability mode {mode!r}")
    if mode == "strict" and missing:
        raise ValueError(f"Strict declared panels have unavailable features: {missing}; use an explicitly frozen availability sensitivity.")
    if mode == "common_measured_feature_intersection":
        export = provenance["export"]
        if export.get("missing_measurement_policy") != "drop-features":
            raise ValueError("Availability sensitivity requires the exporter drop-features policy")
        if not set(missing).issubset(export.get("dropped_genes", [])):
            raise ValueError("Unavailable features lack frozen exporter provenance")
        if sorted(config.get("unavailable_exported_features", [])) != missing:
            raise ValueError("Prespecified unavailable features disagree with this export")
        if config.get("availability_export_membership_sha256") != export["membership_sha256"]:
            raise ValueError("Availability configuration is bound to another cohort membership")
        if config.get("availability_export_counts_sha256") != export["files"]["counts.npz"]:
            raise ValueError("Availability configuration is bound to another count matrix")
    for field in ("core_panel", "expanded_panel"):
        if len(set(config[field]) & set(genes)) < 2:
            raise ValueError(f"Fewer than two available features for {field}")
    return {"feature_availability_mode": mode, "unavailable_features": missing,
            "unavailable_window_genes": [gene for gene in config["window_genes"] if gene not in genes]}


def load_config(path=DEFAULT_CONFIG):
    cfg = json.loads(Path(path).read_text())
    for key in ("core_panel", "expanded_panel", "window_genes"):
        if len(cfg[key]) != len(set(cfg[key])):
            raise ValueError(f"Duplicate gene in {key}")
    if len(cfg["window_genes"]) != 21:
        raise ValueError("The slide 25 reconstruction requires all 21 named genes.")
    if len(cfg["expanded_panel"]) != 40 or cfg["expanded_original_unknown_features"] != 10:
        raise ValueError("Primary expanded reconstruction must preserve the recovered 40/unknown-10 distinction.")
    return cfg


def population_mask(obs, population):
    if population == "epithelial_all":
        if obs.normal_pool.dtype != bool:
            raise ValueError("normal_pool must be a validated boolean, not string truthiness.")
        return obs.normal_pool.to_numpy()
    mask = obs.cell_type.eq(POPULATIONS[population]).to_numpy()
    if population != "malignant":
        mask &= obs.normal_pool.to_numpy()
    return mask


def prepare_population(expression, obs, genes, panel, population, stage, config, *, knn_override=None):
    intended_panel = list(panel)
    missing = [g for g in panel if g not in genes]
    mode = config.get("feature_availability_mode", "strict")
    if missing and mode != "common_measured_feature_intersection":
        raise ValueError(f"Missing declared training features: {missing}. Do not fill absent genes with zeros.")
    panel = [gene for gene in intended_panel if gene in genes]
    if len(panel) < 2:
        raise ValueError("Fewer than two measured training features remain")
    feature_diagnostics = {"feature_availability_mode": mode,
                           "intended_training_panel": intended_panel,
                           "unavailable_training_genes": missing,
                           "actual_training_panel": panel}
    columns = [genes.index(g) for g in panel]
    mask = population_mask(obs, population)
    subobs = obs.loc[mask].copy().reset_index(drop=True)
    x = np.asarray(expression)[mask]
    if len(subobs) < 3:
        raise ValueError(f"Population {population} has fewer than three frozen eligible cells.")
    if stage.endswith("minibulk"):
        knn = deepcopy(config["knn"])
        if knn_override:
            knn.update(knn_override)
        bulk = aggregate(x, subobs, columns, **knn)
        bulk.diagnostics.update(feature_diagnostics)
        return {"X": bulk.expression, "obs": bulk.obs, "columns": columns,
                "panel": panel, "neighborhoods": bulk, "diagnostics": bulk.diagnostics}
    keep = np.linalg.norm(x[:, columns], axis=1) > 0
    excluded = subobs.loc[~keep, "cell_id"].astype(str).tolist()
    subobs, x = subobs.loc[keep].reset_index(drop=True), x[keep]
    if len(subobs) < 3:
        raise ValueError(f"Population {population} has fewer than three nonzero training-panel cells")
    order = np.argsort(subobs.cell_id.to_numpy(str), kind="stable")
    return {"X": x[order], "obs": subobs.iloc[order].reset_index(drop=True),
            "columns": columns, "panel": panel, "neighborhoods": None,
            "diagnostics": {"scope": "single_cell", "input_population_cells": int(mask.sum()),
                            "observations": len(subobs), "zero_panel_excluded_count": len(excluded),
                            "zero_panel_excluded_ids": excluded, **feature_diagnostics}}


def save_prepared(prepared, directory):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    if prepared["neighborhoods"] is not None:
        prepared["neighborhoods"].save(directory)
    else:
        prepared["obs"].to_csv(directory / "input_cells.tsv.gz", sep="\t", index=False)
        np.savez_compressed(directory / "expression.npz", X=prepared["X"],
                            cell_ids=prepared["obs"].cell_id.to_numpy(str))
        write_json(directory / "input_diagnostics.json", prepared["diagnostics"])
    write_json(directory / "training_genes.json", prepared["panel"])


def fit_prepared(prepared, config, *, weights=None):
    from .model import fit_cyclops
    return fit_cyclops(prepared["X"][:, prepared["columns"]], config, sample_weight=weights)


def save_fit(result, directory):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    result.model.save(directory / "model.npz")
    history = result.history
    if not isinstance(history, pd.DataFrame):
        history = pd.DataFrame(history)
    history.to_csv(directory / "training_losses.tsv", sep="\t", index=False)
    write_json(directory / "model_diagnostics.json", result.diagnostics)
    phases = np.asarray(result.phases, dtype=float)
    valid = np.asarray(result.phase_valid_mask, dtype=bool)
    radius = np.asarray(result.latent_radius, dtype=float)
    if valid.shape != phases.shape or radius.shape != phases.shape:
        raise ValueError("Latent-radius/validity diagnostics disagree with phase rows")
    np.savez_compressed(directory / "latent_phase_diagnostics.npz", phase_rad=phases,
                        phase_valid_mask=valid, latent_radius=radius,
                        latent=np.asarray(result.latent, dtype=float))


def donor_descriptions(prepared, phases, directory):
    obs = prepared["obs"]
    mixed = prepared["diagnostics"].get("cross_donor_member_fraction_mean")
    scope = prepared["diagnostics"]["scope"]
    if scope == "population" and (mixed is None or mixed > 0):
        write_json(Path(directory) / "donor_summary_status.json", {
            "status": "not_assigned", "reason": "Cross-donor or unknown-donor neighborhoods cannot be attributed to their anchor donor for biological inference.",
            "required_check": "within-donor graph and complete model refits in robustness workflow"})
        return
    rows = []
    if "donor_key" in obs:
        for donor, group in obs.dropna(subset=["donor_key"]).groupby("donor_key", sort=True):
            if not str(donor).strip():
                continue
            m = phase_metrics(np.asarray(phases)[group.index.to_numpy()], nominal_p=False)
            rows.append({"donor_key": donor, **m, "interpretation": "descriptive conditional on fitted model"})
    pd.DataFrame(rows).to_csv(Path(directory) / "donor_descriptive_metrics.tsv", sep="\t", index=False)


def summarize_stage(stage_dir, rows, evidence_kind):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    frame = pd.DataFrame(rows)
    if frame.empty:
        (Path(stage_dir) / "population_rankings.tsv").unlink(missing_ok=True)
        (Path(stage_dir) / "population_rankings.png").unlink(missing_ok=True)
        return
    for column in ("kuiper_V", "histogram_max_density_per_radian", "von_mises_max_density_per_radian", "mean_resultant_length_R"):
        frame["rank_" + column] = frame[column].rank(method="min", ascending=False).astype(int)
    frame.to_csv(Path(stage_dir) / "population_rankings.tsv", sep="\t", index=False)
    fig, axes = plt.subplots(1, 3, figsize=(15, max(4, .35 * len(frame))))
    fields = [("histogram_max_density_per_radian", "Maximum histogram density"),
              ("kuiper_V", "Kuiper V"), ("mean_resultant_length_R", "Mean resultant length R")]
    for ax, (field, label) in zip(axes, fields):
        block = frame.sort_values(field, ascending=True)
        ax.barh(block.population, block[field], color=["#b64138" if p == "malignant" else "#336b87" for p in block.population])
        ax.set_xlabel(label)
    fig.suptitle(("SYNTHETIC VALIDATION - " if evidence_kind == "synthetic" else "CENSUS APPROXIMATE RECONSTRUCTION - ") +
                 "Different statistics need not give the same hierarchy", fontsize=12)
    fig.tight_layout()
    fig.savefig(Path(stage_dir) / "population_rankings.png", dpi=160)
    plt.close(fig)


def run(frozen, out, *, config_path=DEFAULT_CONFIG, stages=None, populations=None,
        allow_synthetic=False, resume=False):
    from .cohort import load_frozen
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    cfg = load_config(config_path)
    config_sha = configuration_hash(cfg)
    fingerprint = implementation_fingerprint()
    requested_stages = list(stages or STAGES)
    requested_populations = list(populations or POPULATIONS)
    if not set(requested_stages).issubset(STAGES) or not set(requested_populations).issubset(POPULATIONS):
        raise ValueError("Unknown requested stage or population")
    previous_state = json.loads((out / "run_status.json").read_text()) if (out / "run_status.json").exists() else None
    if resume and previous_state and previous_state.get("code_fingerprint") != fingerprint:
        raise ValueError("Cannot resume after scientific code changed or without a code fingerprint; use a new --out.")
    state = {"started_utc": datetime.now(timezone.utc).isoformat(), "analysis_configuration_sha256": config_sha,
             "status": "initializing", "evidence_kind": "not_yet_loaded", "completed": [], "failed": [],
             "original_cohort_recovered": False, "original_50_gene_panel_recovered": False,
             "code_fingerprint": fingerprint, "resume_requested": resume,
             "previous_run_status": previous_state.get("status") if previous_state else None,
             "requested_stages": requested_stages, "requested_populations": requested_populations}
    # This file is written BEFORE any outcomes are inspected or model is fitted.
    if (out / "analysis_config_frozen.json").exists():
        existing = json.loads((out / "analysis_config_frozen.json").read_text())
        if existing != cfg:
            raise ValueError("Output directory contains a different frozen analysis config; choose another --out.")
    write_json(out / "analysis_config_frozen.json", cfg)
    write_json(out / "run_status.json", state)
    try:
        obs, counts, genes, provenance = load_frozen(frozen, allow_synthetic=allow_synthetic)
    except Exception as error:
        state.update(status="blocked_before_model_fitting", error=f"{type(error).__name__}: {error}",
                     evidence_kind="no_biological_execution")
        write_json(out / "run_status.json", state)
        raise
    evidence = "synthetic" if provenance["evidence_kind"] == "synthetic_fixture" else "biological"
    state.update(status="running", evidence_kind=evidence, census_input_provenance=provenance,
                 python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__)
    write_json(out / "run_status.json", state)
    try:
        availability = validate_feature_availability(cfg, genes, provenance)
        state.update(availability)
        state["window_analysis_status"] = ("incomplete_unavailable_genes" if availability["unavailable_window_genes"] else "all_21_genes_available")
        expression = normalize_counts(counts, obs.raw_sum.to_numpy(float))
    except Exception as error:
        state.update(status="blocked_before_model_fitting", error=f"{type(error).__name__}: {error}")
        write_json(out / "run_status.json", state)
        raise
    qc = obs[[c for c in ["cell_id", "dataset_id", "collection_id", "donor_key", "cell_type", "raw_sum"] if c in obs]].copy()
    qc["detected_exported_genes"] = (counts > 0).sum(axis=1)
    qc["total_exported_gene_counts"] = counts.sum(axis=1)
    qc.to_csv(out / "cell_expression_QC.tsv.gz", sep="\t", index=False)
    obs.groupby(["cell_type", "dataset_id", "donor_key"], dropna=False, observed=True).size().rename("cells").reset_index().to_csv(
        out / "population_dataset_donor_counts.tsv", sep="\t", index=False)
    for stage in requested_stages:
        panel = cfg["expanded_panel"] if stage == "expanded_minibulk" else cfg["core_panel"]
        rows = []
        for population in requested_populations:
            directory = out / stage / population
            directory.mkdir(parents=True, exist_ok=True)
            actual_panel = [gene for gene in panel if gene in genes]
            spec = {"stage": stage, "population": population, "training_genes": actual_panel,
                    "intended_training_panel": panel, "unavailable_training_genes": [gene for gene in panel if gene not in genes],
                    "unavailable_window_genes": availability["unavailable_window_genes"],
                    "feature_availability_mode": availability["feature_availability_mode"],
                    "analysis_configuration_sha256": config_sha, "census_input_provenance": provenance,
                    "code_fingerprint": fingerprint,
                    "evidence_kind": evidence, "fitting_scope": "separate_population",
                    "phase_origin": "arbitrary; no orientation chosen to match slides"}
            if resume and (directory / "phase_metrics.json").exists() and (directory / "fit_complete.json").exists():
                old = json.loads((directory / "fit_specification.json").read_text())
                if old != json_ready(spec):
                    state.update(status="blocked_incompatible_resume", error=f"Cannot resume incompatible prior fit at {directory}")
                    write_json(out / "run_status.json", state)
                    raise ValueError(state["error"])
                completion = json.loads((directory / "fit_complete.json").read_text())
                if completion.get("code_fingerprint") != fingerprint or completion.get("status") != "executed":
                    state.update(status="blocked_incompatible_resume", error=f"Unverified prior completion at {directory}")
                    write_json(out / "run_status.json", state)
                    raise ValueError(state["error"])
                try:
                    _verify_resume_outputs(directory, completion)
                except Exception as error:
                    state.update(status="blocked_incompatible_resume", error=f"{type(error).__name__}: {error}")
                    write_json(out / "run_status.json", state)
                    raise
                metrics = json.loads((directory / "phase_metrics.json").read_text())
                rows.append({"population": population, **{k: v for k, v in metrics.items() if not isinstance(v, dict)}})
                state["completed"].append({"stage": stage, "population": population, "resumed": True})
                (directory / "blocked.json").unlink(missing_ok=True)
                write_json(out / "run_status.json", state)
                continue
            # A failed or interrupted rerun must never leave an older success marker.
            (directory / "fit_complete.json").unlink(missing_ok=True)
            write_json(directory / "fit_specification.json", spec)
            try:
                prepared = prepare_population(expression, obs, genes, panel, population, stage, cfg)
                save_prepared(prepared, directory / "inputs")
                result = fit_prepared(prepared, cfg["model"])
                save_fit(result, directory)
                phases = np.asarray(result.phases, dtype=float)
                valid = np.asarray(result.phase_valid_mask, dtype=bool)
                if phases.shape != (len(prepared["obs"]),) or not np.isfinite(phases).all() or not valid.all():
                    raise ValueError("Undefined/nonfinite circular phases: latent diagnostics saved, downstream interpretation blocked")
                metrics = save_population(directory, expression=prepared["X"], obs=prepared["obs"],
                    angles=result.phases, genes=genes, window_genes=cfg["window_genes"],
                    training_genes=prepared["panel"],
                    title=f"{population}: {stage}", evidence_kind=evidence, config=cfg["downstream"],
                    model_diagnostics=result.diagnostics)
                donor_descriptions(prepared, result.phases, directory)
                rows.append({"population": population, **{k: v for k, v in metrics.items() if not isinstance(v, dict)}})
                write_json(directory / "fit_complete.json", {"status": "executed", "evidence_kind": evidence,
                           "stage": stage, "population": population,
                           "code_fingerprint": fingerprint, "analysis_configuration_sha256": config_sha,
                           "window_analysis_status": state["window_analysis_status"],
                           "unavailable_window_genes": availability["unavailable_window_genes"],
                           "output_sha256": _output_hashes(directory),
                           "circadian_timing_validated": False, "fitted_model": "circular_bottleneck_autoencoder"})
                (directory / "blocked.json").unlink(missing_ok=True)
                state["completed"].append({"stage": stage, "population": population, "observations": len(result.phases)})
                print(f"{evidence}: completed {stage}/{population}, n={len(result.phases):,}", flush=True)
            except Exception as error:
                failure = {"stage": stage, "population": population, "error": f"{type(error).__name__}: {error}"}
                state["failed"].append(failure)
                (directory / "fit_complete.json").unlink(missing_ok=True)
                write_json(directory / "blocked.json", failure)
                print(f"BLOCKED {stage}/{population}: {error}", flush=True)
            write_json(out / "run_status.json", state)
        summarize_stage(out / stage, rows, evidence)
    if not state["completed"]:
        state["status"] = "synthetic_pipeline_blocked_no_populations_executed" if evidence == "synthetic" else "blocked_no_populations_executed"
    elif state["failed"]:
        state["status"] = "synthetic_pipeline_partially_failed" if evidence == "synthetic" else "executed_with_blocked_populations"
    elif availability["unavailable_window_genes"]:
        state["status"] = "synthetic_pipeline_executed_incomplete_windows" if evidence == "synthetic" else "executed_approximate_reconstruction_incomplete_windows"
    else:
        state["status"] = "synthetic_pipeline_executed" if evidence == "synthetic" else "executed_approximate_reconstruction"
    state["finished_utc"] = datetime.now(timezone.utc).isoformat()
    write_json(out / "run_status.json", state)
    return state


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--stage", action="append", choices=STAGES)
    parser.add_argument("--population", action="append", choices=list(POPULATIONS))
    parser.add_argument("--allow-synthetic", action="store_true", help="Explicitly label fixture runs; never biological evidence.")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args(argv)
    state = run(args.frozen, args.out, config_path=args.config, stages=args.stage,
                populations=args.population, allow_synthetic=args.allow_synthetic, resume=args.resume)
    if state["failed"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
