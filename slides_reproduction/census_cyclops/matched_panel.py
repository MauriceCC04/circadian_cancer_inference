"""Common-eligible panel controls for slides 17--23, using the original engine.

The core-to-expanded comparison changes which cells are eligible, the cosine
graph, and the fitted genes. This independent validation holds eligible cells
and anchor IDs fixed and crosses graph panel with model panel (2 x 2). It is
not a reproduction of an undocumented factorial analysis, an isolated estimate
of the effect of selection, or a biological test of clock functionality.

Native-panel eligibility is recorded before the intersection. Each population
still has its own model and population-scoped graph, as in the reconstruction.
Source-study confounding, donor mixing, and dependence between overlapping
minibulks therefore remain. No cell-level p-values or biological CIs are used.
"""
from __future__ import annotations

import argparse
from copy import deepcopy
from datetime import datetime, timezone
import json
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd

from .aggregation import Minibulks, normalize_counts
from .downstream import phase_metrics
from .pipeline import (DEFAULT_CONFIG, configuration_hash, fit_prepared,
                       implementation_fingerprint, load_config, population_mask,
                       prepare_population, save_fit, validate_feature_availability,
                       write_json)
from .robustness_checkpoint import (CheckpointStore, array_digest, atomic_table,
                                    file_digest, frame_digest, runtime_identity)


PANELS = ("core", "expanded")
DEFAULT_POPULATIONS = ("malignant", "epithelial_all")
METRICS = ("kuiper_V", "histogram_max_density_per_radian",
           "von_mises_max_density_per_radian", "mean_resultant_length_R")
INTERPRETATION = (
    "Descriptive common-eligible factorial sensitivity; graph/model effects are "
    "conditional on this cohort and setting, not biological causal effects. "
    "Phase agreement after rotation/reflection is not clock-time accuracy. "
    "Fixed-origin histogram maxima depend on arbitrary rotation; prioritize Kuiper V and resultant length."
)


def _now():
    return datetime.now(timezone.utc).isoformat()


def _actual_panels(genes, cfg):
    if len(genes) != len(set(genes)):
        raise ValueError("Exported gene names must be unique")
    panels = {}
    for name in PANELS:
        intended = cfg[name + "_panel"]
        if len(intended) != len(set(intended)):
            raise ValueError(f"Duplicate feature in {name} panel")
        missing = [g for g in intended if g not in genes]
        if missing and cfg.get("feature_availability_mode", "strict") != "common_measured_feature_intersection":
            raise ValueError(f"Unavailable {name} features require an explicit availability rule: {missing}")
        panels[name] = [g for g in intended if g in genes]
        if len(panels[name]) < 2:
            raise ValueError(f"At least two measured genes required in {name} panel")
    return panels


def common_eligibility(expression, obs, genes, cfg, population):
    """Return one population's fixed intersection and a complete eligibility audit."""
    x = np.asarray(expression, dtype=float)
    if x.ndim != 2 or x.shape != (len(obs), len(genes)):
        raise ValueError("Expression, observation rows, and gene columns disagree")
    if not np.isfinite(x).all() or (x < 0).any():
        raise ValueError("Expression must be finite, nonnegative normalized values")
    if "cell_id" not in obs or obs.cell_id.isna().any() or obs.cell_id.astype(str).duplicated().any():
        raise ValueError("Unique nonmissing cell IDs are required")
    panels = _actual_panels(genes, cfg)
    mask = population_mask(obs, population)
    subobs = obs.loc[mask].copy().reset_index(drop=True)
    subx = x[mask]
    positive = {name: np.linalg.norm(subx[:, [genes.index(g) for g in panels[name]]], axis=1) > 0
                for name in PANELS}
    common = positive["core"] & positive["expanded"]
    audit = subobs[[name for name in ("cell_id", "dataset_id", "donor_key") if name in subobs]].copy()
    for name in PANELS:
        audit[name + "_eligible"] = positive[name]
    audit["common_eligible"] = common
    audit = audit.sort_values("cell_id", kind="stable").reset_index(drop=True)
    summary = {
        "population": population, "input_population_cells": len(subobs),
        "native_core_eligible_cells": int(positive["core"].sum()),
        "native_expanded_eligible_cells": int(positive["expanded"].sum()),
        "common_eligible_cells": int(common.sum()),
        "core_only_eligible_cells": int((positive["core"] & ~positive["expanded"]).sum()),
        "expanded_only_eligible_cells": int((positive["expanded"] & ~positive["core"]).sum()),
        "neither_panel_eligible_cells": int((~positive["core"] & ~positive["expanded"]).sum()),
        "eligibility_rule": "nonzero norm in both available panels before either graph",
        "isolated_selection_effect_estimated": False,
    }
    selected_obs = subobs.loc[common].reset_index(drop=True)
    selected_x = subx[common]
    order = np.argsort(selected_obs.cell_id.to_numpy(str), kind="stable")
    return selected_x[order], selected_obs.iloc[order].reset_index(drop=True), audit, summary, panels


def prepare_matched_graphs(expression, obs, genes, cfg, population):
    """Build exactly two graphs on identical references and deterministic anchors."""
    if cfg["knn"].get("scope", "population") != "population":
        raise ValueError("This control preserves the original population-scoped graph")
    if cfg["knn"].get("undersized", "error") != "error":
        raise ValueError("Matched-panel control requires undersized=error; k is never reduced")
    x, selected, audit, summary, panels = common_eligibility(expression, obs, genes, cfg, population)
    if len(selected) < max(3, cfg["knn"]["k"]):
        raise ValueError(f"Common-eligible {population} has {len(selected)} cells; insufficient for k={cfg['knn']['k']}")
    graphs = {}
    for name in PANELS:
        prepared = prepare_population(x, selected, genes, panels[name], population,
                                      "expanded_minibulk", cfg)
        prepared["diagnostics"].update({
            "control_design": "common_eligible_graph_panel_by_model_panel",
            "graph_panel_name": name, "actual_graph_panel": panels[name],
            "graph_uses_only_named_panel_features": True,
            "same_reference_cells_across_graph_arms": True,
            "same_anchor_ids_across_graph_arms": True,
        })
        graphs[name] = prepared
    _assert_graph_identity(graphs)
    summary.update({"reference_ids_sha256": array_digest(graphs["core"]["neighborhoods"].reference_obs.cell_id.to_numpy(str)),
                    "anchor_ids_sha256": array_digest(graphs["core"]["obs"].cell_id.to_numpy(str)),
                    "anchor_count": len(graphs["core"]["obs"])})
    return graphs, audit, summary, panels


def _assert_graph_identity(graphs):
    base = graphs["core"]
    other = graphs["expanded"]
    for label, a, b in (
        ("reference", base["neighborhoods"].reference_obs.cell_id, other["neighborhoods"].reference_obs.cell_id),
        ("anchor", base["obs"].cell_id, other["obs"].cell_id),
    ):
        if not np.array_equal(a.to_numpy(str), b.to_numpy(str)):
            raise ValueError(f"Matched-panel {label} IDs or ordering differ across graphs")


def prepared_for_model(graph, model_panel, genes):
    """Reuse the same averaged expression and memberships; vary only fit columns."""
    return {**graph, "panel": list(model_panel),
            "columns": [genes.index(g) for g in model_panel],
            "diagnostics": {**graph["diagnostics"], "actual_training_panel": list(model_panel)}}


def _graph_specification(prepared, graph_panel):
    bulk = prepared["neighborhoods"]
    return {
        "graph_panel": graph_panel, "graph_genes": prepared["panel"],
        "anchor_ids_sha256": array_digest(bulk.obs.cell_id.to_numpy(str)),
        "reference_ids_sha256": array_digest(bulk.reference_obs.cell_id.to_numpy(str)),
        "neighbor_indices_sha256": array_digest(bulk.neighbors),
        "averaged_expression_sha256": array_digest(bulk.expression),
        "note": "Neighbor indices refer to the exact ordered reference IDs; graph is reused for both model panels.",
    }


def _save_graphs(directory, graphs, audit, summary, identity):
    """Publish a complete graph pair atomically; incomplete staging is preserved."""
    directory = Path(directory)
    if directory.exists():
        raise ValueError(f"Graph output already exists: {directory}")
    directory.parent.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=directory.name + "_staging_", dir=directory.parent))
    for name, prepared in graphs.items():
        prepared["neighborhoods"].save(work / name)
        write_json(work / name / "graph_specification.json", _graph_specification(prepared, name))
    audit.to_csv(work / "eligibility.tsv.gz", sep="\t", index=False)
    write_json(work / "eligibility_summary.json", summary)
    outputs = {str(path.relative_to(work)): file_digest(path) for path in sorted(work.rglob("*")) if path.is_file()}
    write_json(work / "graphs_complete.json", {"identity": identity, "output_sha256": outputs})
    work.rename(directory)


def _load_graphs(directory, identity, genes):
    directory = Path(directory)
    if directory.is_symlink():
        raise ValueError("Graph directory must not be a symlink")
    completion = directory / "graphs_complete.json"
    if not completion.is_file() or completion.is_symlink():
        raise ValueError(f"Graph directory lacks an intact completion manifest: {directory}")
    manifest = json.loads(completion.read_text())
    if manifest.get("identity") != identity:
        raise ValueError("Matched-panel graph identity differs from the current run")
    hashes = manifest.get("output_sha256")
    required = {"eligibility.tsv.gz", "eligibility_summary.json"}
    required |= {f"{name}/{filename}" for name in PANELS for filename in (
        "anchors.tsv.gz", "reference_cells.tsv.gz", "neighborhoods.npz", "expression.npz",
        "neighborhood_diagnostics.json", "graph_specification.json")}
    if not isinstance(hashes, dict) or not required.issubset(hashes):
        raise ValueError("Graph completion manifest omits required outputs")
    for name, digest in hashes.items():
        relative = Path(name)
        path = directory / relative
        if relative.is_absolute() or ".." in relative.parts or any((directory / Path(*relative.parts[:i])).is_symlink() for i in range(1, len(relative.parts) + 1)):
            raise ValueError("Unsafe graph output path")
        if not path.is_file() or file_digest(path) != digest:
            raise ValueError(f"Graph output missing or altered: {path}")
    actual_files = {str(path.relative_to(directory)) for path in directory.rglob("*")
                    if path.is_file() and path.name != "graphs_complete.json"}
    if actual_files != set(hashes):
        raise ValueError("Graph output inventory changed")
    graphs = {}
    for name in PANELS:
        folder = directory / name
        anchors = pd.read_csv(folder / "anchors.tsv.gz", sep="\t", dtype={"cell_id": str})
        refs = pd.read_csv(folder / "reference_cells.tsv.gz", sep="\t", dtype={"cell_id": str})
        diagnostics = json.loads((folder / "neighborhood_diagnostics.json").read_text())
        specification = json.loads((folder / "graph_specification.json").read_text())
        with np.load(folder / "neighborhoods.npz", allow_pickle=False) as data:
            indices, distances = data["indices"], data["distances"]
            if not np.array_equal(data["anchor_ids"], anchors.cell_id.to_numpy(str)) or not np.array_equal(data["reference_ids"], refs.cell_id.to_numpy(str)):
                raise ValueError("Saved graph IDs disagree with observation tables")
        with np.load(folder / "expression.npz", allow_pickle=False) as data:
            x = data["X"]
            if not np.array_equal(data["cell_ids"], anchors.cell_id.to_numpy(str)):
                raise ValueError("Saved graph expression rows disagree with anchor IDs")
        panel = specification["graph_genes"]
        bulk = Minibulks(x, anchors, refs, indices, distances, diagnostics)
        graphs[name] = {"X": x, "obs": anchors, "columns": [genes.index(g) for g in panel],
                        "panel": panel, "neighborhoods": bulk, "diagnostics": diagnostics}
        if _graph_specification(graphs[name], name) != specification:
            raise ValueError("Saved graph hashes disagree with its specification")
    _assert_graph_identity(graphs)
    return graphs, json.loads((directory / "eligibility_summary.json").read_text())


def alignment_score(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("Agreement requires aligned finite phase vectors")
    return float(max(abs(np.mean(np.exp(1j * (a - b)))), abs(np.mean(np.exp(1j * (a + b))))))


def factorial_contrasts(frame, phase_vectors):
    """Signed conditional differences on matched rows; no sampling inference."""
    rows = []
    for (population, seed, weight), block in frame.groupby(["population", "seed", "uniformity_weight"], sort=True):
        if len(block) != 4:
            continue
        indexed = block.set_index(["graph_panel", "model_panel"])
        comparisons = [("model_panel", (g, "core"), (g, "expanded")) for g in PANELS]
        comparisons += [("graph_panel", ("core", m), ("expanded", m)) for m in PANELS]
        for factor, baseline, changed in comparisons:
            a, b = indexed.loc[baseline], indexed.loc[changed]
            key_a = (population, int(seed), float(weight), *baseline)
            key_b = (population, int(seed), float(weight), *changed)
            rows.append({"population": population, "seed": seed, "uniformity_weight": weight,
                         "changed_factor": factor, "baseline_graph": baseline[0], "baseline_model": baseline[1],
                         "comparison_graph": changed[0], "comparison_model": changed[1],
                         **{"delta_" + name: float(b[name] - a[name]) for name in METRICS},
                         "phase_agreement_after_rotation_reflection": alignment_score(phase_vectors[key_a], phase_vectors[key_b]),
                         "interpretation": INTERPRETATION})
        rows.append({"population": population, "seed": seed, "uniformity_weight": weight,
                     "changed_factor": "interaction_model_effect_on_expanded_graph_minus_on_core_graph",
                     **{"delta_" + name: float(indexed.loc[("expanded", "expanded"), name]
                        - indexed.loc[("expanded", "core"), name] - indexed.loc[("core", "expanded"), name]
                        + indexed.loc[("core", "core"), name]) for name in METRICS},
                     "interpretation": INTERPRETATION})
    columns = ["population", "seed", "uniformity_weight", "changed_factor", "baseline_graph",
               "baseline_model", "comparison_graph", "comparison_model"]
    columns += ["delta_" + name for name in METRICS]
    columns += ["phase_agreement_after_rotation_reflection", "interpretation"]
    return pd.DataFrame(rows, columns=columns)


def population_contrasts(frame):
    rows = []
    for setting, block in frame.groupby(["seed", "uniformity_weight", "graph_panel", "model_panel"], sort=True):
        indexed = block.set_index("population")
        if set(DEFAULT_POPULATIONS).issubset(indexed.index):
            cancer, normal = indexed.loc["malignant"], indexed.loc["epithelial_all"]
            rows.append({**dict(zip(["seed", "uniformity_weight", "graph_panel", "model_panel"], setting)),
                         **{"malignant_minus_epithelial_all_" + name: float(cancer[name] - normal[name]) for name in METRICS},
                         "interpretation": "Separate fitted models; descriptive contrast only; donor/source-study confounding unresolved."})
    columns = ["seed", "uniformity_weight", "graph_panel", "model_panel"]
    columns += ["malignant_minus_epithelial_all_" + name for name in METRICS]
    columns += ["interpretation"]
    return pd.DataFrame(rows, columns=columns)


def _arm_directory(out, population, seed, weight, graph_panel, model_panel):
    return (out / "fits" / population / f"seed_{seed}_weight_{weight:.17g}"
            / f"graph_{graph_panel}_model_{model_panel}")


def run(frozen, out, *, config_path=DEFAULT_CONFIG, seeds=None, weights=None,
        populations=None, allow_synthetic=False, quick=False, resume=False):
    from .cohort import load_frozen
    cfg = deepcopy(load_config(config_path))
    obs, counts, genes, provenance = load_frozen(frozen, allow_synthetic=allow_synthetic)
    availability = validate_feature_availability(cfg, genes, provenance)
    populations = list(populations or DEFAULT_POPULATIONS)
    if len(set(populations)) != len(populations) or not set(populations).issubset(DEFAULT_POPULATIONS):
        raise ValueError("Use each of malignant and epithelial_all at most once")
    seeds = list(seeds or [cfg["model"]["seed"]])
    weights = list(weights or [cfg["model"]["uniformity_weight"]])
    if len(set(seeds)) != len(seeds) or any(not isinstance(s, int) or s < 0 for s in seeds):
        raise ValueError("Seeds must be distinct nonnegative integers")
    if len(set(weights)) != len(weights) or any(not np.isfinite(w) or w < 0 for w in weights):
        raise ValueError("Uniformity weights must be distinct finite nonnegative numbers")
    if quick:
        cfg["model"].update(epochs=min(12, cfg["model"]["epochs"]), restarts=1)
        cap = cfg["knn"].get("anchor_cap")
        cfg["knn"]["anchor_cap"] = min(64, cap) if cap is not None else 64
    fingerprint = implementation_fingerprint()
    for path in (Path(__file__), Path(__file__).with_name("robustness_checkpoint.py")):
        fingerprint[path.name] = file_digest(path)
    evidence = "synthetic" if provenance["evidence_kind"] != "biological" else "biological"
    identity = {"design_version": 1, "configuration": cfg, "configuration_sha256": configuration_hash(cfg),
                "input_provenance": provenance, "gene_order": genes, "code_fingerprint": fingerprint,
                "runtime": runtime_identity(), "populations": populations, "seeds": seeds,
                "uniformity_weights": weights, "quick": quick, "evidence_kind": evidence,
                "counts_sha256": array_digest(counts), "observations_sha256": frame_digest(obs),
                "cell_ids_sha256": array_digest(obs.cell_id.to_numpy(str))}
    out = Path(out).resolve()
    rows, phases, eligibility_rows = [], {}, []
    state = {"status": "running", "analysis_role": "independent_validation", "slide_claims": [17, 18, 19, 20, 21, 22, 23],
             "evidence_kind": evidence, "quick": quick, "started_at": _now(), "completed_arms": [],
             "availability": availability, "interpretation": INTERPRETATION,
             "graph_k_unchanged": cfg["knn"]["k"], "planned_fit_count": len(populations) * len(seeds) * len(weights) * 4}
    with CheckpointStore(out, identity, resume=resume) as store:
        # Diagnostic TSVs are derived summaries, not checkpoint authority. Keep
        # the prior tables intact until every existing fit has been reverified.
        # Otherwise a second interruption during verification would truncate a
        # formerly complete table to the first resumed arm. No old metric value
        # is imported or trusted: new tables are reconstructed from fit outputs.
        previous_arms = {
            str(path.relative_to(out))
            for population in populations for seed in seeds for weight in weights
            for graph_panel in PANELS for model_panel in PANELS
            if (path := _arm_directory(out, population, seed, weight, graph_panel, model_panel)).exists()
        }
        pending_previous = set(previous_arms)
        pending_graphs = {population for population in populations if (out / "graphs" / population).exists()}
        state["prior_arms_awaiting_verification"] = sorted(pending_previous)
        state["prior_graphs_awaiting_verification"] = sorted(pending_graphs)
        state["diagnostic_tables_preserved_pending_verification"] = bool(pending_previous or pending_graphs)
        write_json(out / "matched_panel_specification.json", {"identity": identity, "design": __doc__,
                   "full_biological_execution": evidence == "biological" and not quick,
                   "isolated_selection_effect_estimated": False,
                   "independent_genes_or_known_times_used": False})
        write_json(out / "matched_panel_status.json", state)
        try:
            expression = None
            for population in populations:
                graph_dir = out / "graphs" / population
                if graph_dir.is_symlink() or graph_dir.parent.is_symlink():
                    raise ValueError("Graph output paths must not be symlinks")
                graph_identity = {"run_identity_sha256": configuration_hash(identity), "population": population}
                if graph_dir.exists():
                    if not resume:
                        raise ValueError("Existing graph directory requires explicit --resume")
                    graphs, summary = _load_graphs(graph_dir, graph_identity, genes)
                    panels = _actual_panels(genes, cfg)
                else:
                    if expression is None:
                        expression = normalize_counts(counts, obs.raw_sum.to_numpy(float))
                    graphs, audit, summary, panels = prepare_matched_graphs(expression, obs, genes, cfg, population)
                    _save_graphs(graph_dir, graphs, audit, summary, graph_identity)
                pending_graphs.discard(population)
                state["prior_graphs_awaiting_verification"] = sorted(pending_graphs)
                state["diagnostic_tables_preserved_pending_verification"] = bool(pending_previous or pending_graphs)
                eligibility_rows.append(summary)
                if not pending_previous and not pending_graphs:
                    atomic_table(pd.DataFrame(eligibility_rows), out / "eligibility_summary.tsv")
                for seed in seeds:
                    for weight in weights:
                        for graph_panel in PANELS:
                            graph = graphs[graph_panel]
                            graph_spec = _graph_specification(graph, graph_panel)
                            for model_panel in PANELS:
                                prepared = prepared_for_model(graph, panels[model_panel], genes)
                                model_cfg = {**cfg["model"], "seed": seed, "uniformity_weight": weight}
                                arm = {"population": population, "graph_panel": graph_panel,
                                       "model_panel": model_panel, "seed": seed, "uniformity_weight": weight,
                                       "model_config": model_cfg, "graph": graph_spec,
                                       "training_genes": panels[model_panel],
                                       "fitted_matrix_sha256": array_digest(prepared["X"][:, prepared["columns"]])}
                                directory = _arm_directory(out, population, seed, weight, graph_panel, model_panel)
                                def saver(result, work):
                                    save_fit(result, work)
                                    if not np.asarray(result.phase_valid_mask).all() or not np.isfinite(result.phases).all():
                                        raise ValueError("Invalid latent phases; this arm cannot enter contrasts")
                                    write_json(work / "fit_specification.json", arm)
                                    np.savez_compressed(work / "phases.npz", phase_rad=result.phases,
                                                        cell_ids=prepared["obs"].cell_id.to_numpy(str))
                                result = store.fit(directory, arm, lambda: fit_prepared(prepared, model_cfg), saver)
                                if not np.asarray(result.phase_valid_mask).all() or not np.isfinite(result.phases).all():
                                    raise ValueError("Verified fit contains invalid phases")
                                metrics = phase_metrics(result.phases, bins=cfg["downstream"]["bins"],
                                                        kappa=cfg["downstream"]["kappa"], nominal_p=False)
                                row = {"population": population, "seed": seed, "uniformity_weight": weight,
                                       "graph_panel": graph_panel, "model_panel": model_panel,
                                       "graph_gene_count": len(panels[graph_panel]), "model_gene_count": len(panels[model_panel]),
                                       "evidence_kind": evidence, "quick": quick,
                                       "anchor_ids_sha256": graph_spec["anchor_ids_sha256"],
                                       "reference_ids_sha256": graph_spec["reference_ids_sha256"],
                                       "neighbor_indices_sha256": graph_spec["neighbor_indices_sha256"],
                                       **{k: v for k, v in metrics.items() if not isinstance(v, dict)},
                                       "interpretation": INTERPRETATION}
                                rows.append(row)
                                phases[(population, seed, float(weight), graph_panel, model_panel)] = result.phases.copy()
                                relative_arm = str(directory.relative_to(out))
                                state["completed_arms"].append(relative_arm)
                                pending_previous.discard(relative_arm)
                                state["prior_arms_awaiting_verification"] = sorted(pending_previous)
                                state["diagnostic_tables_preserved_pending_verification"] = bool(pending_previous or pending_graphs)
                                frame = pd.DataFrame(rows)
                                if not pending_previous and not pending_graphs:
                                    atomic_table(pd.DataFrame(eligibility_rows), out / "eligibility_summary.tsv")
                                    atomic_table(frame, out / "arm_metrics.tsv")
                                    atomic_table(factorial_contrasts(frame, phases), out / "factorial_contrasts.tsv")
                                    atomic_table(population_contrasts(frame), out / "population_contrasts.tsv")
                                write_json(out / "matched_panel_status.json", state)
                                print(f"matched panel: {population}, seed={seed}, weight={weight:g}, graph={graph_panel}, model={model_panel}", flush=True)
            state["status"] = ("synthetic_controls_executed" if evidence == "synthetic" else
                               "quick_biological_diagnostic_executed" if quick else "biological_common_eligible_controls_executed")
        except BaseException as error:
            state.update(status="interrupted" if isinstance(error, (KeyboardInterrupt, SystemExit)) else "failed",
                         error=f"{type(error).__name__}: {error}")
            raise
        finally:
            state["updated_at"] = _now()
            write_json(out / "matched_panel_status.json", state)
    return state


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--population", action="append", choices=DEFAULT_POPULATIONS)
    parser.add_argument("--seed", type=int, action="append", help="Repeat for a prespecified seed grid; default: primary config seed")
    parser.add_argument("--weight", type=float, action="append", help="Repeat for prespecified uniformity weights; default: primary config weight")
    parser.add_argument("--allow-synthetic", action="store_true")
    parser.add_argument("--quick", action="store_true", help="At most 64 anchors and 12 epochs, one restart; k and reference pool unchanged. Not full biological validation.")
    parser.add_argument("--resume", action="store_true", help="Reuse only identity- and hash-verified checkpoints from this workflow")
    args = parser.parse_args(argv)
    run(args.frozen, args.out, config_path=args.config, populations=args.population,
        seeds=args.seed, weights=args.weight, allow_synthetic=args.allow_synthetic,
        quick=args.quick, resume=args.resume)


if __name__ == "__main__":
    main()
