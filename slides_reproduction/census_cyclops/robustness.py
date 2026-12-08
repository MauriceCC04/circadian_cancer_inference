"""Bounded checks of the reconstructed CYCLOPS claims, never alternate models.

No cell-level biological p-values are produced. Every negative control rebuilds
the graph and refits the circular autoencoder. Donor checks restrict graph
construction to donors and propagate model-fitting variation by refitting.
"""
from __future__ import annotations

import argparse
from copy import deepcopy
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from .aggregation import equal_group_weights, normalize_counts, stable_indices
from .downstream import phase_metrics
from .pipeline import (DEFAULT_CONFIG, configuration_hash, fit_prepared, load_config,
                       prepare_population, save_fit, write_json,
                       implementation_fingerprint, validate_feature_availability)
from .robustness_checkpoint import (CheckpointError, CheckpointStore, array_digest,
    atomic_table, file_digest, frame_digest, runtime_identity, utc_now)


class PartialCheckError(ValueError):
    """Some valid outputs were saved, but the specified check did not complete."""


def _fit_job(cache, directory, X, model_cfg, row_ids, features, fitter,
             *, weights=None, extra=None, identity_extra=None):
    """Save one fit atomically, or load its verified standard FitResult."""
    row_ids = np.asarray(row_ids, dtype=str)

    def saver(result, target):
        save_fit(result, target)
        np.savez_compressed(target / "phases.npz", phase_rad=result.phases,
                            cell_ids=row_ids)
        if extra is not None:
            extra(result, target)

    if cache is None:
        result = fitter()
        saver(result, directory)
        return result
    identity = {"model_configuration": model_cfg, "features_in_order": list(features),
                "training_matrix_sha256": array_digest(X),
                "row_ids_sha256": array_digest(row_ids),
                "sample_weights_sha256": None if weights is None else array_digest(weights),
                **(identity_extra or {})}
    result = cache.fit(directory, identity, fitter, saver)
    verified = getattr(cache, "robustness_verified_fit_directories", set())
    verified.add(Path(directory).resolve())
    cache.robustness_verified_fit_directories = verified
    return result


def _prepared_job(cache, directory, prepared, model_cfg):
    """Bind fitted rows to their complete prepared graph and metadata."""
    graph = prepared["neighborhoods"]
    identity = {}
    if cache is not None:
        identity = {"observation_metadata_sha256": frame_digest(prepared["obs"]),
            "preparation_diagnostics_sha256": configuration_hash(prepared["diagnostics"])}
        if graph is not None:
            identity.update(neighbor_indices_sha256=array_digest(graph.neighbors),
                neighbor_distances_sha256=array_digest(graph.distances),
                graph_reference_ids_sha256=array_digest(graph.reference_obs.cell_id.to_numpy(str)))
    return _fit_job(cache, directory, prepared["X"][:, prepared["columns"]], model_cfg,
        prepared["obs"].cell_id, prepared["panel"],
        lambda: fit_prepared(prepared, model_cfg), identity_extra=identity,
        extra=lambda result, target: write_json(target / "graph_diagnostics.json", prepared["diagnostics"]))


def _progress_table(rows, path, *, cache=None):
    """Rebuild from verified fit outputs without trusting old diagnostic rows.

    A resumed suite can be interrupted again while verifying earlier fits. Do
    not truncate its prior table to the verified prefix in that case. Once all
    existing fit manifests in the suite have been checked, publish the complete
    reconstructed prefix and continue incrementally with newly completed fits.
    """
    if cache is not None:
        completed = {p.parent.resolve() for p in Path(path).parent.rglob("fit_checkpoint.json")}
        verified = getattr(cache, "robustness_verified_fit_directories", set())
        if completed - verified:
            return
    atomic_table(rows, path)


def known_donors(obs):
    values = obs.donor_key.astype("string")
    return values.notna().to_numpy() & values.fillna("").str.strip().ne("").to_numpy()


def predict_phases(model, X):
    return model.predict(X)


def alignment_score(a, b):
    """Rotation/reflection-invariant embedding agreement, not timing accuracy."""
    a, b = np.asarray(a), np.asarray(b)
    return float(max(abs(np.mean(np.exp(1j * (a - b)))), abs(np.mean(np.exp(1j * (a + b))))))


def technical_associations(X, obs, phases, population, setting):
    """Descriptive nuisance association; no unjustified iid significance test."""
    rows = []
    depth = obs.mean_constituent_log1p_raw_sum.to_numpy(float) if "mean_constituent_log1p_raw_sum" in obs else np.log1p(obs.raw_sum.to_numpy(float))
    detection = obs.mean_constituent_detected_training_genes.to_numpy(float) if "mean_constituent_detected_training_genes" in obs else (X > 0).sum(axis=1).astype(float)
    for label, covariate in [("mean_log_full_library_size_of_constituent_cells", depth),
                              ("detected_genes_unsmoothed_constituent_cells", detection)]:
        z = np.column_stack([np.ones(len(obs)), covariate])
        latent = np.column_stack([np.cos(phases), np.sin(phases)])
        pred = z @ np.linalg.lstsq(z, latent, rcond=None)[0]
        denominator = ((latent - latent.mean(axis=0)) ** 2).sum()
        r2 = 1 - ((latent - pred) ** 2).sum() / denominator if denominator > 1e-12 else np.nan
        rows.append({"population": population, "setting": setting, "technical_variable": label,
                     "in_sample_latent_coordinate_R2": r2,
                     "interpretation": "descriptive association; not a circadian or causal test"})
    return rows


def shuffle_within_donor_depth(expression, obs, seed, depth_bins=4):
    """Permute each gene within dataset/donor/cell-type/library-depth stratum.

    Preserves each stratum's gene distributions and detection counts; destroys
    much cross-gene association. Does not preserve every row's panel sum.
    Unknown donors are forbidden; batches are not mixed across donor identities.
    """
    if not known_donors(obs).all():
        raise ValueError("Donor/depth-stratified null requires known donor IDs.")
    if 'cell_type' not in obs:
        raise ValueError("Cell type is required to preserve population expression margins in the null.")
    obs = obs.copy().reset_index(drop=True)
    x = np.asarray(expression).copy()
    rng = np.random.default_rng(seed)
    groups = []
    keys = [c for c in ['dataset_id', 'donor_key', 'cell_type'] if c in obs]
    for identity, block in obs.groupby(keys, sort=True, dropna=False):
        identity = identity if isinstance(identity, tuple) else (identity,)
        ix = block.index.to_numpy()
        q = pd.qcut(block.raw_sum.rank(method="first"), min(depth_bins, len(block)), labels=False)
        for depth in sorted(q.unique()):
            take = ix[q.to_numpy() == depth]
            for gene in range(x.shape[1]):
                x[take, gene] = expression[rng.permutation(take), gene]
            groups.append({**dict(zip(keys, identity)), "depth_stratum": int(depth), "cells": len(take)})
    return x, pd.DataFrame(groups)


def _metric_row(phases, population, stage, settings, weights=None):
    metrics = phase_metrics(phases, weights=weights, nominal_p=False)
    return {"population": population, "stage": stage, **settings,
            **{k: v for k, v in metrics.items() if not isinstance(v, dict)}}


def regularization_grid(expression, obs, genes, cfg, out, *, quick=False, cache=None):
    rows, associations = [], []
    weights = [0., .1, 1.] if quick else cfg["robustness"]["uniformity_weights"]
    seeds = [cfg["model"]["seed"]] if quick else cfg["robustness"]["seeds"]
    for stage in ["core_single_cell", "core_minibulk", "expanded_minibulk"]:
        panel = cfg["expanded_panel"] if stage == "expanded_minibulk" else cfg["core_panel"]
        for population in ["malignant", "epithelial_all"]:
            prepared = prepare_population(expression, obs, genes, panel, population, stage, cfg)
            reference = None
            for weight in weights:
                for seed in seeds:
                    model_cfg = {**cfg["model"], "uniformity_weight": weight, "seed": seed}
                    directory = out / stage / population / f"lambda_{weight:g}_seed_{seed}"
                    result = _prepared_job(cache, directory, prepared, model_cfg)
                    if reference is None:
                        reference = result.phases.copy()
                    settings = {"uniformity_weight": weight, "seed": seed,
                                "agreement_to_first_setting_after_rotation_reflection": alignment_score(reference, result.phases)}
                    rows.append(_metric_row(result.phases, population, stage, settings))
                    associations += technical_associations(prepared["X"], prepared["obs"], result.phases,
                                                           population, f"{stage};lambda={weight};seed={seed}")
                    _progress_table(rows, out / "regularization_grid.tsv", cache=cache)
                    _progress_table(associations, out / "technical_associations.tsv", cache=cache)
                    print(f"robustness grid: {stage}/{population}, lambda={weight:g}, seed={seed}", flush=True)
    frame = pd.DataFrame(rows)
    atomic_table(frame, out / "regularization_grid.tsv")
    atomic_table(associations, out / "technical_associations.tsv")
    return frame


def null_controls(expression, obs, genes, cfg, out, *, quick=False, cache=None):
    keep = known_donors(obs)
    obs = obs.loc[keep].reset_index(drop=True)
    expression = expression[keep]
    if not len(obs):
        raise ValueError("No known donors for stratified negative controls.")
    repeats = 1 if quick else cfg["robustness"]["null_repeats"]
    rows = []
    for repetition in range(repeats + 1):
        seed = cfg["model"]["seed"] + 1000 + repetition
        if repetition:
            x, strata = shuffle_within_donor_depth(expression, obs, seed)
            atomic_table(strata, out / f"null_strata_{repetition}.tsv")
        else:
            x = expression
        for stage in ["core_single_cell", "core_minibulk", "expanded_minibulk"]:
            panel = cfg["expanded_panel"] if stage == "expanded_minibulk" else cfg["core_panel"]
            for population in ["malignant", "epithelial_all"]:
                prepared = prepare_population(x, obs, genes, panel, population, stage, cfg)
                directory = out / f"null_{repetition}" / stage / population
                result = _prepared_job(cache, directory, prepared, {**cfg["model"], "seed": cfg["model"]["seed"]})
                rows.append(_metric_row(result.phases, population, stage,
                    {"control": "observed" if not repetition else "independent_gene_permutation_within_dataset_donor_celltype_depth",
                     "replicate": repetition, "seed": seed, "graph_and_model_refitted": True,
                     "cells_with_unknown_donors_excluded": int((~keep).sum())}))
                _progress_table(rows, out / "negative_control_metrics.tsv", cache=cache)
    frame = pd.DataFrame(rows)
    atomic_table(frame, out / "negative_control_metrics.tsv")
    write_json(out / "null_interpretation.json", {
        "type": "targeted_diagnostic_not_calibrated_biological_null_test",
        "replicates": repeats, "reports_permutation_pvalues": False,
        "preserves": "per-dataset/donor/cell-type/depth-stratum marginal gene expression and detection counts",
        "changes": "cross-gene dependence, per-cell panel sum, graph and fitted model",
        "sampling_depth_matched": "within dataset/donor/cell-type depth quartiles, not exact UMI depth"})
    return frame


def _prepare_two(expression, obs, genes, panel, cfg):
    # Each graph contains only one population and one donor. The model is common.
    prepared = [prepare_population(expression, obs, genes, panel, p, "expanded_minibulk", cfg,
                    knn_override={"scope": "donor", "undersized": "reduce"})
                for p in ["malignant", "epithelial_all"]]
    return prepared


def assign_donor_folds(obs, folds, seed):
    """Fixed donor folds stratified by population presence, never by outcomes.

    A donor represented in both populations stays in one fold. Stratification
    prevents all malignant donors landing in one fold by an unlucky global hash.
    """
    import hashlib
    if not known_donors(obs).all():
        raise ValueError("Known donor IDs are required for held-out folds.")
    presence = obs.assign(has_malignant=obs.cell_type.eq("malignant cell"),
                          has_normal=obs.normal_pool).groupby("donor_key", sort=True)[["has_malignant", "has_normal"]].any()
    if min(int(presence.has_malignant.sum()), int(presence.has_normal.sum())) < folds:
        raise ValueError("Requested donor folds exceed the distinct donors in one population.")
    mapping = {}
    totals = np.zeros(folds,dtype=int)
    malignant_counts = np.zeros(folds,dtype=int)
    normal_counts = np.zeros(folds,dtype=int)
    # Shared identities fill both constraints first. Each unique-population donor
    # then fills that population's sparsest fold, preserving paired membership.
    for malignant,normal in [(True,True),(True,False),(False,True),(False,False)]:
        block=presence[presence.has_malignant.eq(malignant) & presence.has_normal.eq(normal)]
        ordered=sorted(block.index,key=lambda d:hashlib.sha256(f"{seed}|fold|{d}".encode()).hexdigest())
        for donor in ordered:
            if malignant and normal:
                fold=min(range(folds),key=lambda f:(malignant_counts[f]+normal_counts[f],totals[f],f))
            elif malignant:
                fold=min(range(folds),key=lambda f:(malignant_counts[f],totals[f],f))
            elif normal:
                fold=min(range(folds),key=lambda f:(normal_counts[f],totals[f],f))
            else:
                fold=int(np.argmin(totals))
            mapping[donor]=fold
            totals[fold]+=1
            malignant_counts[fold]+=int(malignant)
            normal_counts[fold]+=int(normal)
    if (malignant_counts==0).any() or (normal_counts==0).any():
        raise ValueError('Unable to allocate at least one donor from each population to every fold.')
    result = presence.assign(fold=pd.Series(mapping)).reset_index()
    return mapping, result


def fitting_scope_checks(expression, obs, genes, cfg, out, *, quick=False, cache=None):
    """Change only shared versus separate fitting, with the same graph/inputs."""
    from .model import fit_cyclops
    prepared = [prepare_population(expression, obs, genes, cfg["expanded_panel"], p,
                                    "expanded_minibulk", cfg)
                for p in ["malignant", "epithelial_all"]]
    rows = []
    for population, p in zip(["malignant", "epithelial_all"], prepared):
        fit = _prepared_job(cache, out / "separate" / population, p, cfg["model"])
        rows.append(_metric_row(fit.phases, population, "expanded_minibulk",
                                {"fitting_scope": "separate_population", "graph_scope": "population"}))
        _progress_table(rows, out / "fitting_scope_sensitivity.tsv", cache=cache)
    X = np.vstack([p["X"][:,p["columns"]] for p in prepared])
    weights = np.concatenate([np.repeat(.5 / len(p["X"]), len(p["X"])) for p in prepared])
    fit = _fit_job(cache, out / "common", X, cfg["model"],
        np.concatenate([p["obs"].cell_id.to_numpy(str) for p in prepared]), prepared[0]["panel"],
        lambda: fit_cyclops(X, cfg["model"], sample_weight=weights), weights=weights)
    start = 0
    for population, p in zip(["malignant", "epithelial_all"], prepared):
        phase = fit.phases[start:start+len(p["X"])]
        start += len(p["X"])
        rows.append(_metric_row(phase, population, "expanded_minibulk",
                                {"fitting_scope": "common_equal_population_mass", "graph_scope": "population"}))
    frame = pd.DataFrame(rows)
    atomic_table(frame, out / "fitting_scope_sensitivity.tsv")
    return frame


def donor_refit_checks(expression, obs, genes, cfg, out, *, quick=False, cache=None):
    from .model import fit_cyclops
    keep = known_donors(obs)
    obs, expression = obs.loc[keep].reset_index(drop=True), expression[keep]
    prepared = _prepare_two(expression, obs, genes, cfg["expanded_panel"], cfg)
    for name, p in zip(["malignant", "epithelial_all"], prepared):
        write_json(out / f"{name}_within_donor_graph.json", p["diagnostics"])
    X = np.vstack([p["X"][:, p["columns"]] for p in prepared])
    donor_labels = [p["obs"].donor_key.astype(str).to_numpy() for p in prepared]
    donors = np.unique(np.concatenate(donor_labels))
    if min(len(np.unique(d)) for d in donor_labels) < 3:
        raise ValueError("At least three known donors per population required for exploratory donor refits.")
    repeats = 3 if quick else cfg["robustness"]["donor_refits"]
    rng = np.random.default_rng(cfg["model"]["seed"] + 2000)
    rows, contrasts = [], []
    # -1 is a uniform-within-population baseline, 0 equal-donor point fit.
    # This isolates donor weighting while keeping graph and fitting scope fixed.
    for repetition in range(-1, repeats + 1):
        # Paired/reused donor identities get the same bootstrap multiplicity.
        multiplicity = {d: 1 for d in donors}
        if repetition > 0:
            for attempt in range(100):
                draws = rng.choice(donors, size=len(donors), replace=True)
                multiplicity = {d: int((draws == d).sum()) for d in donors}
                if all(any(multiplicity[d] > 0 for d in group) for group in donor_labels):
                    break
            else:
                raise ValueError("Unable to draw donors represented in both populations.")
        weights = []
        for group in donor_labels:
            base = np.ones(len(group)) / len(group) if repetition == -1 else equal_group_weights(group)
            w = base * np.array([multiplicity[d] for d in group])
            weights.append(w / w.sum())
        combined = np.concatenate([w * .5 for w in weights])
        model_cfg = {**cfg["model"], "seed": cfg["model"]["seed"] + max(0,repetition)}
        fit = _fit_job(cache, out / f"donor_refit_{repetition}", X, model_cfg,
            np.concatenate([p["obs"].cell_id.to_numpy(str) for p in prepared]), prepared[0]["panel"],
            lambda: fit_cyclops(X, model_cfg, sample_weight=combined), weights=combined,
            identity_extra={"donor_multiplicity": multiplicity},
            extra=lambda result, target: write_json(target / "donor_draw.json", multiplicity))
        write_json(out / f"donor_draw_{repetition}.json", multiplicity)
        start = 0
        pair = []
        for population, p, w in zip(["malignant", "epithelial_all"], prepared, weights):
            phases = fit.phases[start:start + len(p["X"])]
            start += len(p["X"])
            row = _metric_row(phases, population, "expanded_minibulk", {
                "replicate": repetition, "common_model": True, "graph_scope": "donor",
                "donor_weights": "uniform cells, equal population" if repetition == -1 else "equal donor, equal population; bootstrap multiplicities",
                "model_refitted": True, "distinct_known_donors": len(np.unique(p["obs"].donor_key))}, weights=w)
            rows.append(row)
            pair.append(row)
        contrasts.append({"replicate": repetition,
            **{field + "_malignant_minus_normal": pair[0][field] - pair[1][field]
               for field in ["kuiper_V", "mean_resultant_length_R", "von_mises_max_density_per_radian"]}})
        _progress_table(rows, out / "donor_refit_metrics.tsv", cache=cache)
        _progress_table(contrasts, out / "donor_refit_contrasts.tsv", cache=cache)
    frame, contrasts = pd.DataFrame(rows), pd.DataFrame(contrasts)
    atomic_table(frame, out / "donor_refit_metrics.tsv")
    atomic_table(contrasts, out / "donor_refit_contrasts.tsv")
    summaries = []
    for column in contrasts.columns.drop("replicate"):
        vals = contrasts.loc[contrasts.replicate > 0, column]
        summaries.append({"metric": column, "point_equal_donor_common_model": contrasts.loc[contrasts.replicate.eq(0),column].iloc[0],
                          "refit_quantile_025": vals.quantile(.025), "refit_quantile_975": vals.quantile(.975),
                          "refits": repeats, "interpretation": "exploratory donor/model sensitivity, not a calibrated confidence interval"})
    atomic_table(summaries, out / "donor_refit_summary.tsv")
    return frame


def heldout_checks(expression, obs, genes, cfg, out, *, quick=False, cache=None):
    """Hold out genes from BOTH graph and model, and donors from model fitting.

    Harmonic regression is used only as a coexpression generalization score.
    It never replaces the 21-gene high-expression windows or validates clock time.
    """
    from .model import fit_cyclops
    keep = known_donors(obs)
    obs, expression = obs.loc[keep].reset_index(drop=True), expression[keep]
    donors = np.array(sorted(obs.donor_key.unique()), dtype=str)
    if len(donors) < 6:
        raise ValueError("At least six donors needed for held-out donor/gene checks.")
    folds = 2 if quick else cfg["robustness"]["heldout_donor_folds"]
    mapping, fold_table = assign_donor_folds(obs, folds, cfg["model"]["seed"])
    atomic_table(fold_table, out / "heldout_donor_folds.tsv")
    windows = sorted(cfg["window_genes"])
    rows, blocked = [], []
    for gene_fold in range(2):
        held_genes = windows[gene_fold::2]
        panel = [g for g in cfg["expanded_panel"] if g not in held_genes]
        for donor_fold in range(folds):
            train = obs.donor_key.map(mapping).to_numpy() != donor_fold
            test = ~train
            try:
                train_p = _prepare_two(expression[train], obs.loc[train].reset_index(drop=True), genes, panel, cfg)
                test_p = _prepare_two(expression[test], obs.loc[test].reset_index(drop=True), genes, panel, cfg)
                train_x = np.vstack([p["X"][:, p["columns"]] for p in train_p])
                test_x = np.vstack([p["X"][:, p["columns"]] for p in test_p])
                train_obs = pd.concat([p["obs"] for p in train_p], ignore_index=True)
                test_obs = pd.concat([p["obs"] for p in test_p], ignore_index=True)
                if set(train_obs.donor_key) & set(test_obs.donor_key):
                    raise ValueError("Donor holdout leakage")
                train_weight = np.concatenate([equal_group_weights(p["obs"].donor_key) * .5 for p in train_p])
                directory = out / f"genes_{gene_fold}_donors_{donor_fold}"
                specification = {
                    "heldout_genes": held_genes,
                    "unavailable_heldout_genes": [gene for gene in held_genes if gene not in genes],
                    "intended_graph_and_model_training_genes": panel,
                    "graph_and_model_training_genes": train_p[0]["panel"],
                    "training_donors": sorted(set(train_obs.donor_key)), "test_donors": sorted(set(test_obs.donor_key)),
                    "gene_inference_leakage": False, "neighbor_scope": "within donor within partition",
                    "timing_validation": False}

                def save_heldout(result, target):
                    np.savez_compressed(target / "heldout_phases.npz",
                        phase_rad=predict_phases(result.model, test_x),
                        cell_ids=test_obs.cell_id.to_numpy(str))
                    write_json(target / "heldout_specification.json", specification)

                fit = _fit_job(cache, directory, train_x, cfg["model"], train_obs.cell_id,
                    train_p[0]["panel"], lambda: fit_cyclops(train_x, cfg["model"], sample_weight=train_weight),
                    weights=train_weight, extra=save_heldout,
                    identity_extra={"heldout_specification": specification,
                        "test_matrix_sha256": array_digest(test_x),
                        "test_row_ids_sha256": array_digest(test_obs.cell_id.to_numpy(str))})
                phases_test = predict_phases(fit.model, test_x)
                h_train = np.column_stack([np.ones(len(train_x)), np.sin(fit.phases), np.cos(fit.phases)])
                h_test = np.column_stack([np.ones(len(test_x)), np.sin(phases_test), np.cos(phases_test)])
                all_train = np.vstack([p["X"] for p in train_p])
                all_test = np.vstack([p["X"] for p in test_p])
                test_weight = np.concatenate([equal_group_weights(p["obs"].donor_key) * .5 for p in test_p])
                for gene in held_genes:
                    if gene not in genes:
                        rows.append({"gene": gene, "gene_fold": gene_fold, "donor_fold": donor_fold,
                                     "test_donors": test_obs.donor_key.nunique(), "test_minibulks": len(test_obs),
                                     "heldout_R2_vs_training_mean": np.nan,
                                     "status": "unavailable_gene_no_score",
                                     "interpretation": "source feature unavailable; no expression or score imputed"})
                        continue
                    j = genes.index(gene)
                    ytrain, ytest = all_train[:,j], all_test[:,j]
                    coefficient = np.linalg.lstsq(h_train * np.sqrt(train_weight[:,None]), ytrain * np.sqrt(train_weight), rcond=None)[0]
                    baseline = np.sum(train_weight * ytrain)
                    model_sse = np.sum(test_weight * (ytest - h_test @ coefficient) ** 2)
                    null_sse = np.sum(test_weight * (ytest - baseline) ** 2)
                    score = 1 - model_sse / null_sse if null_sse > 1e-12 else np.nan
                    rows.append({"gene": gene, "gene_fold": gene_fold, "donor_fold": donor_fold,
                                 "test_donors": test_obs.donor_key.nunique(), "test_minibulks": len(test_obs),
                                 "heldout_R2_vs_training_mean": score,
                                 "status": "executed" if np.isfinite(score) else "undefined_constant_target",
                                 "training_intercept": coefficient[0],
                                 "training_sine_coefficient": coefficient[1],
                                 "training_cosine_coefficient": coefficient[2],
                                 "training_weighted_mean": baseline,
                                 "interpretation": "held-out coexpression information, not temporal phase accuracy"})
                _progress_table(rows, out / "heldout_gene_donor_scores.tsv", cache=cache)
            except ValueError as error:
                blocked.append({"gene_fold": gene_fold, "donor_fold": donor_fold, "error": str(error)})
                write_json(out / "heldout_blocked_folds.json", blocked)
    frame = pd.DataFrame(rows)
    atomic_table(frame, out / "heldout_gene_donor_scores.tsv")
    write_json(out / "heldout_blocked_folds.json", blocked)
    if frame.empty or not frame["status"].eq("executed").any():
        raise ValueError("All held-out gene/donor folds blocked; inspect heldout_blocked_folds.json")
    if blocked:
        raise PartialCheckError("Some held-out gene/donor folds were blocked. Valid scores were saved, but this check is incomplete.")
    return frame


def core_panel_sensitivity(expression, obs, genes, cfg, out, *, cache=None):
    rows = []
    for label, panel in [("plotted17_without_ARNTL",cfg["core_panel"]),
                         ("text18_including_ARNTL_and_TIPIN",cfg["core_text_sensitivity_panel"])]:
        for population in ["malignant", "epithelial_all"]:
            p = prepare_population(expression,obs,genes,panel,population,"core_minibulk",cfg)
            fit = _prepared_job(cache, out / label / population, p, cfg["model"])
            rows.append(_metric_row(fit.phases,population,"core_minibulk",
                        {"panel_definition":label,"genes":len(p["panel"]),"intended_genes":len(panel)}))
            _progress_table(rows, out / "core_panel_sensitivity.tsv", cache=cache)
    frame=pd.DataFrame(rows)
    atomic_table(frame, out / "core_panel_sensitivity.tsv")
    return frame


def _suite_hashes(folder):
    hashes = {}
    for path in sorted(folder.rglob("*")):
        if path.is_symlink():
            raise CheckpointError(f"Symlink suite output forbidden: {path}")
        if (path.is_file() and path.name not in {"suite_complete.json", "blocked.json"}
                and path != folder / "suite_complete.json.tmp"):
            hashes[path.relative_to(folder).as_posix()] = file_digest(path)
    return hashes


def _verify_suite(folder, cache):
    manifest = folder / "suite_complete.json"
    if manifest.is_symlink():
        raise CheckpointError(f"Symlink suite manifest forbidden: {manifest}")
    try:
        prior = json.loads(manifest.read_text())
    except (OSError, ValueError) as error:
        raise CheckpointError(f"Unreadable suite manifest at {folder}") from error
    if (not prior.get("output_sha256")
            or prior.get("run_identity_sha256") != cache.identity_sha256
            or prior.get("output_sha256") != _suite_hashes(folder)):
        raise CheckpointError(f"Completed suite output missing/altered or identity changed: {folder}")


def run(frozen, out, *, config_path=DEFAULT_CONFIG, suites=None, allow_synthetic=False,
        quick=False, resume=False):
    from .cohort import load_frozen
    obs, counts, genes, provenance = load_frozen(frozen, allow_synthetic=allow_synthetic)
    cfg = deepcopy(load_config(config_path))
    availability = validate_feature_availability(cfg, genes, provenance)
    if quick:
        cfg["model"].update(epochs=min(cfg["model"]["epochs"],40),restarts=1,batch_size=128)
    expression = normalize_counts(counts,obs.raw_sum.to_numpy(float))
    out=Path(out).resolve()
    state={"evidence_kind":provenance["evidence_kind"],"quick":quick,"configuration":cfg,
           "configuration_sha256":configuration_hash(cfg),"provenance":provenance,
           "code_fingerprint":{**implementation_fingerprint(),
                               "robustness.py":file_digest(__file__),
                               "robustness_checkpoint.py":file_digest(Path(__file__).with_name("robustness_checkpoint.py"))},
           "input_content":{"normalized_expression_sha256":array_digest(expression),
                            "observation_metadata_sha256":frame_digest(obs),
                            "genes_in_order":list(genes)},
           "runtime":runtime_identity(), **availability}
    functions={"regularization":regularization_grid,"null":null_controls,"fitting_scope":fitting_scope_checks,
               "donor":donor_refit_checks,"heldout":heldout_checks,"core_panel":core_panel_sensitivity}
    selected = list(dict.fromkeys(suites if suites is not None else functions))
    if not selected or any(suite not in functions for suite in selected):
        raise ValueError("Select at least one known robustness suite")
    # Selection is intentionally outside the immutable run identity so another
    # requested suite can be added without discarding completed work.
    with CheckpointStore(out, state, resume=resume) as cache:
        specification = out / "robustness_specification.json"
        if not specification.exists():
            write_json(specification, state)
        previous = {}
        if (out / "robustness_status.json").exists():
            previous = json.loads((out / "robustness_status.json").read_text())
        state.update(completed=[], blocked=previous.get("blocked", []),
                     requested_suites=selected, resumed_suites=[],
                     status="running", current_suite=None, started_utc=utc_now(),
                     checkpoint_run_identity_sha256=cache.identity_sha256)

        def status_write():
            state.update(updated_utc=utc_now(),
                         fits_executed_this_invocation=cache.executed,
                         fits_resumed_this_invocation=cache.resumed)
            write_json(out / "robustness_status.json", state)

        try:
            # Do not trust a status label without its complete output inventory.
            for suite in functions:
                folder = out / suite
                if (folder / "suite_complete.json").exists():
                    _verify_suite(folder, cache)
                    state["completed"].append(suite)
            status_write()
            for suite in selected:
                state["current_suite"] = suite
                state["blocked"] = [item for item in state["blocked"] if item.get("suite") != suite]
                if suite in state["completed"]:
                    state["resumed_suites"].append(suite)
                    status_write()
                    continue
                folder = out / suite
                folder.mkdir(parents=True, exist_ok=True)
                status_write()
                try:
                    kwargs={"cache":cache}
                    if suite != "core_panel":
                        kwargs["quick"] = quick
                    functions[suite](expression,obs,genes,cfg,folder,**kwargs)
                    (folder / "blocked.json").unlink(missing_ok=True)
                    write_json(folder / "suite_complete.json", {
                        "run_identity_sha256":cache.identity_sha256,
                        "output_sha256":_suite_hashes(folder), "completed_utc":utc_now()})
                    state["completed"].append(suite)
                except CheckpointError:
                    raise
                except Exception as error:
                    item={"suite":suite,"error":f"{type(error).__name__}: {error}",
                          "partial_results_available":bool(list(folder.rglob("fit_checkpoint.json")))}
                    state["blocked"].append(item)
                    write_json(folder/"blocked.json",item)
                status_write()
            state['status']=('blocked_no_checks_completed' if not state['completed'] else
                             'partially_executed_checks' if state['blocked'] else
                             'executed_checks_incomplete_features' if availability['unavailable_features'] else
                             'executed_checks')
            state["current_suite"] = None
            state["finished_utc"] = utc_now()
            status_write()
        except BaseException as error:
            state.update(status="blocked_incompatible_resume" if isinstance(error, CheckpointError)
                         else "interrupted" if isinstance(error, (KeyboardInterrupt, SystemExit)) else "failed",
                         error=f"{type(error).__name__}: {error}")
            status_write()
            raise
        return state


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--config",type=Path,default=DEFAULT_CONFIG)
    parser.add_argument("--suite",action="append",choices=["regularization","null","fitting_scope","donor","heldout","core_panel"])
    parser.add_argument("--allow-synthetic",action="store_true")
    parser.add_argument("--quick",action="store_true",help="Short diagnostic run, labeled in results; not full robustness settings.")
    parser.add_argument("--resume",action="store_true",help="Reuse only verified atomic checkpoints from an identical run; legacy outputs require a new directory.")
    args=parser.parse_args(argv)
    state=run(args.frozen,args.out,config_path=args.config,suites=args.suite,
              allow_synthetic=args.allow_synthetic,quick=args.quick,resume=args.resume)
    if state["blocked"]:
        raise SystemExit(2)


if __name__=="__main__":
    main()
