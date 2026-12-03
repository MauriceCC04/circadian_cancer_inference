"""Deterministic, auditable cosine minibulks; no biological independence claim."""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def stable_indices(ids, cap: int | None, seed: int, namespace: str = "anchors"):
    ids = np.asarray(ids, dtype=str)
    if len(set(ids)) != len(ids):
        raise ValueError("Cell IDs must be unique before sampling.")
    if cap is not None and cap < 1:
        raise ValueError("cap must be positive or None")
    keys = [hashlib.sha256(f"{seed}|{namespace}|{x}".encode()).digest() for x in ids]
    order = sorted(range(len(ids)), key=lambda i: (keys[i], ids[i]))
    chosen = order if cap is None else order[:cap]
    return np.array(sorted(chosen, key=lambda i: ids[i]), dtype=int)


def normalize_counts(counts, whole_transcriptome_totals, scale=10000.0):
    """Use full-cell count totals, NEVER the circadian-panel sum."""
    x = np.asarray(counts, dtype=float)
    totals = np.asarray(whole_transcriptome_totals, dtype=float)
    if x.ndim != 2 or totals.shape != (len(x),):
        raise ValueError("Count matrix and library-size vector disagree.")
    if not np.isfinite(x).all() or (x < 0).any():
        raise ValueError("Counts must be finite and nonnegative.")
    if not np.isfinite(totals).all() or (totals <= 0).any():
        raise ValueError("Whole-transcriptome raw_sum must be finite and positive.")
    if np.any(x.sum(axis=1) > totals + np.maximum(1e-3, totals * 1e-5)):
        raise ValueError("Selected gene counts exceed the recorded whole-cell total.")
    return np.log1p(scale * x / totals[:, None])


def equal_group_weights(labels):
    """Each known group receives equal total weight; missing labels are rejected."""
    s = pd.Series(labels, dtype="string")
    if s.isna().any() or s.str.strip().eq("").any():
        raise ValueError("Donor weighting requires verified nonmissing donor labels.")
    n = s.value_counts()
    w = 1.0 / s.map(n).to_numpy(float)
    return w / w.sum()


def _topk_cosine(query, reference, k, query_chunk=64, reference_chunk=20000):
    """Exact bounded-memory search; ties break by canonical reference ID order.

    Both matrices must already have unit row norm and canonical reference order.
    The implementation retains at most k candidates from each reference chunk.
    No n_anchors-by-n_reference distance matrix is retained.
    """
    out = np.empty((len(query), k), dtype=np.int64)
    distances = np.empty((len(query), k), dtype=float)
    for q0 in range(0, len(query), query_chunk):
        q = query[q0:q0 + query_chunk]
        best_d = np.full((len(q), k), np.inf)
        best_i = np.full((len(q), k), len(reference), dtype=np.int64)
        for r0 in range(0, len(reference), reference_chunk):
            block = reference[r0:r0 + reference_chunk]
            d = np.clip(1.0 - q @ block.T, 0.0, 2.0)
            take = min(k, len(block))
            # argpartition gives the threshold; explicit ties are resolved by ID.
            part = np.argpartition(d, take - 1, axis=1)[:, :take]
            local_d = np.take_along_axis(d, part, axis=1)
            for row in range(len(q)):
                threshold = local_d[row].max()
                candidates = np.flatnonzero(d[row] <= threshold)
                ranked = np.lexsort((candidates, d[row, candidates]))[:take]
                ix = candidates[ranked]
                ci = np.concatenate((best_i[row], ix + r0))
                cd = np.concatenate((best_d[row], d[row, ix]))
                order = np.lexsort((ci, cd))[:k]
                best_i[row], best_d[row] = ci[order], cd[order]
        out[q0:q0 + len(q)], distances[q0:q0 + len(q)] = best_i, best_d
    return out, distances


@dataclass
class Minibulks:
    expression: np.ndarray
    obs: pd.DataFrame
    reference_obs: pd.DataFrame
    neighbors: np.ndarray
    distances: np.ndarray
    diagnostics: dict

    def save(self, directory):
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        self.obs.to_csv(directory / "anchors.tsv.gz", sep="\t", index=False)
        self.reference_obs.to_csv(directory / "reference_cells.tsv.gz", sep="\t", index=False)
        np.savez_compressed(directory / "neighborhoods.npz", indices=self.neighbors,
                            distances=self.distances,
                            anchor_ids=self.obs.cell_id.to_numpy(str),
                            reference_ids=self.reference_obs.cell_id.to_numpy(str))
        np.savez_compressed(directory / "expression.npz", X=self.expression,
                            cell_ids=self.obs.cell_id.to_numpy(str))
        (directory / "neighborhood_diagnostics.json").write_text(
            json.dumps(self.diagnostics, indent=2, allow_nan=False) + "\n")


def aggregate(expression, obs, feature_indices, *, k=50, anchor_cap=10000,
              seed=20261203, scope="population", undersized="error",
              query_chunk=64, reference_chunk=20000):
    """Average log-normalized profiles of k cosine-nearest cells including self.

    Called on one explicitly defined population. All nonzero-panel cells form
    the reference pool. Nk is reconstructed as a cap on UNIQUE anchor cells;
    anchors are sampled without replacement, separately for this population.
    Scope can be population, donor, or sample. Unknown IDs never form a group.
    If k exceeds group size, the default is to fail. The explicit `reduce`
    sensitivity uses all available cells and flags the resulting degeneration.
    """
    x = np.asarray(expression, dtype=float)
    obs = obs.copy().reset_index(drop=True)
    if len(obs) != len(x) or "cell_id" not in obs or obs.cell_id.duplicated().any():
        raise ValueError("Expression rows require unique aligned cell IDs.")
    if k < 1 or scope not in {"population", "donor", "sample"}:
        raise ValueError("Invalid k or neighborhood scope.")
    if undersized not in {"error", "reduce"}:
        raise ValueError("undersized must be error or reduce")
    if not np.isfinite(x).all() or (x < 0).any():
        raise ValueError("Neighbors require finite nonnegative normalized expression.")
    features = x[:, feature_indices]
    positive = np.linalg.norm(features, axis=1) > 0
    zero_ids = obs.loc[~positive, "cell_id"].astype(str).tolist()
    obs, x, features = obs.loc[positive].reset_index(drop=True), x[positive], features[positive]
    if not len(obs):
        raise ValueError("No nonzero training-panel cells for cosine distance.")
    order = np.argsort(obs.cell_id.to_numpy(str), kind="stable")
    obs, x, features = obs.iloc[order].reset_index(drop=True), x[order], features[order]
    unit = features / np.linalg.norm(features, axis=1, keepdims=True)
    anchor_idx = stable_indices(obs.cell_id, anchor_cap, seed)
    if scope == "population":
        labels = np.repeat("population", len(obs))
    else:
        column = {"donor": "donor_key", "sample": "sample_key"}[scope]
        if column not in obs or obs[column].isna().any() or obs[column].astype(str).str.strip().eq("").any():
            raise ValueError(f"{scope}-restricted KNN requires known {column}; cannot invent IDs.")
        labels = obs[column].astype(str).to_numpy()
    membership = np.full((len(anchor_idx), k), -1, dtype=np.int64)
    distances = np.full((len(anchor_idx), k), np.nan)
    effective = np.empty(len(anchor_idx), dtype=int)
    reduced = []
    for label in sorted(set(labels)):
        ri = np.flatnonzero(labels == label)
        ai = np.flatnonzero(labels[anchor_idx] == label)
        if not len(ai):
            continue
        kk = min(k, len(ri))
        if kk < k:
            if undersized == "error":
                raise ValueError(f"K={k} exceeds {scope} {label!r} with {len(ri)} eligible cells. "
                                 "Use explicit undersized=reduce only as a flagged sensitivity.")
            reduced.append({"group": str(label), "available": len(ri), "effective_k": kk})
        ni, nd = _topk_cosine(unit[anchor_idx[ai]], unit[ri], kk,
                             query_chunk=query_chunk, reference_chunk=reference_chunk)
        # A duplicate expression profile can tie at zero. Guarantee self inclusion
        # under the declared convention, even when it loses the deterministic tie.
        for j, a in enumerate(anchor_idx[ai]):
            global_neighbors = ri[ni[j]]
            if a not in global_neighbors:
                global_neighbors[-1], nd[j, -1] = a, 0.0
                sort = np.lexsort((global_neighbors, nd[j]))
                global_neighbors, nd[j] = global_neighbors[sort], nd[j, sort]
            membership[ai[j], :kk] = global_neighbors
        distances[ai, :kk], effective[ai] = nd, kk
    smoothed = np.stack([x[row[row >= 0]].mean(axis=0) for row in membership])
    anchors = obs.iloc[anchor_idx].reset_index(drop=True).copy()
    anchors["effective_k"] = effective
    anchors["support_cells"] = effective
    if "raw_sum" in obs:
        full_totals = obs.raw_sum.to_numpy(float)
        anchors["mean_constituent_raw_sum"] = [float(full_totals[row[row >= 0]].mean()) for row in membership]
        anchors["mean_constituent_log1p_raw_sum"] = [float(np.log1p(full_totals[row[row >= 0]]).mean()) for row in membership]
    detected = (features > 0).sum(axis=1)
    anchors["mean_constituent_detected_training_genes"] = [float(detected[row[row >= 0]].mean()) for row in membership]
    reuse = np.bincount(membership[membership >= 0], minlength=len(obs))
    obs["neighborhood_uses"] = reuse
    donor_known = "donor_key" in obs and obs.donor_key.notna().all() and not obs.donor_key.astype(str).eq("").any()
    mixed = None
    if donor_known:
        donors = obs.donor_key.astype(str).to_numpy()
        fractions = np.array([np.mean(donors[row[row >= 0]] != donors[a])
                              for row, a in zip(membership, anchor_idx)])
        anchors["cross_donor_member_fraction"] = fractions
        mixed = float(fractions.mean())
        anchors["constituent_donors"] = [len(set(donors[row[row >= 0]])) for row in membership]
    rng = np.random.default_rng(seed)
    pairs = rng.integers(0, len(anchors), size=(min(2000, len(anchors) * 2), 2))
    overlaps = []
    for a, b in pairs:
        if a != b:
            aa, bb = membership[a][membership[a] >= 0], membership[b][membership[b] >= 0]
            common = len(np.intersect1d(aa, bb))
            overlaps.append(common / (len(aa) + len(bb) - common))
    unique_sets = len({tuple(sorted(row[row >= 0])) for row in membership})
    diagnostics = {
        "scope": scope, "distance": "cosine_on_log1p_CP10K_training_genes",
        "aggregation": "arithmetic_mean_of_log1p_CP10K_all_exported_genes",
        "self_included": True, "requested_k": k, "Nk_interpretation": "unique_anchor_cap",
        "requested_anchor_cap": anchor_cap, "anchors": len(anchors), "reference_cells": len(obs),
        "zero_panel_excluded_count": len(zero_ids), "zero_panel_excluded_ids": zero_ids,
        "effective_k_min": int(effective.min()), "effective_k_max": int(effective.max()),
        "undersized_policy": undersized, "undersized_groups": reduced,
        "unique_neighbor_sets": unique_sets,
        "identical_neighbor_set_fraction": float(1 - unique_sets / len(anchors)),
        "unique_averaged_profiles": int(len(np.unique(np.round(smoothed, 12), axis=0))),
        "support_cells_used": int((reuse > 0).sum()), "maximum_cell_reuse": int(reuse.max()),
        "support_weight_effective_cells": float(reuse.sum() ** 2 / (reuse @ reuse)),
        "support_weight_effective_cells_is_not_biological_sample_size": True,
        "sampled_pair_mean_jaccard": float(np.mean(overlaps)) if overlaps else None,
        "cross_donor_member_fraction_mean": mixed,
        "biological_independent_units": "donors; counts above do not establish independence",
        "seed": seed,
    }
    return Minibulks(smoothed, anchors, obs, membership, distances, diagnostics)
