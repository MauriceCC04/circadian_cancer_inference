"""Conditional within-donor uncertainty for shared-cap k=0 kinase peaks.

Bootstrap paired cells within each donor and sample, keeping the saved PCA
angles fixed and refitting both sample-centered harmonic regressions. For
each kinase use the 97.5th percentile of the bootstrap coefficient-vector
error norm as a confidence disk radius. The two disks give approximate 95%
joint coverage by Bonferroni, per donor/reference. Project the disks onto
angle and then shortest circular distance. Intervals assume exchangeable
cells within sample and exclude uncertainty in phase inference.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analyze_single_cell import load_inputs
from pal_heldout_peaks import TARGETS
from pal_phase_contrast import REFERENCES, ROOT, SEED
from pal_pooled_peaks import fit_peaks


def centered_blocks(block, genes):
    counts = block[TARGETS].to_numpy(dtype=float)
    depth = block.library_size.to_numpy() - counts.sum(axis=1)
    if (depth <= 0).any():
        raise ValueError("Nonpositive target-excluded library size.")
    angle = block.angle_k0_rad.to_numpy()
    values = np.column_stack((np.log(depth), (block[genes] > 0).sum(axis=1),
                              np.cos(angle), np.sin(angle), np.log1p(10000 * counts / depth[:, None])))
    indices = block.groupby("sample_id").indices.values()
    return [values[i] - values[i].mean(axis=0) for i in indices], np.concatenate([counts[i] for i in indices])


def peak_bounds(harmonics, radii, separation):
    amplitudes = np.linalg.norm(harmonics, axis=0)
    unresolved = radii >= amplitudes
    if unresolved.any():
        return 0., 12., unresolved
    margin = np.arcsin(radii / amplitudes).sum() * 12 / np.pi
    return max(0., separation - margin), min(12., separation + margin), unresolved


def estimate(block, genes, repetitions, rng):
    blocks, counts = centered_blocks(block, genes)
    values = np.concatenate(blocks)
    design, y = values[:, :4], values[:, 4:]
    fit = fit_peaks(design, y, counts, np.ones(len(values)))
    result = dict(cells=len(block), fit_status=fit["status"], separation_24=fit["separation_24"],
                  low_24=np.nan, high_24=np.nan, valid_bootstraps=0)
    if fit["status"] != "ok":
        return result
    h = np.linalg.lstsq(design, y, rcond=None)[0][-2:]
    errors = np.full((repetitions, 2), np.inf)
    for i in range(repetitions):
        sampled = []
        for b in blocks:
            draw = b[rng.integers(len(b), size=len(b))]
            sampled.append(draw - draw.mean(axis=0))
        v = np.concatenate(sampled)
        coef, _, rank, _ = np.linalg.lstsq(v[:, :4], v[:, 4:], rcond=None)
        if rank == 4:
            errors[i] = np.linalg.norm(coef[-2:] - h, axis=0)
    radii = np.quantile(errors, 0.975, axis=0, method="higher")
    low, high, unresolved = peak_bounds(h, radii, fit["separation_24"])
    result.update(low_24=low, high_24=high, valid_bootstraps=np.isfinite(errors).all(axis=1).sum())
    for j, gene in enumerate(TARGETS):
        result[f"{gene}_radius"] = radii[j]
        result[f"{gene}_zero_compatible"] = bool(unresolved[j])
    return result


def saved_donor_blocks(root):
    folder = root / "results/slide25_pal_shared_cap"
    keys = ["cell_id", "sample_id", "donor_id", "group"]
    cells = pd.read_csv(folder / "cells.tsv.gz", sep="\t", dtype=dict.fromkeys(keys, str))
    genes = [g for g in (ROOT / "slide_clock_genes.txt").read_text().split() if g not in TARGETS + ["RORB"]]
    for tag, ref in REFERENCES.items():
        raw = load_inputs([root / f"data/pal/normal_{tag}.tsv.gz", root / "data/pal/malignant_tnbc.tsv.gz"],
                          genes + TARGETS)
        saved = cells.loc[cells.reference == ref, keys + ["angle_k0_rad"]]
        frame = saved.merge(raw, on=keys, validate="one_to_one")
        if len(saved) != len(frame) or frame.empty or not np.isfinite(frame.angle_k0_rad).all():
            raise ValueError(f"{ref}: saved membership or angle mismatch.")
        for (group, donor), b in frame.groupby(["group", "donor_id"]):
            yield ref, group, donor, b, genes


def analyze(root, repetitions):
    if repetitions < 100:
        raise ValueError("Use at least 100 bootstrap repetitions.")
    folder = root / "results/slide25_pal_shared_cap"
    expected = pd.read_csv(folder / "donors.tsv", sep="\t", dtype={"donor": str}).query("k == 0")
    rng = np.random.default_rng(SEED)
    rows = []
    for ref, group, donor, b, genes in saved_donor_blocks(root):
        rows.append(dict(reference=ref, group=group, donor=donor, k=0, repetitions=repetitions,
                         seed=SEED, **estimate(b, genes, repetitions, rng)))
    idx = ["reference", "group", "donor"]
    result = pd.DataFrame(rows).set_index(idx).sort_index()
    old = expected.set_index(idx).sort_index()
    if (not result.index.equals(old.index) or not result.cells.equals(old.cells)
            or not result.fit_status.equals(old.status)
            or not np.allclose(result.separation_24, old.separation_24, rtol=0, atol=1e-7, equal_nan=True)):
        raise ValueError("Point fits differ from shared-cap donors.tsv. Check input versions.")
    return result.reset_index()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--repetitions", type=int, default=5000)
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        table = analyze(args.root, args.repetitions)
    out = args.root / "results/slide25_pal_shared_cap/peak_uncertainty.tsv"
    table.to_csv(out, sep="\t", index=False)
    display = ["reference", "group", "donor", "fit_status", "separation_24", "low_24", "high_24"]
    print(table[display].round(3).to_string(index=False))
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
