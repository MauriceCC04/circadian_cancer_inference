#!/usr/bin/env python3
"""Paired TCGA-BRCA circadian-gene analysis from a gene-by-sample TPM TSV.

Patient barcode (first 12 characters) is the independent paired unit.
This is an independent reconstruction of slides 6-9, not the authors' code.
When a patient has multiple aliquots of a sample type, select one by a
predeclared barcode order and report all candidates in paired_samples.tsv.
"""

import argparse
import importlib.metadata
import itertools
import json
import math
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


def adjust_bh(p):
    p = np.asarray(p, dtype=float)
    valid = np.isfinite(p)
    result = np.full(len(p), np.nan)
    order = np.argsort(p[valid])
    ranked = p[valid][order]
    q = np.minimum.accumulate((ranked * len(ranked) / np.arange(1, len(ranked) + 1))[::-1])[::-1]
    out = np.empty(len(ranked)); out[order] = np.minimum(q, 1.0)
    result[valid] = out
    return result


def load_pairs(path, genes, aliquot_choice="first"):
    raw = pd.read_csv(path, sep="\t", index_col=0)
    if raw.index.has_duplicates or raw.columns.has_duplicates:
        raise ValueError("Duplicate genes or sample barcodes: resolve explicitly before analysis.")
    absent = sorted(set(genes) - set(raw.index))
    if absent:
        raise ValueError(f"Selected genes missing in input: {absent}")
    candidates = {"11": {}, "01": {}}
    for barcode in raw.columns:
        if not re.fullmatch(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-\d\d[A-Z0-9].*", barcode):
            raise ValueError(f"Invalid or truncated TCGA sample barcode: {barcode}")
        patient, code = barcode[:12], barcode[13:15]
        if code in candidates:
            candidates[code].setdefault(patient, []).append(barcode)
    patients = sorted(set(candidates["11"]) & set(candidates["01"]))
    if len(patients) < 3:
        raise ValueError("Need at least 3 donors with both a primary tumor and solid tissue normal.")
    # Sorting favors vial A before B/C. Remaining ties are resolved by the
    # full barcode, without claiming that the first aliquot has better quality.
    normal_candidates = {p: sorted(candidates["11"][p]) for p in patients}
    tumor_candidates = {p: sorted(candidates["01"][p]) for p in patients}
    if aliquot_choice == "error":
        duplicates = [(p, code, len(group[p])) for code, group in
                      (("11", normal_candidates), ("01", tumor_candidates))
                      for p in patients if len(group[p]) > 1]
        if duplicates:
            raise ValueError(f"Multiple samples for paired patients: {duplicates}")
    if aliquot_choice not in ("first", "last", "error"):
        raise ValueError(f"Unknown aliquot choice: {aliquot_choice}")
    chosen = 0 if aliquot_choice != "last" else -1
    normal = {p: normal_candidates[p][chosen] for p in patients}
    tumor = {p: tumor_candidates[p][chosen] for p in patients}
    selected = raw.loc[genes]
    if (selected.to_numpy(dtype=float) < 0).any() or not np.isfinite(selected.to_numpy(dtype=float)).all():
        raise ValueError("TPM must be finite, non-negative, and NOT log-transformed.")
    x_n = np.log2(1 + selected[[normal[p] for p in patients]].T.to_numpy(dtype=float))
    x_t = np.log2(1 + selected[[tumor[p] for p in patients]].T.to_numpy(dtype=float))
    return patients, x_n, x_t, normal, tumor, normal_candidates, tumor_candidates


def pairwise_correlations(x_n, x_t, genes, n_boot, seed):
    # Spearman rank correlations across PAIRED donors, one condition at a time.
    rng = np.random.default_rng(seed)
    pairs = [(i, j) for i in range(len(genes)) for j in range(i+1, len(genes))]
    a = np.empty((n_boot, len(pairs)))
    for b in range(n_boot):
        ix = rng.integers(0, len(x_n), size=len(x_n))
        r_n = np.corrcoef(stats.rankdata(x_n[ix], axis=0), rowvar=False)
        r_t = np.corrcoef(stats.rankdata(x_t[ix], axis=0), rowvar=False)
        a[b] = [r_t[i, j] - r_n[i, j] for i, j in pairs]
    r_n = np.corrcoef(stats.rankdata(x_n, axis=0), rowvar=False)
    r_t = np.corrcoef(stats.rankdata(x_t, axis=0), rowvar=False)
    rows = []
    for col, (i, j) in enumerate(pairs):
        rows.append(dict(gene_a=genes[i], gene_b=genes[j], rho_normal=r_n[i,j],
                         rho_tumor=r_t[i,j], delta_tumor_minus_normal=r_t[i,j]-r_n[i,j],
                         bootstrap_low=np.nanpercentile(a[:,col], 2.5),
                         bootstrap_high=np.nanpercentile(a[:,col], 97.5)))
    return pd.DataFrame(rows)


def aliquot_sensitivity(path, genes, patients, n_candidates, t_candidates):
    """Exhaustive paired-gene sensitivity to alternate aliquot choices."""
    variants = [(condition, p, options)
                for condition, group in (("normal", n_candidates), ("tumor", t_candidates))
                for p, options in group.items() if len(options) > 1]
    combinations = math.prod(len(options) for _, _, options in variants)
    if combinations > 1000:
        raise ValueError(f"{combinations} aliquot combinations exceed the 1000-combination limit.")
    raw = pd.read_csv(path, sep="\t", index_col=0).loc[genes]
    q_values, differences = [], []
    for selected in itertools.product(*(options for _, _, options in variants)):
        normal = {p: options[0] for p, options in n_candidates.items()}
        tumor = {p: options[0] for p, options in t_candidates.items()}
        for (condition, patient, _), barcode in zip(variants, selected):
            (normal if condition == "normal" else tumor)[patient] = barcode
        x_n = np.log2(1 + raw[[normal[p] for p in patients]].T.to_numpy(dtype=float))
        x_t = np.log2(1 + raw[[tumor[p] for p in patients]].T.to_numpy(dtype=float))
        delta = x_t - x_n
        p_values = []
        for col in range(len(genes)):
            try:
                p_values.append(stats.wilcoxon(delta[:, col]).pvalue)
            except ValueError:
                p_values.append(1.0)
        q_values.append(adjust_bh(p_values))
        differences.append(delta.mean(axis=0))
    q_values, differences = np.array(q_values), np.array(differences)
    return pd.DataFrame(dict(
        gene=genes, n_aliquot_combinations=combinations,
        min_mean_paired_log2_difference=differences.min(axis=0),
        max_mean_paired_log2_difference=differences.max(axis=0),
        min_paired_wilcoxon_q_BH=q_values.min(axis=0),
        max_paired_wilcoxon_q_BH=q_values.max(axis=0),
        fraction_combinations_q_below_0_05=(q_values < .05).mean(axis=0)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tpm", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--genes", type=Path, default=Path(__file__).with_name("slide_clock_genes.txt"))
    parser.add_argument("--bootstrap", type=int, default=200)
    parser.add_argument("--seed", type=int, default=321)
    parser.add_argument("--aliquot-choice", choices=("first", "last", "error"), default="first",
                        help="For multiple samples of one type per patient, choose the first "
                             "or last full barcode in sorted order; error rejects duplicates.")
    parser.add_argument("--aliquot-sensitivity", action="store_true",
                        help="Enumerate up to 1000 alternate paired-sample combinations and report "
                             "gene-level robustness (no independence assumption for aliquots).")
    args = parser.parse_args()
    if args.bootstrap < 10: parser.error("--bootstrap must be >=10")
    genes = [g.strip() for g in args.genes.read_text().splitlines() if g.strip()]
    if len(set(genes)) != len(genes) or len(genes) < 3: parser.error("Gene panel has duplicate or too few symbols.")
    args.out.mkdir(parents=True, exist_ok=True)
    patients, norm, tumor, n_map, t_map, n_candidates, t_candidates = load_pairs(
        args.tpm, genes, args.aliquot_choice)
    delta = tumor - norm
    rows = []
    for col, gene in enumerate(genes):
        t = stats.ttest_rel(tumor[:,col], norm[:,col]).pvalue
        try:
            w = stats.wilcoxon(delta[:,col]).pvalue
        except ValueError:  # All patient differences exactly zero.
            w = 1.0
        rows.append(dict(gene=gene, n_paired_patients=len(patients),
                         mean_paired_log2_difference=np.mean(delta[:,col]),
                         median_paired_log2_difference=np.median(delta[:,col]),
                         paired_t_p=t, paired_wilcoxon_p=w))
    df = pd.DataFrame(rows)
    df["paired_t_q_BH"] = adjust_bh(df["paired_t_p"].to_numpy())
    df["paired_wilcoxon_q_BH"] = adjust_bh(df["paired_wilcoxon_p"].to_numpy())
    df.to_csv(args.out / "paired_gene_tests.tsv", sep="\t", index=False)
    pd.DataFrame(dict(patient_id=patients, normal_barcode=[n_map[p] for p in patients],
                      tumor_barcode=[t_map[p] for p in patients],
                      normal_candidates=[";".join(n_candidates[p]) for p in patients],
                      tumor_candidates=[";".join(t_candidates[p]) for p in patients])).to_csv(
                          args.out / "paired_samples.tsv", sep="\t", index=False)
    if args.aliquot_sensitivity:
        aliquot_sensitivity(args.tpm, genes, patients, n_candidates, t_candidates).to_csv(
            args.out / "aliquot_sensitivity.tsv", sep="\t", index=False)
    coexp = pairwise_correlations(norm, tumor, genes, args.bootstrap, args.seed)
    coexp.to_csv(args.out / "coexpression_paired_bootstrap.tsv", sep="\t", index=False)

    fig, axes = plt.subplots(2, 2, figsize=(12, 10), constrained_layout=True)
    for ax, arr, label in [(axes[0,0], norm, "Normal"), (axes[0,1], tumor, "Tumor")]:
        scale = StandardScaler().fit_transform(arr)
        if np.all(np.isfinite(scale)):
            pca = PCA(n_components=2).fit(scale)
            scores = pca.transform(scale)
            ax.scatter(scores[:,0], scores[:,1], s=14, alpha=.7)
            ax.set(xlabel=f"PC1 ({pca.explained_variance_ratio_[0]:.1%})",
                   ylabel=f"PC2 ({pca.explained_variance_ratio_[1]:.1%})", title=f"{label}: separate PCA")
    order = np.argsort(df["mean_paired_log2_difference"])
    axes[1,0].barh(np.array(genes)[order], df["mean_paired_log2_difference"].to_numpy()[order])
    axes[1,0].set(xlabel="Mean paired tumor − normal, log2(TPM+1)", title="Paired expression difference")
    axes[1,1].scatter(coexp["rho_normal"], coexp["rho_tumor"], s=12, alpha=.6)
    axes[1,1].plot([-1,1],[-1,1],color="black",linewidth=1)
    axes[1,1].set(xlim=(-1,1),ylim=(-1,1),xlabel="Normal Spearman ρ",ylabel="Tumor Spearman ρ",
                  title="Gene-pair coexpression across patients")
    fig.savefig(args.out / "tcga_diagnostics.png", dpi=170)
    plt.close(fig)
    info = dict(input=str(args.tpm), gene_panel=str(args.genes), genes=genes,
                n_genes=len(genes), paired_patients=len(patients), seed=args.seed,
                aliquot_choice=args.aliquot_choice,
                aliquot_sensitivity=args.aliquot_sensitivity,
                multiple_normal_patients=sum(len(n_candidates[p]) > 1 for p in patients),
                multiple_tumor_patients=sum(len(t_candidates[p]) > 1 for p in patients),
                aliquot_selection="Sorted full barcodes: vial A precedes B/C; ties are "
                                  "resolved lexically. No quality ranking is implied. "
                                  "See paired_samples.tsv for all candidates.",
                python_version=sys.version.split()[0],
                package_versions={name:importlib.metadata.version(name)
                                  for name in ("numpy","pandas","scipy","scikit-learn","matplotlib")},
                bootstrap_patients=args.bootstrap, assay="log2(TPM+1)",
                tests="paired t and Wilcoxon, BH across specified panel",
                coexpression="Spearman across patients, donor-paired bootstrap CI",
                interpretation="No temporal sampling information; differential expression != change in rhythm amplitude")
    (args.out / "run_info.json").write_text(json.dumps(info, indent=2))
    print(json.dumps({"paired_patients":len(patients),"genes":len(genes),
                      "multiple_tumor_patients":info["multiple_tumor_patients"],
                      "BH_wilcoxon_q_below_0.05":int((df["paired_wilcoxon_q_BH"]<.05).sum())}, indent=2))


if __name__ == "__main__": main()
