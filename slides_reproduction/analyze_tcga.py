#!/usr/bin/env python3
"""Paired TCGA-BRCA circadian-gene analysis from a gene-by-sample TPM TSV.

Patient barcode (first 12 characters) is the independent paired unit.
This is an independent reconstruction of slides 6-9, not the authors' code.
"""

import argparse
import importlib.metadata
import json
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


def load_pairs(path, genes):
    raw = pd.read_csv(path, sep="\t", index_col=0)
    if raw.index.has_duplicates or raw.columns.has_duplicates:
        raise ValueError("Duplicate genes or sample barcodes: resolve explicitly before analysis.")
    absent = sorted(set(genes) - set(raw.index))
    if absent:
        raise ValueError(f"Selected genes missing in input: {absent}")
    normal, tumor = {}, {}
    for barcode in raw.columns:
        if not re.fullmatch(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-\d\d[A-Z0-9].*", barcode):
            raise ValueError(f"Invalid or truncated TCGA sample barcode: {barcode}")
        patient, code = barcode[:12], barcode[13:15]
        group = normal if code == "11" else tumor if code == "01" else None
        if group is not None:
            if patient in group:
                raise ValueError(f"Multiple samples of type {code} for {patient}; specify aliquot selection first.")
            group[patient] = barcode
    patients = sorted(set(normal) & set(tumor))
    if len(patients) < 3:
        raise ValueError("Need at least 3 donors with both a primary tumor and solid tissue normal.")
    selected = raw.loc[genes]
    if (selected.to_numpy(dtype=float) < 0).any() or not np.isfinite(selected.to_numpy(dtype=float)).all():
        raise ValueError("TPM must be finite, non-negative, and NOT log-transformed.")
    x_n = np.log2(1 + selected[[normal[p] for p in patients]].T.to_numpy(dtype=float))
    x_t = np.log2(1 + selected[[tumor[p] for p in patients]].T.to_numpy(dtype=float))
    return patients, x_n, x_t, normal, tumor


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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tpm", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--genes", type=Path, default=Path(__file__).with_name("slide_clock_genes.txt"))
    parser.add_argument("--bootstrap", type=int, default=200)
    parser.add_argument("--seed", type=int, default=321)
    args = parser.parse_args()
    if args.bootstrap < 10: parser.error("--bootstrap must be >=10")
    genes = [g.strip() for g in args.genes.read_text().splitlines() if g.strip()]
    if len(set(genes)) != len(genes) or len(genes) < 3: parser.error("Gene panel has duplicate or too few symbols.")
    args.out.mkdir(parents=True, exist_ok=True)
    patients, norm, tumor, n_map, t_map = load_pairs(args.tpm, genes)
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
                      tumor_barcode=[t_map[p] for p in patients])).to_csv(
                          args.out / "paired_samples.tsv", sep="\t", index=False)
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
                python_version=sys.version.split()[0],
                package_versions={name:importlib.metadata.version(name)
                                  for name in ("numpy","pandas","scipy","scikit-learn","matplotlib")},
                bootstrap_patients=args.bootstrap, assay="log2(TPM+1)",
                tests="paired t and Wilcoxon, BH across specified panel",
                coexpression="Spearman across patients, donor-paired bootstrap CI",
                interpretation="No temporal sampling information; differential expression != change in rhythm amplitude")
    (args.out / "run_info.json").write_text(json.dumps(info, indent=2))
    print(json.dumps({"paired_patients":len(patients),"genes":len(genes),
                      "BH_wilcoxon_q_below_0.05":int((df["paired_wilcoxon_q_BH"]<.05).sum())}, indent=2))


if __name__ == "__main__": main()
