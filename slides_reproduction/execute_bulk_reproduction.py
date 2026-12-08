#!/usr/bin/env python3
"""Execute corrected slides 6-9 analyses without inventing missing cohorts.

The paired matrix is biological data. Full-cohort analyses run only when their
explicit matrices are supplied. Standardization, panels and barcode selection
are fixed before evaluating the deck targets; no agreement optimization occurs.
"""
import argparse
import datetime
import hashlib
import itertools
import json
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import squareform
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from analyze_tcga import adjust_bh, load_pairs
from audit_bulk import paired_audit, full_coexpression, SLIDE_9

ROOT = Path(__file__).resolve().parent
DECK_PC1_RANK = {
    "normal": "RORB DBP ARNTL NFIL3 NR1D1 PER1 NPAS2 CRY2 TIMELESS CSNK1E CSNK1D PER3 CRY1 PER2 CLOCK NR1D2 RORA".split(),
    "tumor": "NFIL3 NPAS2 CSNK1E DBP PER1 TIMELESS RORB CSNK1D NR1D1 CRY1 RORA PER3 CLOCK ARNTL NR1D2 CRY2 PER2".split(),
}


def heatmaps(normal, tumor, genes, out, title, labels=None):
    matrices = [pd.DataFrame(a, columns=genes).corr(method="spearman") for a in (normal, tumor)]
    orders = []
    for label, frame in zip(("normal", "tumor"), matrices):
        values = frame.to_numpy()
        if not np.isfinite(values).all():
            raise ValueError(f"Undefined {label} correlations; inspect constant genes")
        distance = np.clip(1 - values, 0, 2)
        np.fill_diagonal(distance, 0)
        z = linkage(squareform(distance, checks=False), method="average")
        order = leaves_list(z)
        orders.append(order)
        frame.to_csv(out / f"{label}_spearman.tsv", sep="\t", index_label="gene")
        frame.iloc[order, order].to_csv(out / f"{label}_clustered.tsv", sep="\t", index_label="gene")
        pd.DataFrame(z, columns=["left", "right", "distance", "n_leaves"]).to_csv(
            out / f"{label}_linkage.tsv", sep="\t", index=False)
    delta = matrices[1] - matrices[0]
    delta.to_csv(out / "tumor_minus_normal_spearman.tsv", sep="\t", index_label="gene")
    fig, axes = plt.subplots(1, 3, figsize=(18, 6), constrained_layout=True)
    for ax, frame, order, name, vmax in zip(axes, matrices + [delta], orders + [orders[1]],
                                            [f"Normal (n={len(normal)})", f"Tumor (n={len(tumor)})", "Tumor - normal"],
                                            [1, 1, 2]):
        img = ax.imshow(frame.to_numpy()[np.ix_(order, order)], cmap="RdBu_r", vmin=-vmax, vmax=vmax)
        names = np.array(genes)[order]
        ax.set_xticks(np.arange(len(genes)), names, rotation=90, fontsize=8)
        ax.set_yticks(np.arange(len(genes)), names, fontsize=8)
        ax.set_title(name)
        fig.colorbar(img, ax=ax, shrink=.7, label="Spearman rho" if vmax == 1 else "Delta rho")
    fig.suptitle(title + " | average linkage, distance = 1 - Spearman rho", fontsize=12)
    fig.savefig(out / "correlation_heatmaps.png", dpi=170)
    plt.close(fig)


def pca_outputs(normal, tumor, genes, patients, out):
    loadings, variance, scores, ranks = [], [], [], []
    fig, axes = plt.subplots(2, 2, figsize=(12, 10), constrained_layout=True)
    for j, (condition, values) in enumerate((("normal", normal), ("tumor", tumor))):
        standardized = StandardScaler().fit_transform(values)
        pca = PCA(n_components=2, svd_solver="full").fit(standardized)
        coordinates = pca.transform(standardized)
        # A fixed gene provides reproducible signs without using the deck to fit.
        for pc in range(2):
            anchor = genes.index("RORA") if pc == 0 else genes.index("PER2")
            if pca.components_[pc, anchor] < 0:
                pca.components_[pc] *= -1
                coordinates[:, pc] *= -1
        for k, gene in enumerate(genes):
            loadings.append(dict(condition=condition, gene=gene, pc1=pca.components_[0, k], pc2=pca.components_[1, k]))
        for pc, value in enumerate(pca.explained_variance_ratio_, start=1):
            variance.append(dict(condition=condition, component=pc, explained_percent=100 * value,
                                 deck_percent=SLIDE_9[condition][pc-1]))
        scores.extend(dict(condition=condition, patient_id=patient, pc1=x, pc2=y)
                      for patient, (x, y) in zip(patients, coordinates))
        axes[0, j].scatter(*coordinates.T, s=14, alpha=.7)
        axes[0, j].set(title=f"{condition.title()}: separately standardized PCA",
                       xlabel=f"PC1 ({pca.explained_variance_ratio_[0]:.2%})",
                       ylabel=f"PC2 ({pca.explained_variance_ratio_[1]:.2%})")
        order = np.argsort(pca.components_[0])
        axes[1, j].barh(np.array(genes)[order], pca.components_[0, order])
        axes[1, j].set(xlabel="PC1 component coefficient", title="PC1 loadings; sign anchored to RORA >= 0")
        if set(genes) == set(DECK_PC1_RANK[condition]):
            expected = {g: rank for rank, g in enumerate(DECK_PC1_RANK[condition])}
            observed = stats.rankdata(pca.components_[0])
            rho = stats.spearmanr([expected[g] for g in genes], observed).statistic
            ranks.append(dict(condition=condition, loading_rank_spearman=float(rho),
                              sign_invariant_absolute_rank_spearman=float(abs(rho)),
                              target="Rank from slide bar labels; numeric deck loadings unavailable"))
    for name, rows in (("pca_loadings", loadings), ("pca_variance", variance), ("pca_scores", scores),
                        ("pca_loading_rank_comparison", ranks)):
        columns = (["condition", "loading_rank_spearman", "sign_invariant_absolute_rank_spearman", "target"]
                   if name == "pca_loading_rank_comparison" else None)
        pd.DataFrame(rows, columns=columns).to_csv(out / f"{name}.tsv", sep="\t", index=False)
    fig.savefig(out / "pca_loadings_and_scores.png", dpi=170)
    plt.close(fig)


def enumerate_aliquots(path, genes, out):
    patients, normal, _, n_map, t_map, nc, tc = load_pairs(path, genes)
    varying = [(group, patient, options) for group, candidates in (("normal", nc), ("tumor", tc))
               for patient, options in candidates.items() if len(options) > 1]
    raw = pd.read_csv(path, sep="\t", index_col=0).loc[genes]
    rows, selections, pca_rows = [], [], []
    for scenario, choices in enumerate(itertools.product(*(options for _, _, options in varying)), start=1):
        nsel, tsel = dict(n_map), dict(t_map)
        for (group, patient, _), barcode in zip(varying, choices):
            (nsel if group == "normal" else tsel)[patient] = barcode
            selections.append(dict(scenario=scenario, group=group, patient_id=patient, barcode=barcode))
        xn = np.log2(1 + raw[[nsel[p] for p in patients]].T.to_numpy())
        xt = np.log2(1 + raw[[tsel[p] for p in patients]].T.to_numpy())
        w = stats.wilcoxon(xt-xn, axis=0).pvalue
        q = adjust_bh(w)
        rows.extend(dict(scenario=scenario, gene=gene, mean_paired_log2_difference=float(diff),
                         wilcoxon_q_BH=float(value), significant_0_05=bool(value < .05))
                    for gene, diff, value in zip(genes, (xt-xn).mean(axis=0), q))
        for scaled in (True, False):
            matrix = StandardScaler().fit_transform(xt) if scaled else xt
            ev = PCA(n_components=2, svd_solver="full").fit(matrix).explained_variance_ratio_ * 100
            pca_rows.append(dict(scenario=scenario, scaled=scaled, tumor_pc1=ev[0], tumor_pc2=ev[1],
                                 matches_slide_rounding=bool(np.all(abs(ev - SLIDE_9["tumor"]) < .05))))
    pd.DataFrame(rows).to_csv(out / "all_aliquot_gene_results.tsv", sep="\t", index=False)
    pd.DataFrame(selections).to_csv(out / "all_aliquot_choices.tsv", sep="\t", index=False)
    pd.DataFrame(pca_rows).to_csv(out / "all_aliquot_pca.tsv", sep="\t", index=False)


def optional_full_cohort(paths, genes, out, scope, label):
    out.mkdir(parents=True, exist_ok=True)
    full_coexpression(paths, genes, out, scope)
    raw = pd.concat([pd.read_csv(p, sep="\t", index_col=0).loc[genes] for p in paths], axis=1)
    sample_table = pd.read_csv(out / "samples.tsv", sep="\t")
    n = raw[sample_table.loc[sample_table.group == "normal", "barcode"]].T.to_numpy()
    t = raw[sample_table.loc[sample_table.group == "tumor", "barcode"]].T.to_numpy()
    heatmaps(n, t, genes, out, label)


def direct_target_comparisons(targets, out):
    """Use transcribed slide values as evaluation targets, never fit parameters."""
    targets = Path(targets)
    de = pd.read_csv(targets / "slide6_de_targets.tsv", sep="\t")
    rows = []
    for label in ("panel17_without_TIPIN", "panel18_listed"):
        observed = pd.read_csv(out / label / "paired_gene_tests.tsv", sep="\t")
        merged = de.merge(observed, on="gene", validate="one_to_one")
        for row in merged.to_dict("records"):
            row["panel"] = label
            row["mean_difference_error"] = row["mean_paired_log2_difference"] - row["mean_difference_printed"]
            row["effect_matches_printed_precision"] = abs(row["mean_difference_error"]) < .005
            for kind, field in (("paired_t", "paired_t_q_BH"), ("wilcoxon", "paired_wilcoxon_q_BH")):
                original = str(row[f"{kind}_BH_printed"])
                row[f"{kind}_q_matches_printed_category"] = (
                    row[field] < float(original[1:]) if original.startswith("<")
                    else abs(row[field] - float(original)) < .005)
            rows.append(row)
    pd.DataFrame(rows).to_csv(out / "slide_comparison/slide06_effect_q_comparison.tsv", sep="\t", index=False)
    target = pd.read_csv(targets / "slide7_top10_correlation_targets.tsv", sep="\t")
    pair = pd.read_csv(out / "panel17_without_TIPIN/coexpression_paired_bootstrap.tsv", sep="\t")
    rows = []
    for row in target.to_dict("records"):
        match = pair[((pair.gene_a == row["gene1"]) & (pair.gene_b == row["gene2"])) |
                     ((pair.gene_b == row["gene1"]) & (pair.gene_a == row["gene2"]))]
        if len(match) != 1:
            raise ValueError(f"Missing pair: {row}")
        observed = match.iloc[0]
        row.update(observed_r_normal=observed.rho_normal, observed_r_tumor=observed.rho_tumor,
                   observed_delta=observed.delta_tumor_minus_normal,
                   same_direction=bool(np.sign(observed.delta_tumor_minus_normal) == np.sign(row["delta_printed"])),
                   comparison_scope="paired subset113 versus slide tumor1113; not cohort matched")
        rows.append(row)
    pd.DataFrame(rows).to_csv(out / "slide_comparison/slide07_all_printed_correlations.tsv", sep="\t", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tpm", type=Path, default=ROOT / "data/tcga_brca_tpm.tsv")
    parser.add_argument("--out", type=Path, default=ROOT / "reproduction_results/bulk")
    parser.add_argument("--bootstrap", type=int, default=200)
    parser.add_argument("--seed", type=int, default=321)
    parser.add_argument("--targets", type=Path, default=ROOT / "reproduction_specification")
    parser.add_argument("--brca-full", type=Path)
    parser.add_argument("--coad", type=Path)
    parser.add_argument("--read", type=Path)
    args = parser.parse_args()
    if bool(args.coad) != bool(args.read):
        parser.error("Supply both --coad and --read for the reconstructed combined CRC cohort")
    args.out.mkdir(parents=True, exist_ok=True)
    genes18 = (ROOT / "slide_clock_genes.txt").read_text().split()
    panels = {"panel17_without_TIPIN": [g for g in genes18 if g != "TIPIN"], "panel18_listed": genes18}
    for label, genes in panels.items():
        out = args.out / label
        out.mkdir(parents=True, exist_ok=True)
        panel = out / "genes.txt"
        panel.write_text("\n".join(genes) + "\n")
        subprocess.run([sys.executable, str(ROOT / "analyze_tcga.py"), "--tpm", str(args.tpm),
                        "--out", str(out), "--genes", str(panel), "--aliquot-sensitivity",
                        "--bootstrap", str(args.bootstrap), "--seed", str(args.seed)], check=True)
        patients, n, t, *_ = load_pairs(args.tpm, genes)
        heatmaps(n, t, genes, out, f"BRCA paired patients, {len(genes)} genes; not full slide-7 cohort")
        pca_outputs(n, t, genes, patients, out)
        enumerate_aliquots(args.tpm, genes, out)
    comparison = args.out / "slide_comparison"
    comparison.mkdir(exist_ok=True)
    paired_audit(args.tpm, genes18, comparison)
    direct_target_comparisons(args.targets, args.out)
    statuses = [dict(analysis="paired_BRCA", execution="biological_completed", input=str(args.tpm),
                     input_sha256=hashlib.sha256(args.tpm.read_bytes()).hexdigest())]
    genes = panels["panel17_without_TIPIN"]
    if args.brca_full:
        optional_full_cohort([args.brca_full], genes, args.out / "full_BRCA", "all", "BRCA full submitted cohort")
        statuses.append(dict(analysis="full_BRCA", execution="biological_completed", input=str(args.brca_full)))
    else:
        statuses.append(dict(analysis="full_BRCA", execution="blocked_missing_input", input=None,
                             reason="No full-cohort BRCA matrix supplied via --brca-full. This run performs no network request; see a separate access log for acquisition evidence."))
    if args.coad:
        for scope in ("paired", "all"):
            optional_full_cohort([args.coad, args.read], genes, args.out / f"CRC_{scope}", scope,
                                 f"TCGA-COAD + READ {scope}; reconstructed CRC cohort")
        statuses.append(dict(analysis="CRC", execution="biological_completed", input=[str(args.coad), str(args.read)],
                             caveat="Combined COAD+READ is a reconstruction, not established slide cohort identity"))
    else:
        statuses.append(dict(analysis="CRC", execution="blocked_missing_input", input=None,
                             reason="No COAD/READ matrices supplied via --coad and --read. This run performs no network request; see a separate access log for acquisition evidence."))
    (args.out / "execution_status.json").write_text(json.dumps(statuses, indent=2) + "\n")
    manifest = {
        "completed_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "execution_kind": "real_biological_bulk_analysis",
        "bootstrap_patients": args.bootstrap,
        "seed": args.seed,
        "network_requests_performed": False,
        "input_sha256": {str(path): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (args.tpm, args.brca_full, args.coad, args.read) if path is not None},
        "implementation_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
                                  for name in ("execute_bulk_reproduction.py", "analyze_tcga.py", "audit_bulk.py")},
        "target_sha256": {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in sorted(args.targets.glob("slide[679]*")) if path.is_file()},
        "statuses": statuses,
    }
    (args.out / "bulk_execution_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Authoritative biological bulk outputs: {args.out}")


if __name__ == "__main__":
    main()
