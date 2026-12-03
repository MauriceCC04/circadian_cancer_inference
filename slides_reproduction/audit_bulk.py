"""Recompute the deck's paired BRCA targets or compare complete TCGA cohorts."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import squareform
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from analyze_tcga import adjust_bh, load_pairs

SLIDE_6 = {
    "TIMELESS": (1.34, "***"), "CLOCK": (0.23, "**"), "CRY1": (0.07, "ns"),
    "CSNK1D": (0.06, "ns"), "NPAS2": (-0.05, "ns"), "DBP": (-0.15, "ns"),
    "ARNTL": (-0.15, "ns"), "CSNK1E": (-0.17, "**"), "PER3": (-0.78, "***"),
    "PER2": (-1.13, "***"), "RORA": (-0.48, "***"), "NR1D2": (-0.54, "***"),
    "NR1D1": (-0.71, "***"), "RORB": (-0.74, "**"), "PER1": (-2.28, "***"),
}
SLIDE_7 = [
    ("ARNTL", "PER3", .729), ("ARNTL", "CRY2", .595),
    ("ARNTL", "NR1D2", .584), ("ARNTL", "NR1D1", .568),
    ("NPAS2", "TIMELESS", -.542), ("NPAS2", "CSNK1D", -.528),
    ("NPAS2", "CRY2", .522), ("NPAS2", "CSNK1E", -.509),
    ("PER2", "RORB", .471), ("PER2", "CRY2", .468),
]
SLIDE_9 = {"normal": (34.5, 21.9), "tumor": (34.9, 14.8)}


def paired_stats(normal, tumor):
    delta = tumor - normal
    t = stats.ttest_rel(tumor, normal, axis=0).pvalue
    w = stats.wilcoxon(delta, axis=0).pvalue
    return delta.mean(axis=0), t, w


def pca_values(values, scaled):
    matrix = StandardScaler().fit_transform(values) if scaled else values
    return PCA(n_components=2, svd_solver="full").fit(matrix).explained_variance_ratio_ * 100


def correlation_delta(normal, tumor, genes):
    n = pd.DataFrame(normal, columns=genes).corr(method="spearman")
    t = pd.DataFrame(tumor, columns=genes).corr(method="spearman")
    return n, t, t - n


def write_slide_7(normal, tumor, genes, out):
    n, t, delta = correlation_delta(normal, tumor, genes)
    pd.DataFrame([
        dict(gene_a=a, gene_b=b, deck_delta=target, normal_rho=n.loc[a, b],
             tumor_rho=t.loc[a, b], observed_delta=delta.loc[a, b],
             same_direction=bool(np.sign(delta.loc[a, b]) == np.sign(target)))
        for a, b, target in SLIDE_7
    ]).to_csv(out, sep="\t", index=False)


def paired_audit(path, genes, out):
    patients, normal, tumor, normal_selected, tumor_selected, _, tumor_candidates = load_pairs(path, genes)
    panel_17 = np.array([gene != "TIPIN" for gene in genes])
    delta, t, w = paired_stats(normal, tumor)
    t18, w18 = adjust_bh(t), adjust_bh(w)
    w17 = pd.Series(adjust_bh(w[panel_17]), index=np.array(genes)[panel_17])
    raw = pd.read_csv(path, sep="\t", index_col=0).loc[genes]
    normal_columns = [normal_selected[p] for p in patients]
    combinations = itertools.product(*(tumor_candidates[p] for p in patients))
    scenarios, effects, qvalues = [], [], []
    for tumor_columns in combinations:
        candidate = np.log2(raw[list(tumor_columns)].to_numpy().T + 1)
        means, _, wilcoxon = paired_stats(normal, candidate)
        effects.append(means)
        qvalues.append(adjust_bh(wilcoxon[panel_17]))
        for mask, label in [(np.ones(len(genes), bool), "18_listed"), (panel_17, "17_without_TIPIN")]:
            for scaled in (True, False):
                t1, t2 = pca_values(candidate[:, mask], scaled)
                scenarios.append(dict(panel=label, scaled=scaled, tumor_pc1=t1, tumor_pc2=t2))
    effects, qvalues = np.array(effects), np.array(qvalues)
    rows = []
    for i, gene in enumerate(genes):
        slide_effect, stars = SLIDE_6.get(gene, (np.nan, "unlabeled"))
        rows.append(dict(gene=gene, deck_delta=slide_effect, deck_wilcoxon_stars=stars,
                         observed_delta=delta[i], t_q_18=t18[i], wilcoxon_q_18=w18[i],
                         wilcoxon_q_17=w17.get(gene, np.nan),
                         min_delta=effects[:, i].min(), max_delta=effects[:, i].max()))
    pd.DataFrame(rows).to_csv(out / "slide_06.tsv", sep="\t", index=False, float_format="%.8g")
    pca_rows = []
    scenarios = pd.DataFrame(scenarios)
    for mask, label in [(np.ones(len(genes), bool), "18_listed"), (panel_17, "17_without_TIPIN")]:
        for scaled in (True, False):
            for condition, matrix in [("normal", normal), ("tumor", tumor)]:
                pc1, pc2 = pca_values(matrix[:, mask], scaled)
                a, b = SLIDE_9[condition]
                scenario = scenarios.loc[(scenarios.panel == label) & (scenarios.scaled == scaled)]
                variants = scenario[["tumor_pc1", "tumor_pc2"]].to_numpy() if condition == "tumor" else np.array([[pc1, pc2]])
                matches = np.all(np.abs(variants - [a, b]) < .05, axis=1)
                pca_rows.append(dict(panel=label, scaled=scaled, condition=condition,
                                     deck_pc1=a, deck_pc2=b, observed_pc1=pc1, observed_pc2=pc2,
                                     min_pc1=variants[:, 0].min(), max_pc1=variants[:, 0].max(),
                                     min_pc2=variants[:, 1].min(), max_pc2=variants[:, 1].max(),
                                     matches_both_at_deck_precision=int(matches.sum())))
    pd.DataFrame(pca_rows).to_csv(out / "slide_09.tsv", sep="\t", index=False, float_format="%.6f")
    write_slide_7(normal, tumor, genes, out / "slide_07_paired_subset.tsv")
    info = dict(input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                paired_patients=len(patients), normal_samples=len(normal_columns),
                tumor_aliquot_combinations=len(effects),
                default_wilcoxon_hits_18=int((w18 < .05).sum()),
                default_wilcoxon_hits_without_TIPIN=int((w17 < .05).sum()),
                min_wilcoxon_hits_without_TIPIN=int((qvalues < .05).sum(axis=1).min()),
                max_wilcoxon_hits_without_TIPIN=int((qvalues < .05).sum(axis=1).max()),
                CSNK1E_wilcoxon_q_17_min=float(qvalues[:, list(w17.index).index("CSNK1E")].min()))
    (out / "paired_run.json").write_text(json.dumps(info, indent=2) + "\n")


def full_coexpression(paths, genes, out, scope):
    frames = [pd.read_csv(path, sep="\t", index_col=0) for path in paths]
    if any(frame.index.has_duplicates or not set(genes) <= set(frame.index) for frame in frames):
        raise ValueError("A matrix has missing or duplicated gene symbols.")
    raw = pd.concat([frame.loc[genes] for frame in frames], axis=1)
    if raw.columns.has_duplicates:
        raise ValueError("Duplicate sample barcodes across inputs.")
    if not all(re.fullmatch(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-\d{2}[A-Z0-9-]*", s) for s in raw):
        raise ValueError("Use full TCGA sample barcodes with sample type codes.")
    records = pd.DataFrame({"barcode": raw.columns})
    records["patient"] = records.barcode.str[:12]
    records["group"] = records.barcode.str[13:15].map({"01": "tumor", "11": "normal"})
    records = records.dropna().sort_values("barcode")
    if scope == "paired":
        records = records.drop_duplicates(["patient", "group"])
        records = records.loc[records.patient.isin(records.groupby("patient").size().loc[lambda n: n == 2].index)]
    records.to_csv(out / "samples.tsv", sep="\t", index=False)
    groups = {name: raw.loc[:, records.loc[records.group == name, "barcode"]].T.to_numpy(dtype=float)
              for name in ("normal", "tumor")}
    if any(len(x) < 3 or not np.isfinite(x).all() for x in groups.values()):
        raise ValueError("Need at least three finite observations per group.")
    n, t, delta = correlation_delta(groups["normal"], groups["tumor"], genes)
    for label, frame in [("normal", n), ("tumor", t), ("tumor_minus_normal", delta)]:
        frame.to_csv(out / f"{label}_spearman.tsv", sep="\t", float_format="%.6f")
    for label, frame in [("normal", n), ("tumor", t)]:
        distances = np.clip(1 - frame.to_numpy(), 0, 2)
        np.fill_diagonal(distances, 0)
        order = leaves_list(linkage(squareform(distances, checks=False), method="average"))
        names = frame.index[order]
        frame.loc[names, names].to_csv(out / f"{label}_clustered.tsv", sep="\t", float_format="%.6f")
        if label == "tumor":
            delta.loc[names, names].to_csv(out / "tumor_minus_normal_tumor_order.tsv", sep="\t", float_format="%.6f")
    if len(paths) == 1:
        write_slide_7(groups["normal"], groups["tumor"], genes, out / "slide_07_comparison.tsv")
    info = dict(scope=scope, normal_samples=len(groups["normal"]), tumor_samples=len(groups["tumor"]),
                input_sha256={str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in paths})
    (out / "coexpression_run.json").write_text(json.dumps(info, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["paired-brca", "coexpression"])
    parser.add_argument("inputs", nargs="+", type=Path)
    parser.add_argument("--genes", type=Path, default=Path(__file__).with_name("slide_clock_genes.txt"))
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--scope", choices=["all", "paired"], default="all")
    args = parser.parse_args()
    genes = args.genes.read_text().split()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.mode == "paired-brca":
        if len(args.inputs) != 1:
            parser.error("paired-brca accepts one input matrix")
        paired_audit(args.inputs[0], genes, args.out)
    else:
        full_coexpression(args.inputs, genes, args.out, args.scope)


if __name__ == "__main__":
    main()
