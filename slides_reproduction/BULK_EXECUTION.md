> **Superseded (2026-12-09).** The current status is in [SLIDE_VALIDATION_REPORT.md](SLIDE_VALIDATION_REPORT.md). This file is kept unchanged below as a historical record. Known outdated statements: (1) bulk slides 6–9 *are* reproduced exactly from raw STAR counts (see `bulk_raw_counts/`); the TPM-based discrepancies listed here are explained by that preprocessing difference; (2) biological Census fits *were* executed (30 main, 72 regularisation, 63 HPC control fits; `reproduction_results/review_evidence_20261208/`); (3) Pal, mouse-liver and kinase-peak work exists in the repository and is listed in [SIDE_ANALYSES.md](SIDE_ANALYSES.md).

# Bulk reproduction execution record

Executed 2026-12-03. Authoritative outputs for this reconstruction are under
`reproduction_results/bulk/`. Historical `results/` and `deck_validation/`
outputs are preserved but do not enter this reproduction record.

## Executed biological input and methods

The committed `data/tcga_brca_tpm.tsv` contains 18 genes and 232 sample columns:
113 adjacent-normal and 119 tumor samples from 113 paired patients. Its SHA-256
is `1a274ed2a4b74f8df3e79d434f251207be6ca7118649a84712c728c06cf0aa4a`.
The source `.provenance.txt` remains beside the matrix. Each patient contributes
one normal and one primary tumor to the paired analysis, selected by sorted
full barcode. Four patients have multiple tumor candidates; all 36 possible
combinations were executed. Barcode order is a reproducible convention, not a
quality or purity score.

The 17-gene panel is the slide-5 list with TIPIN removed, matching the plotted
bulk correlation/PCA labels. The complete 18-gene textual panel is a separate
declared sensitivity analysis. Neither panel is selected by agreement with
the numerical targets. Expression uses `log2(TPM + 1)`; paired t and Wilcoxon
tests use BH correction across the specified complete panel. Coexpression is
Spearman correlation across patients; a paired patient bootstrap with 200
resamples and seed 321 supplies descriptive uncertainty intervals. PCA is fit
separately by condition after gene-wise standardization. Centered-only PCA is
also evaluated as a declared preprocessing sensitivity. PCA signs are fixed
using RORA for PC1 and PER2 for PC2; sign does not affect explained variance.

Hierarchical heatmaps use average linkage on `1 - Spearman rho`, an explicit
reconstruction because the slide does not state its clustering distance.
The normal and tumor matrices are ordered separately, and the difference
matrix uses the tumor order. Full correlation matrices, linkage tables,
component coefficients and patient PCA scores are saved alongside the figures.

## Numerical results and direct comparisons

| Target | Presentation | Executed result | Assessment |
|---|---|---|---|
| Paired patient count | 113 | 113 | Recovered |
| Significant DE genes | 12/17 | 11/17 default; 11-12/17 over 36 choices | Not recovered under the default selection |
| Full textual panel | 18 names although heading says 17 | 12/18 default; 12-13/18 over 36 choices | Separate panel result, not a substitute for 12/17 |
| CSNK1E mean paired difference | -0.17 | -0.128083 | Not recovered |
| CSNK1E Wilcoxon BH q | <0.01 | 0.051887 for 17 genes | Not recovered |
| CSNK1E choice sensitivity | Not reported | q ranges 0.023089-0.124443; 11/36 choices pass 0.05 for 17 genes | No available choice reaches the printed q<0.01 |
| CSNK1E significance under 18 genes | Not a uniquely identified slide panel | 15/36 choices pass 0.05 | Distinguish this from the 17-gene count |
| RORB mean paired difference | -0.74 | -0.220054; range -0.220054 to -0.183851 | Not recovered across available choices |
| RORB Wilcoxon BH q | <0.01 | 0.014902; all choices remain >0.01 | Nominal 0.05 significance recovered, printed category not recovered |
| Normal PC1/PC2 | 34.5% / 21.9% | 34.285531% / 22.105922% for 17 genes | Close, but not equal at printed precision |
| Tumor PC1/PC2 | 34.9% / 14.8% | 33.815723% / 10.817021% for 17 genes | Material discrepancy, especially PC2 |
| Ten highlighted correlation-change directions | Ten signs shown | All 10 signs recovered in the paired subset | Directional agreement; the slide uses a larger tumor cohort |

No one of the 36 available tumor choices reproduces both tumor PCA percentages
at the slide's one-decimal precision under either fixed panel and either
standardized or centered-only PCA. The 15 visible slide-6 effect estimates do
not individually match to their displayed two-decimal precision under the
default selection. These discrepancies cannot be removed by calling a different
BH panel the same analysis. The slide only visibly contains 15 gene panels, so
the reported 12/17 cannot be verified solely by counting its visible panels.

The approximate visual loading-order targets are compared in
`pca_loading_rank_comparison.tsv`. Sign-invariant absolute Spearman agreement
with the slide's PC1 loading order is 0.463235 in normal and 0.867647 in tumor.
Numerical slide loadings are not printed and therefore cannot be compared
exactly. The reproduced normal PCA variance being close does not establish
identity of its gene loadings.

As examples of correlation discrepancies, ARNTL-PER3 changes by +0.757976 in
the paired subset versus +0.729 in the slide; NPAS2-TIMELESS changes by -0.881571
versus -0.542. The complete ten-pair comparison preserves each printed normal
and tumor correlation. These are cohort-mismatched descriptive comparisons;
they do not close the full-cohort reproduction.

## Full BRCA and CRC: implementation available, biological execution blocked

The inspected `main`, PR #1 and PR #2 current file trees contain the paired
BRCA matrix and the paired GDC cache, but no complete full-cohort BRCA or CRC
expression exports and no complete historical output checkpoint for these
analyses. A targeted GitHub history request stalled and was stopped; this is a
technical access failure and does not prove that no historical checkpoint
exists elsewhere. The host's direct GDC request returned HTTP 403 under its
network restrictions. No additional biological full-cohort run is claimed.

The previously reported all-ten BRCA signs and 108/135 CRC signs with rank
correlation near 0.83 are historical statements from the task brief. They are
not relabeled as newly executed results here. The original deck also conflicts
internally: slide 4 reports 1,111 breast tumors, whereas slides 7-8 report 1,113.
Consequently 1,111 cannot by itself diagnose a reproduction error. Slide 8's
51-per-group CRC cohort is not identified by counts alone; combining TCGA-COAD
and TCGA-READ is an explicit reconstruction, and available counts must be
reported without selecting samples to force 51.

The runner supports the original corrected full-cohort exporter and produces
numerical matrices and clustered heatmaps when the inputs are available. It
records `blocked_missing_input` otherwise. For scope `all`, it retains all
submitted primary-tumor and solid-tissue-normal barcodes as descriptive
observations; for CRC scope `paired`, it selects one barcode per patient and
condition and retains matched patients. No cell-level or aliquot-level
independent-replicate inference is inferred from those sample counts.

## Repository corrections and verification

PR #1's corrected `analyze_tcga.py`, `audit_bulk.py`, `fetch_tcga_cohort.R`,
`export_pal.R` and `pal_clock_genes.txt` were consolidated with PR #2. The
shared `cap_by_sample` now uses an independent SHA-256-derived RNG for each
sample, sorts candidates by stable cell ID and returns a stable identity order.
PR #2's optional `neighbor_features` and reference-projection helpers are
retained. A single-sample donor's replicate-agreement field is blank, restoring
PR #1's correction. The Pal exporter retains atomic, correctly closed gzip
output. The R export was inspected, not executed here.

Four synthetic regression tests passed: all 500 selected malignant cells remain
identical when the normal reference changes; row permutation and duplicate
dataframe indices do not affect selection; small samples are retained and
unrelated populations are inert; duplicate cell identities are rejected.
These are implementation checks, not Census biological runs. No Pal/PCA
analysis was developed or rerun as a replacement for CYCLOPS.

The 17-gene clustered heatmap and PCA/loading figure were visually inspected:
axes and gene names are legible, with no clipping or omitted panels. All
numerical results above came from executed biological analyses; original
targets come from the attached PDF as transcribed in
`reproduction_specification/`.

## Exact local commands

From the checked-out repository root, after switching to the dedicated
reproduction branch documented in the top-level instructions:

```bash
cd slides_reproduction
python3.12 -m venv .venv-reproduction
source .venv-reproduction/bin/activate
python -m pip install -r requirements.txt
python execute_bulk_reproduction.py
python -m unittest discover -s tests -p 'test_legacy_sampling.py' -v
open reproduction_results/bulk/panel17_without_TIPIN/pca_loadings_and_scores.png
```

If the venv already exists, activate it and start with the run command.
This paired workflow requires no R or new TCGA download. Its output folders
are `panel17_without_TIPIN/`, `panel18_listed/`, `slide_comparison/` and
`execution_status.json` under `reproduction_results/bulk/`.

For missing full cohorts, on a machine with GDC access:

```bash
Rscript -e 'if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager", repos="https://cloud.r-project.org"); BiocManager::install(c("TCGAbiolinks", "SummarizedExperiment"))'
Rscript fetch_tcga_cohort.R data/brca.tsv TCGA-BRCA
Rscript fetch_tcga_cohort.R data/coad.tsv TCGA-COAD
Rscript fetch_tcga_cohort.R data/read.tsv TCGA-READ
python execute_bulk_reproduction.py --brca-full data/brca.tsv --coad data/coad.tsv --read data/read.tsv
```

Additional outputs then appear in `full_BRCA/`, `CRC_paired/` and `CRC_all/`.
Keep the downloaded matrix provenance sidecars. Do not equate completion of
the exporter with completion of the independent result comparison.

## Scientific conclusion for the executed bulk analyses

These results support differences in circadian-associated gene expression and
coexpression between paired bulk tumor and adjacent-normal tissue. They do
not establish phase, rhythmicity, synchronization or malignant-cell-specific
clock disruption, because the bulk input has no verified collection times and
the tissues can differ in cellular composition. Several exact numerical
claims remain unreproduced even after the implemented pairing correction and
complete available aliquot sensitivity. Full-cohort and CRC conclusions
remain blocked pending their actual expression inputs and cohort definitions.
