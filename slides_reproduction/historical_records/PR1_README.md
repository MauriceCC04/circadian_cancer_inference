# TCGA-BRCA slide reproduction: paired clock-gene diagnostics

This is an independent reconstruction of the paired bulk-expression part of
slides 6–9, using the 18-gene panel in `slide_clock_genes.txt`. The checked-in
`data/tcga_brca_tpm.tsv` is a gene-by-sample table of untransformed GDC STAR
`tpm_unstrand` values; its `.provenance.txt` records the download date and
barcodes. If that file exists, you do not need to rerun the R download.

From the `slides_reproduction` directory on macOS:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python analyze_tcga.py --tpm data/tcga_brca_tpm.tsv --out results/tcga_brca --aliquot-sensitivity
open results/tcga_brca/tcga_diagnostics.png
```

If the virtual environment is already activated, start at the analysis
command. The analysis reads the saved TSV, so it needs Python packages but
does not download TCGA again or require R.

Outputs in `results/tcga_brca/`:

| File | Contents |
| --- | --- |
| `tcga_diagnostics.png` | Separate PCA for each condition, paired mean expression differences, and gene-pair coexpression |
| `paired_gene_tests.tsv` | Paired differences and paired t/Wilcoxon tests with BH correction across the 18 genes |
| `paired_samples.tsv` | Patient ID, selected normal/tumor barcodes, and every candidate barcode |
| `coexpression_paired_bootstrap.tsv` | Spearman correlations across paired patients with patient-resampling intervals for their differences |
| `aliquot_sensitivity.tsv` | Ranges over alternate normal/tumor aliquot choices and fraction of combinations passing q < 0.05 |
| `run_info.json` | Inputs, selection rule, package versions, seed and analysis settings |

The patient barcode (first 12 characters) is the independent unit. The input
has 113 normal and 119 tumor columns from 113 paired patients. Four patients
have multiple tumor sample barcodes. By default, the script sorts full
barcodes and chooses the first for each patient and sample type: vial A precedes
B/C; remaining ties are resolved lexically. This is a reproducible convention,
**not** a quality or purity ranking. `--aliquot-choice last` repeats the analysis
with the opposite choice; `--aliquot-choice error` requires manual resolution.
`--aliquot-sensitivity` checks every combination when there are at most 1,000.
The fraction in that file describes barcode choices, not a statistical
probability of a biological effect.

For the checked-in table there are 36 possible choices. The default analysis
finds 12 of 18 genes with paired Wilcoxon BH q < 0.05. Across the 36 choices,
12 genes always pass; `CSNK1E` passes in 15 of 36 choices and is the only
gene whose threshold result changes.

These are tumor-versus-adjacent-normal **bulk expression** comparisons. There
are no verified collection times in this input. Paired expression differences,
PCA shape, and coexpression differences alone cannot establish circadian
phase, rhythmic strength, clock disruption or malignant-cell-specific effects.
The tumor and solid tissue normal columns differ in cell composition as well
as disease state. Use timed independent data and cell-type-resolved analysis
for those questions.

## PowerPoint audit

The [slide-by-slide audit](REPRODUCTION.md) records the numerical comparison
for slides 6–9, the remaining Census figure targets, and commands for the
full BRCA and colorectal co-expression figures. From `slides_reproduction`,
recompute the audit using the checked-in paired TPM matrix:

```bash
python audit_bulk.py paired-brca data/tcga_brca_tpm.tsv --out results/slide_audit
```

## Pal single-cell input checkpoint

For a separate public-cohort pilot, the Pal breast atlas deposits
`SeuratObject_NormEpiSub.rds` (normal epithelium) and
`SeuratObject_TNBCTum.rds` (TNBC tumor epithelium) at
https://doi.org/10.6084/m9.figshare.17058077. Download those two files into
`data/pal/`; the small `df.rds` and `results.rds` in this repository are TCGA
metadata and are not single-cell expression objects. With Seurat installed:

```bash
Rscript export_pal.R inspect data/pal/SeuratObject_NormEpiSub.rds
Rscript export_pal.R inspect data/pal/SeuratObject_TNBCTum.rds
```

The inspection/export script updates legacy Seurat objects in memory for
compatibility with current Seurat; it never replaces the downloaded RDS files.
The inspected objects have 11 normal and 8 TNBC sample labels. The normal
cluster 0 has a luminal-progenitor-like marker pattern (KIT and TNFRSF11A),
cluster 1 has a mature-luminal-like pattern (ESR1/PGR/FOXA1), and cluster 2
has a basal-like pattern (KRT5/ACTA2). Cluster 3 is very small and mixed.
RORB is absent from the normal RNA assay; `pal_clock_genes.txt` explicitly
omits it in **both** groups rather than treating an unmeasured gene as zero.
Clock-gene detection remains sparse (for example DBP is detected in less than
1% of the normal cells). Sample labels are used as donor IDs for these
particular objects because the authors' source code lists one sample per
patient; verify this before applying the exporter to another dataset.

Start with the luminal-progenitor-like normal cells and all author-selected
TNBC tumor epithelial cells. Keep the two exports separate so that each
sample and donor ID is retained:

```bash
Rscript export_pal.R export data/pal/SeuratObject_NormEpiSub.rds data/pal/normal_lp.tsv.gz group group seurat_clusters normal --keep-col seurat_clusters --keep-value 0 --type-label normal_LP --genes pal_clock_genes.txt
Rscript export_pal.R export data/pal/SeuratObject_TNBCTum.rds data/pal/malignant_tnbc.tsv.gz group group seurat_clusters malignant --type-label malignant_TNBC --genes pal_clock_genes.txt
python analyze_single_cell.py --input data/pal/normal_lp.tsv.gz data/pal/malignant_tnbc.tsv.gz --normal-type normal_LP --tumor-type malignant_TNBC --genes pal_clock_genes.txt --out results/pal_lp_tnbc_k0 --k 0
```

After updating the exporter, rerun both R commands if you already created
these files: earlier exports could lack the gzip end marker. The exporter now
closes each gzip stream and atomically replaces the old file before reporting
success.

The initial PCA-angle baseline disables KNN smoothing. Check
`results/pal_lp_tnbc_k0/cells_by_sample.tsv` and `clock_gene_detection.tsv`
before interpreting the plot: two tumor samples have only 54 and 177 cells
before zero-panel filtering, and K=50 would nearly average an entire sample.
Cell capping now uses a separate seed per sample, so comparisons that reuse the
same tumor export analyze the same tumor-cell subset. Rerun prior comparisons
after pulling this fix: earlier runs drew different tumor cells when the
normal reference changed. In `donor_phases.tsv`, within-donor replicate
agreement is blank for donors with only one sample.
Repeat with basal-like and mature-luminal-like normals as separate controls,
and only then evaluate KNN smoothing with adequate cells per sample.
This public pilot does not establish that the same cohort was used in the
original slides, or that its PCA angles measure circadian time.
