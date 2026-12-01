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
Check donor/sample identities, epithelial cluster labels and clock-gene
coverage before exporting or fitting the PCA-angle baseline. This public
pilot does not establish that the same cohort was used in the original slides.
