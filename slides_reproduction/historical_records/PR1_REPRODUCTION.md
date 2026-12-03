# PowerPoint reproduction audit

Target: CronoConfMilanoBuffa.pdf. Slide numbers refer to pages in the supplied PDF.

| Slides | Figure to reproduce | Evidence from the independent run | Inputs still needed |
|---|---|---|---|
| 5–6 | Paired TCGA-BRCA expression, 113 pairs, log2(TPM+1), paired t and Wilcoxon tests with BH correction | 12/18 significant with the 18 stated genes. With TIPIN omitted, as in the PCA loadings, the default is 11/17 and alternate tumor aliquots give 11–12/17. The gene-level results differ. | Exact 17-gene DE list, expression source/release and sample identifiers. Slide 6 shows 15 labeled gene panels and two detached sets of significance stars. |
| 7 | BRCA correlations with 1,113 tumor and 113 normal observations | All ten highlighted correlation differences point in the same direction in the available paired subset of 113 per group. Effect sizes differ. | Full tumor matrix and sample inclusion rule. |
| 8 | Clustered Spearman BRCA and colorectal heatmaps. CRC has 51 observations per group. | Analysis code is ready. Full cohorts could not be downloaded in this workspace. | Full BRCA expression and CRC sample IDs, cohort definition, and pairing rule. Combined COAD and READ is a candidate, not an identified source. |
| 9 | Separate BRCA PCA for 113 normal and 113 tumor samples, with 17 labeled loadings each | The displayed PCA panel is the 18 named genes minus TIPIN. With that panel and each gene standardized within its group, PC1/PC2 are 34.3%/22.1% in normal and 33.8%/10.8% in tumor. Deck values are 34.5%/21.9% and 34.9%/14.8%. None of the 36 available tumor aliquot combinations matches the tumor values under the centered and standardized PCA variants inspected. | Original expression matrix and PCA preprocessing. |
| 12–16 | Modified CYCLOPS with uniformity loss. Slide 14: luminal adaptive secretory precursor 34,284 and hormone-sensing luminal 24,923. Slide 15: lactocyte 763 and luminal progenitor 678. Slide 16: basal-myoepithelial 14,493 and malignant 134,563. | Counts and group labels are reference targets. Independent run pending. | Census release, dataset IDs, cell and donor filters, expression preprocessing, and model settings. |
| 17–19 | Cosine KNN minibulks, k=50, with Nₖ=10,000 labeled in slide 18, then phase estimates and expression curves | Independent run pending. | How neighbors and anchors were selected, cross-sample scope, and which fits share a model. |
| 20–23 | Expanded panel, phase histograms, maximum density and Kuiper comparisons. Malignant density 0.58 and V=0.0964, luminal epithelial density 0.23 and V=0.0609, basal density 0.36 and V=0.0295. | Independent run pending. Slide 21 displays 40 gene labels in the legend. Slide 20 describes a 50-gene input panel. The density and Kuiper statistics give different rankings for basal versus luminal epithelial. | Complete input panel, filtered gene list, histogram bins, exact phase vectors, and Kuiper implementation. |
| 24–25 | Phase-binned expression heatmaps and peak windows | Independent run pending. | Phase alignment, smoothing, binning, row normalization and peak rules. |
| 26 | Summary of the bulk and single-cell analysis | Current outputs support expression differences in paired breast samples. The deck's single-cell figures still need to be rerun. | Reproduce figures first, then assess which conclusions the figures support. |

## Checks using the available matrix

- RORB is approximately −0.74 on slide 6 and −0.220 in the reconstruction. Across 36 available tumor aliquot combinations the mean paired difference ranges from −0.220 to −0.184, assuming the slide's Δ is the mean paired difference on the labeled scale.
- CSNK1E is marked Wilcoxon adjusted p<0.01 on slide 6. The default 17-gene candidate yields q≈0.0519. The lowest across the available choices is q≈0.0231, which can recover significance at 0.05 but cannot recover the slide's threshold.
- Among the ten highlighted co-expression pairs, ARNTL–PER3 changes by +0.758 in the subset versus +0.729 in the deck, and NPAS2–TIMELESS changes by −0.882 versus −0.542. The subset is a comparison using only paired donors and cannot be substituted for the deck's larger tumor cohort.
- The Pal atlas PCA work uses a separate cohort and estimator. Its output is outside this reproduction audit.
- Phase density and Kuiper V measure properties of the inferred angles. The uniformity penalty directly affects that distribution. Overlapping minibulks also share cells, so the nominal Kuiper p-values need to be interpreted in light of the unit of analysis.

## Rerun the analyses

From the repository’s `slides_reproduction` directory, install the Python requirements into an active virtual environment. The checked-in paired matrix is the existing GDC STAR tpm_unstrand export. The commands below recompute the comparisons from that matrix.

```bash
python -m pip install -r requirements.txt
python audit_bulk.py paired-brca data/tcga_brca_tpm.tsv --out results/slide_audit
```

With R, TCGAbiolinks and SummarizedExperiment installed, and access to the GDC, fetch the three open-access project matrices below. Each download caches genome-wide files and may take substantial disk space. The exporter writes the source project, assay and sample barcodes to a sidecar. Retain the sidecars when comparing results.

```bash
Rscript fetch_tcga_cohort.R data/brca.tsv TCGA-BRCA
Rscript fetch_tcga_cohort.R data/coad.tsv TCGA-COAD
Rscript fetch_tcga_cohort.R data/read.tsv TCGA-READ
python audit_bulk.py coexpression data/brca.tsv --out results/brca
python audit_bulk.py coexpression data/coad.tsv data/read.tsv --scope paired --out results/crc_paired
python audit_bulk.py coexpression data/coad.tsv data/read.tsv --out results/crc_all
```

BRCA all includes every available primary-tumor and solid-tissue-normal barcode. The colorectal paired variant selects the first sorted barcode per patient and type, then keeps only patients represented in both groups. The all variant keeps both groups without pairing. Compare sample counts and displayed correlations before treating any cohort as the deck cohort. Clustering uses average linkage on 1 minus Spearman correlation. This distance is an explicit assumption because the slide labels the correlation and linkage, but does not state the clustering distance.

## Census metadata audit for slides 14–16

From `slides_reproduction` on macOS, install Python 3.12 with Homebrew if
needed, then run the Census launcher:

```bash
brew install python@3.12
sh run_census.sh --version stable
```

The launcher uses a dedicated `.venv-census` with Python 3.12. Pip requires a
prebuilt TileDB-SOMA wheel. A Python 3.14 bulk environment on Apple Silicon
attempted to build TileDB-SOMA 2.3.0 from source and failed before querying
Census. You can run the launcher while your bulk environment is active.

This reads cell metadata without downloading expression matrices. Each build
writes `deck_counts.tsv`, `dataset_counts.tsv`, `strata.tsv`, and
`run_info.json` under `results/census_audit/<release_build>/`. Start with the
dataset counts for the 134,563 malignant cell target, then check whether the
same datasets plausibly account for the normal epithelial counts. Matching
counts alone cannot establish that the slide used the same cells.

Repeat `--version` to compare releases, or reuse the build date recorded in
`run_info.json` to rerun an audit. The default query uses exact cell labels and
Census tissue labels `breast` and `mammary gland` and keeps primary
representations. Override the tissue labels with repeated `--tissue` flags.
No disease or assay label is used for inclusion at this stage. The strata
table records those labels for review, including the distinction between an
epithelial annotation and a clinically normal specimen. Dataset-scoped donor
counts cannot identify donors shared across datasets. Missing donor labels
are counted separately. Run alternate queries with a separate `--out`
directory to retain the first results.

Slide 21 digitization gave peak densities of approximately 0.57 for malignant
and 0.25 for luminal epithelial, versus 0.58 and 0.23 on slide 22. The
direction agrees. Slide 23's exact Kuiper statistics require unbinned angles.
Once the metadata audit identifies a defensible cohort, recover the source
sample annotations and compare a documented KNN/CYCLOPS reconstruction
across uniformity weights before interpreting the malignant ranking.
