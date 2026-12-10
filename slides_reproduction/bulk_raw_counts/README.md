# Bulk slides 6–9 from raw STAR counts

`raw_count_check.py` rebuilds 17/18-gene matrices from the committed GDC `augmented_star_gene_counts` files
(`../data/GDCdata/`, GENCODE v36). It identifies each file's barcode by matching TPM to `../data/tcga_brca_tpm.tsv`,
then compares three recipes:

- `raw_counts`: log2(unstranded count + 1), the recipe that reproduces the slides.
- `size_factor`: DESeq2-style median-of-ratios normalisation.
- `tpm`: the repository's earlier recipe.

Run from `slides_reproduction/` (about 35 s, no network):

```
python bulk_raw_counts/raw_count_check.py --out bulk_raw_counts/outputs
```

Key outputs (`outputs/`):

| File | Content |
|---|---|
| `summary.json` | Headline numbers: slide-6 match, slide-7/8 normal matrices, antiphase correlations |
| `slide6_*.tsv` | Paired DE for every recipe × 36 aliquot choices × 17/18 panels; scenario-29 comparison with the slide |
| `slide7_normal_pearson_raw_counts.tsv`, `slide8_normal_spearman_raw_counts.tsv` | Reproduced normal matrices |
| `depth_dependence.tsv` | Gene–depth correlation, mean co-expression, PCA and PC1–depth correlation per recipe |
| `coexpression_delta_by_recipe.tsv` | Tumor − normal Δ vs slide Δ; sign agreement of the top 10 pairs |
| `antiphase_pairs_by_recipe.tsv` | ARNTL vs NR1D1/NR1D2/DBP/PER3 correlations (expected negative in a functioning clock) |

`slide_mats.py` holds the slide 7/8 matrices transcribed from 300–400 dpi renders, with up to ±0.01 reading error.

`recorded_20261208/` holds logs from the 2026-12-08 exploration (recipe search and the cBioPortal full-cohort checks).
Those used downloaded RSEM matrices that are not committed. Their checksums are in `downloaded_data_sha256.txt`.
They are recorded evidence, not rerun here.
