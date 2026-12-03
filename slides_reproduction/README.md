# Reproduction of the Buffa circadian-transcriptomics presentation

**Latest independent execution:** [EXECUTION_20261203.md](EXECUTION_20261203.md) records the current source verification, 57 passing tests, nine synthetic fits, fresh paired biological and nominal-statistic checks, and the precise missing biological inputs. Changes are on `reproduction/census-execution-20261203`; new outputs are under `reproduction_results/continuation_20261203/`. The fit-code fingerprint is unchanged from the consolidated `main` baseline. Use the commands in that report for this continuation.

**Current continuation:** see [CONTINUATION.md](CONTINUATION.md) for the later Mac biological execution status and [the Colab GPU notebook](Circadian_CYCLOPS_GPU_Continuation.ipynb). The status below is the historical initial execution snapshot; local biological outputs have not been uploaded or independently verified.

**Current scientific status (2026-12-03): paired TCGA-BRCA and printed-statistic
checks executed; the actual Census biological reproduction remains blocked by
missing locally available Census data and this execution environment's network
restrictions.** The new implementation contains a learned circular-bottleneck
autoencoder with uniformity loss. Synthetic execution is kept separately and is
not counted as reproduction of the presentation's cells or conclusions.

Start with [REPRODUCTION_REPORT.md](REPRODUCTION_REPORT.md),
[SLIDE_CHECKLIST.tsv](SLIDE_CHECKLIST.tsv), and
[METHODOLOGY_DIFFERENCES.md](METHODOLOGY_DIFFERENCES.md).

## Dedicated branch and consolidated corrections

The authoritative working branch is `main` in the existing
`MauriceCC04/circadian_cancer_inference` repository. The historical
`reproduction/census-cyclops-20261203` branch remains available. It incorporates the necessary
PR #1 corrections and retains PR #2's historical work. The previous branch heads
and attached PDF checksum are in
`reproduction_specification/repository_provenance.json`.

The authoritative new numerical record is `reproduction_results/`. Existing
`results/`, `deck_validation/`, Pal/PCA and mouse-liver files are historical work;
they do not supply missing Census results. The old PR #1 readme and audit are
preserved under `historical_records/`.

## macOS setup

From your existing repository checkout:

```bash
git fetch origin
git switch main
git pull --ff-only origin main
cd slides_reproduction
brew install python@3.12
python3.12 -m venv .venv-reproduction
source .venv-reproduction/bin/activate
python -m pip install -r requirements-reproduction.txt
```

First preserve any uncommitted local changes before switching branches.
If your existing Python 3.12 Census
environment already has the required dependencies, it can be used instead of
creating another environment. The Census client is pinned to 1.17.0, compatible
with Census 2025-11-08. The numerical model needs NumPy/SciPy, not PyTorch.

Run the numerical and identity checks:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m unittest discover -s census_cyclops/tests -v
python -m unittest discover -s tests -p 'test_legacy_sampling.py' -v
```

The saved final run passed 55 tests (51 Census/model/statistics/integration and
four shared-sampling regressions). The fresh synthetic end-to-end run completed
nine main fits and all six quick diagnostic suites; neither result establishes
biological Census reproduction. See `reproduction_results/validation/`.

To verify the saved workflow files and outputs before rerunning them:

```bash
shasum -a 256 -c MANIFEST.sha256
```

This manifest covers the consolidated workflow, its declared specifications,
the compact paired input and the authoritative `reproduction_results/` record.
It does not certify superseded historical analyses elsewhere in the repository.

## 1. Recompute the available biological bulk results

The checked-in paired TPM table is sufficient. No new GDC download is needed.

```bash
python execute_bulk_reproduction.py
```

Outputs: `reproduction_results/bulk/`, including both 17- and 18-gene panels,
all 36 aliquot combinations, gene tests, patient selection, bootstrap
correlations, clustered heatmaps, PCA scores/loadings/variance and slide
comparisons. See [BULK_EXECUTION.md](BULK_EXECUTION.md).

## 2. Recover and freeze the Census cohort BEFORE fitting

The fixed release and explicit reconstruction rules are in
`census_cyclops/census_cohort.json`. The recovery query saves actual observations
and dataset versions, not just totals. It queries the nine distinct cell labels
behind the ten slide-23 populations; pooled epithelium is a derived union.

```bash
python -m census_cyclops.cohort metadata \
  --out data/census/2025-11-08/metadata

python -m census_cyclops.cohort freeze \
  --metadata data/census/2025-11-08/metadata \
  --out data/census/2025-11-08/frozen

python -m census_cyclops.cohort export \
  --frozen data/census/2025-11-08/frozen \
  --genes census_cyclops/export_genes.json \
  --feature-overrides census_cyclops/feature_overrides.json

python -m census_cyclops.cohort verify \
  --frozen data/census/2025-11-08/frozen
```

These commands must succeed before the biological model can run. The metadata
and frozen outputs contain dataset/collection/version IDs, cell IDs, donor
labels, disease/assay/tissue fields, inclusion/exclusion reasons and hashes.
Sample IDs are left unknown unless a verified source crosswalk supplies them.
No cells are discarded to reproduce a target count.

The primary reconstruction uses healthy-normal disease labels for the eight
nonmalignant populations, malignant annotation for cancer, primary data, and
the explicitly declared 10x 3'/5' UMI assay families. These are reconstruction
assumptions, not recovered author filters. Metadata from excluded assays and
disease strata remain available for provenance review. Collection-scoped donor
labels do not prove identity reconciliation across unrelated collections.

Counts are exported for the 41-gene union needed for the documented panels and
windows. Counts are normalized by **all-gene** `raw_sum`, never the panel sum.
Ambiguous gene symbols and absent/unavailable dataset features stop the default
export; they are not converted into measured zeros.

### Explicit availability sensitivity, only if required

If the strict export stops because one or more requested genes are unavailable
in a source dataset, the following creates a separate, documented common-feature
sensitivity. It does not repair the missing original 50-gene list.

```bash
python -m census_cyclops.cohort export \
  --frozen data/census/2025-11-08/frozen \
  --genes census_cyclops/export_genes.json \
  --feature-overrides census_cyclops/feature_overrides.json \
  --missing-measurement drop-features \
  --out data/census/2025-11-08/frozen_feature_intersection

python -m census_cyclops.configuration \
  --frozen data/census/2025-11-08/frozen_feature_intersection \
  --out data/census/2025-11-08/analysis_feature_intersection.json
```

Use those new frozen/config paths and a separate output directory in subsequent
commands. All unavailable features remain listed. A missing window gene retains
an unavailable status row; it does not receive an invented trajectory or window.

## 3. Run all three actual CYCLOPS reconstruction stages

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m census_cyclops.pipeline \
  --frozen data/census/2025-11-08/frozen \
  --config census_cyclops/analysis_config.json \
  --out reproduction_results/census_2025-11-08 \
  --resume
```

The stages are:

1. `core_single_cell`: the 17 visible single-cell genes, with no minibulking.
2. `core_minibulk`: the same genes after cosine KNN, k=50.
3. `expanded_minibulk`: the 40 recoverable expanded genes after cosine KNN.

Every eligible malignant, pooled epithelial and individual target population is
run. The original 50-feature training set remains unknown; ten names are not
invented. The textual 18-gene core panel is a separate sensitivity.

The default model uses 200 epochs, three random starts, batch size 256, Adam
learning rate 0.003, uniformity weight 0.1 and temperature 2. These are fixed,
declared reconstruction choices. Model selection uses the full stated objective
on a fixed label-free training subset, not slide agreement. Original numerical
settings were not disclosed.

Each population folder preserves input identities, expression arrays, neighbor
membership and overlap diagnostics, model weights, training losses, validity
masks/radii, phase vectors, histograms, KDEs, circular metrics, expression curves,
row-normalized heatmaps and all 21 named high-expression-window entries. The
phase origin and direction are arbitrary; a 0-24 axis is a relative coordinate,
not a validated collection time. A code fingerprint prevents silently resuming
a different implementation into a previous result directory.

## 4. Run the bounded scientific checks

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m census_cyclops.robustness \
  --frozen data/census/2025-11-08/frozen \
  --config census_cyclops/analysis_config.json \
  --out reproduction_results/census_2025-11-08_robustness
```

This changes regularization weights and initializations, compares common and
separate fitting, rebuilds graphs and refits under dataset/donor/cell-type/depth
stratified gene permutations, evaluates within-donor neighborhoods and equal
donor contributions, propagates donor resampling through model refits, and holds
genes out of both the graph and model while holding donors out of fitting.
Nominal cell-angle p-values are never converted into biological significance.
Twenty donor refits provide exploratory sensitivity quantiles, not a calibrated
confidence interval. No timed-data or alternative circadian-method program is
silently substituted for these checks.

To run one module, use `--suite regularization`, `--suite null`, `--suite
fitting_scope`, `--suite donor`, `--suite heldout`, or `--suite core_panel`.
`--quick` is an explicitly labeled short diagnostic; it is not the full planned
robustness grid.

## 5. Compare against the printed slide targets

```bash
python -m census_cyclops.compare_slides \
  --out reproduction_results/slide_statistics
```

After biological fits exist, add `--census-results
reproduction_results/census_2025-11-08` to produce the numerical comparisons.
Absolute window shifts are not evaluated without a justified common phase
registration; relative total window span and segment count are distinguishable
from an aligned clock-time comparison.

## Synthetic integration check

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m census_cyclops.synthetic_validation \
  --out reproduction_results/synthetic_local
```

The fixture has artificial cell-type/donor labels, explicit synthetic provenance
and known phase used only for evaluation. All figures say **SYNTHETIC**. Its
execution demonstrates that the implementation produces the specified output
types; it establishes no result about the human Census cohort.

## Full BRCA and CRC, when GDC access is available

If necessary, install R and its required packages:

```bash
brew install r
Rscript -e 'if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager", repos="https://cloud.r-project.org"); BiocManager::install(c("TCGAbiolinks", "SummarizedExperiment"), ask=FALSE, update=FALSE)'
Rscript fetch_tcga_cohort.R data/brca.tsv TCGA-BRCA
Rscript fetch_tcga_cohort.R data/coad.tsv TCGA-COAD
Rscript fetch_tcga_cohort.R data/read.tsv TCGA-READ
python execute_bulk_reproduction.py \
  --brca-full data/brca.tsv --coad data/coad.tsv --read data/read.tsv
```

The additional result folders are `full_BRCA/`, `CRC_paired/` and `CRC_all/`.
Retain the download provenance sidecars. Do not equate 51 normal CRC barcodes
with 51 verified patient pairs, and do not adjust inclusion to force that count.
