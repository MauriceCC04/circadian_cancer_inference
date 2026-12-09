> **Superseded (2026-12-09).** The current status is in [SLIDE_VALIDATION_REPORT.md](SLIDE_VALIDATION_REPORT.md). This file is kept unchanged below as a historical record. Known outdated statements: (1) bulk slides 6–9 *are* reproduced exactly from raw STAR counts (see `bulk_raw_counts/`); the TPM-based discrepancies listed here are explained by that preprocessing difference; (2) biological Census fits *were* executed (30 main, 72 regularisation, 63 HPC control fits; `reproduction_results/review_evidence_20261208/`); (3) Pal, mouse-liver and kinase-peak work exists in the repository and is listed in [SIDE_ANALYSES.md](SIDE_ANALYSES.md).

# Next validation steps for the Buffa presentation

Design and implementation: 2026-12-08. Base: `main` at
`bd91ba5656cbe751937532613e96cccb8bfc1efa`.

**Colab:** use [Circadian_Validation_Colab.ipynb](Circadian_Validation_Colab.ipynb)
and [COLAB_VALIDATION.md](COLAB_VALIDATION.md) for the current CPU validation
workflow. The notebook pins the tested PR #5 source and checks the Drive
filesystem and runtime before writing resumable outputs. The earlier GPU
notebook targets a different continuation and locally patches scientific code.

## Objective and evidence boundary

The next task is to explain the reconstructed phase-distribution results and
determine what they support. A good-looking circular embedding, a malignant–normal
contrast, or a significant cell-level statistic does not establish functional or
disrupted circadian clocks. Keep methodological reconstruction, agreement with
the slides, independent validation, and extensions separate.

This continuation preserves the existing scientific fit engine. `model.py`,
`circular.py`, `cohort.py`, `aggregation.py`, `downstream.py`, and `pipeline.py`
retain their base-commit bytes. Existing main-fit manifests therefore keep their
scientific-code identity. No historical results are overwritten or relabeled.

The preceding conversation reviewed a small `census_audit.zip` of local biological
results, including completed main fits and a completed regularization grid. Those
local outputs are not present in this implementation checkout, and their large
raw inputs are unavailable here. This change supplies commands to verify and
extend that work on the machine holding the frozen data. Software tests and the
new recorded demonstration use explicitly synthetic fixtures. They are not new
biological findings or an independent re-attestation of the earlier archive.

The current feature-intersection reconstruction uses the available gene set
bound to its existing configuration and export. It must not be described as the
authors' complete 50-gene method. Unavailable genes remain unavailable, and the
original cohort and numerical settings remain only partly documented.

## Priorities, claims, and decisions

| Priority | Original claim / slides | Next check | What it can establish | Limit or decision |
|---|---|---|---|---|
| 1 | Cancer versus normal phase distributions, 22–23 | Audit dataset/collection overlap, donor identities, assay composition and panel eligibility | Whether malignancy is algebraically distinguishable from source intercepts; which cells each panel excludes | With no mixed sources, a source-adjusted malignancy coefficient is not identifiable. Extra cells or a batch-correction step cannot supply that comparison. |
| 2 | Uniformity and phase concentration, 10–16 and 22–23 | Finish the existing stratified permutation controls and common/separate fitting check, preserving the completed regularization grid | Whether the descriptive contrast survives a fixed null construction and changes in fitting scope | Three permutations are a targeted diagnostic, not a calibrated biological significance test. |
| 3 | Improvement after panel expansion, 20–21 | Run a fixed-cell 2 × 2 graph-panel/model-panel comparison | Conditional contributions of graph features and fitted genes on identical references and anchors | This controls selection; it does not estimate an isolated causal selection effect. Source and donor mixing remain. |
| 4 | Clock-disruption gradient, 22–23 | Finish within-donor graphs, equal-donor weighting and complete model refits | Sensitivity to donor composition, graph scope and weighting | Donor labels are collection-scoped; these refits do not resolve collection effects or establish independent patient identities. |
| 5 | Expression and peak evidence, 24–25 | Finish donor/gene holdouts with held-out genes absent from graph and model inputs | Out-of-sample coexpression information relative to the implemented training-mean baseline | Positive prediction is not circadian timing. A technical-covariate baseline and timed validation are still needed. |
| 6 | Time validation explicitly proposed as future work, 26 | Prespecify and run the same reconstructed engine on independent timed samples | Collection-time accuracy with registration learned on training samples only | This is future-work validation, not a result claimed as completed by the presentation. Existing PCA-based liver benchmarks do not validate this autoencoder. |

Do not choose the regularization weight, random seed, panel, density bandwidth,
or cohort based on resemblance to the slide or a larger malignant–normal
contrast. Report the full prespecified sensitivity grid, including reversals and
failures. In the existing regularization table, agreement to the *first setting*
means agreement to the initial grid setting after rotation/reflection. It is not
a pairwise seed-stability score or clock-time accuracy.

## Implemented controls

### Source overlap and cell eligibility

`python -m census_cyclops.cohort_audit` verifies the frozen input through the
existing loader, then writes:

- `source_overlap_dataset_id.tsv` and `source_overlap_collection_id.tsv`, with
  cell counts, donor-label counts and mixed-source flags;
- `cohort_audit.json`, including exact design-rank and identifiability diagnostics;
- `donor_identity_review.tsv`, listing collection-scoped donor labels spanning
  datasets for source review, without calling them duplicated cells;
- `source_covariate_counts.tsv`, recording available assay/tissue/disease fields
  and explicitly listing unavailable covariates;
- `panel_eligibility.tsv`, `panel_eligibility_by_source.tsv`, and
  `panel_eligibility_library_depth.tsv`, separating core-eligible, expanded-eligible,
  common, panel-specific and neither-panel cells before any fitting.

The identifiability calculation checks whether the binary malignancy indicator
has any within-source variation, both before and after each panel's eligibility
filter. Filtering can remove the only within-source comparison. A mixed source restores algebraic rank, not
causal identification, sufficient replication, or matching of cell identities.
Dataset and collection IDs describe sources; neither is automatically a sample,
an independent study, or a biological replicate.

Use `--metadata-only` when only verified frozen metadata are available. That mode
does not claim to check expression hashes, embedded axes, or panel eligibility.
Missing frozen metadata still cause an error; counts printed in a slide or a
partial archive are not substituted for observations.

### Fixed-cell graph/model factorial

`python -m census_cyclops.matched_panel` first selects cells with nonzero measured
expression in **both** panels, separately in malignant and pooled normal
populations. Before fitting, it freezes a common ordered reference pool and
deterministic anchor IDs. It builds the following four arms per population:

| Arm | Features used for cosine KNN | Genes used for model fitting |
|---|---|---|
| Core graph / core model | Core panel | Core panel |
| Core graph / expanded model | Core panel | Available expanded panel |
| Expanded graph / core model | Available expanded panel | Core panel |
| Expanded graph / expanded model | Available expanded panel | Available expanded panel |

Within a graph, the two model arms reuse the exact neighbors and averaged
expression. Across graphs, reference cells, anchors and k are identical; the
neighbor identities may change as intended. The full-data default keeps k=50
and the configured anchor cap. An insufficient population fails instead of
silently changing k. The default is the primary configured seed and weight:
eight fits across two populations. Each fit still uses its configured restarts.

Outputs include native-versus-common eligibility counts, complete graph files,
reference/anchor/member/expression hashes, per-arm metrics, signed factorial
contrasts, malignant-minus-normal contrasts, and rotation/reflection-invariant
agreement on matched anchors. These are descriptive conditional contrasts.
The normal population remains heterogeneous, and the population-scoped graphs
still mix donors. This control does not correct those limitations.

`--seed` and `--weight` may be repeated for a prespecified grid. Put a new grid
in a new output directory because its specification differs. `--quick` limits
epochs/restarts and anchor count and is explicitly labeled a diagnostic; it is
not a full biological run and is not used in the commands below.

### Resumable robustness

All six existing robustness suites now save atomic fit checkpoints. Reuse
requires matching configuration, frozen-input provenance, array contents and
axis ordering, scientific and validation code, runtime, model settings, features,
sample weights, and relevant graph identities. Every saved output is verified
against its completion manifest. A changed or missing file fails verification.

`--resume` works on a fresh directory and on an identical interrupted run.
Completed suites can be skipped after their output inventories are verified.
Additional suites can be requested in the same root without losing completed
suites. Tables and status are updated incrementally. A failed or interrupted fit
attempt is preserved under `_incomplete`; the unfinished fit starts again.
This is fit-level recovery, not optimizer-state or minibatch recovery. Pending
suites may need to rebuild their deterministic prepared graphs before loading
completed fit checkpoints; complete suites skip that work.

Older robustness folders did not have these checkpoint records. Do not copy
their models into a new checkpoint directory or manufacture manifests. Preserve
the completed regularization evidence, start the missing suites in a new root,
and accept that unfinished legacy null work cannot be automatically certified
for reuse. Null replicate 0 is the intentional observed baseline; only positive
replicate indices are gene-permutation controls.

The separate biological slide-comparison importer also now requires saved
output hashes and matching per-fit cohort/configuration provenance. This ports
the relevant fix from draft PR #4 without merging its other artifacts. Missing
binary outputs in a small review archive prevent a fully verified import. Hash
verification detects inconsistent bytes; it is not a cryptographic attestation
that a reported analysis was genuinely executed.

## Run on the existing frozen cohort

Use a separate checkout of this validation branch while keeping the original
inputs and outputs where they are. Set paths to the actual completed export,
its availability-bound configuration, and the completed main run. The following
paths are the repository's established conventions, not newly created inputs.
Commands run from `slides_reproduction/`.

```bash
FROZEN="data/census/2025-11-08/frozen_feature_intersection"
CONFIG="data/census/2025-11-08/analysis_feature_intersection.json"
BASELINE="reproduction_results/census_2025-11-08_intersection"
NEXT="reproduction_results/validation_next_20261208"

python -m census_cyclops.cohort_audit \
  --frozen "$FROZEN" --config "$CONFIG" --out "$NEXT/cohort_audit"

python -m census_cyclops.compare_slides \
  --census-results "$BASELINE" --out "$NEXT/slide_comparison"
```

Review `cohort_audit.json` before giving the pooled contrast a biological label.
The audit can finish successfully and still report complete source separation.
The comparison reads and checks saved fits; it does not refit the main pipeline.
The audit and comparison destinations should be new directories.

Finish the fitting-scope and permutation controls first:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m census_cyclops.robustness \
  --frozen "$FROZEN" --config "$CONFIG" --out "$NEXT/robustness" \
  --suite fitting_scope --suite null --resume
```

Run the fixed-cell primary panel control, then add the donor and gene-holdout
suites using the same robustness root and unchanged environment:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m census_cyclops.matched_panel \
  --frozen "$FROZEN" --config "$CONFIG" --out "$NEXT/matched_panel_primary" \
  --resume

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m census_cyclops.robustness \
  --frozen "$FROZEN" --config "$CONFIG" --out "$NEXT/robustness" \
  --suite donor --suite heldout --resume
```

Repeat the same command after interruption. Keep dependencies, code, configuration
and input bytes unchanged beneath resumable outputs. A different runtime or
analysis specification belongs in a new directory. No command above reruns the
main 30-fit pipeline or requests the completed regularization suite.

For the default full settings, fitting scope requires three fits, the null suite
requires 24 fits (six observed plus 18 permuted), donor checks require 22 fits,
and gene/donor holdouts require six fits if all folds are feasible. The primary
matched-panel control adds eight fits. Thus this sequence plans 63 new model
fits, each with the configured restarts. This is a job count, not a runtime or
memory benchmark. KNN preparation at atlas scale can dominate the cost.

If the primary factorial result warrants a prespecified sensitivity grid, run
all configured seeds and selected weights in a separate directory. For example,
three seeds at weights 0, 0.1 and 1 produce 72 factorial fits. Keep all nine
settings in the report; do not select one for the desired conclusion.

### Share compact results

Create a review archive from explicitly named directories after the outputs
exist. This works without attaching count matrices or per-cell phase arrays.

```bash
python -m census_cyclops.review_bundle create \
  --source next="$NEXT" \
  --source baseline="$BASELINE" \
  --out reproduction_results/validation_next_20261208_review.zip

python -m census_cyclops.review_bundle verify \
  reproduction_results/validation_next_20261208_review.zip
```

The archive preserves small text summaries and manifests, inventories omissions,
and checks included bytes. Its caps deliberately exclude large arrays and
compressed cell tables. Omitted files remain listed, and a partial review archive
is never labeled a fully verified biological run. Source files are unchanged.

## Interpretation and subsequent data requirements

Use Kuiper V and the prespecified periodic KDE as complementary descriptive
concentration measures, alongside histogram bin/origin sensitivity and model
diagnostics. Do not rename concentration, synchronization, phase coverage,
oscillation amplitude and functional-clock activity as equivalent properties.
Do not treat overlapping minibulks as independent biological replicates.

A contrast surviving these controls establishes robustness to the particular
controls tested. It can still reflect source, cell identity, treatment, unknown
collection-time distributions, unmeasured technical effects, or a circular
structure unrelated to circadian time. Conversely, a null that retains a contrast
implicates the retained sampling/technical/model structure; it does not identify
one unique biological or technical explanation. The null deliberately changes
cross-gene dependence, per-cell panel sum, graph and fit.

If source overlap is absent, the next *data* acquisition should target a source
containing both comparison groups, with verified donor/sample mappings, assay,
treatment and tissue annotations. A within-patient malignant-versus-nonmalignant
comparison in tumour tissue has a different estimand from malignant-versus-
healthy-normal tissue. Label it explicitly and do not call adjacent or
tumour-associated nonmalignant cells healthy controls without supporting metadata.
Changing the cohort is an independent validation, not exact slide reproduction.

The later timed benchmark must use this reconstructed autoencoder with fixed
hyperparameters and sample-level holdouts. Neighbor graphs may not cross train/test
donors. Learn arbitrary rotation/reflection from training time labels only,
freeze that registration, and evaluate held-out collection time in circular
hours with equal biological-sample weighting. Include nuisance baselines,
stratified whole-sample time-label controls where exchangeability is justified,
and phase-coverage diagnostics. Four collection times cannot establish fine
temporal resolution or continuous oscillation in human breast cancer.
Tempo/scRitmo comparisons and other cancers remain separately labeled extensions.

## Verification and references

The implementation's numerical/unit/integration verification is recorded in
`reproduction_results/validation_next_20261208_software/`. Those files explicitly
identify synthetic execution and distinguish completed software checks from
unperformed biological experiments. Tests can be rerun without Census access:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m unittest discover \
  -s census_cyclops/tests -v
python -m unittest discover -s tests -p 'test_legacy_sampling.py' -v
```

Primary context:

- Buffa, *AI, single-cell data and circadian rhythmicity*, project presentation:
  slides 10–25 define the claims; slide 26 lists proposed future validation.
- [Census duplicate-cell documentation](https://chanzuckerberg.github.io/cellxgene-census/notebooks/api_demo/census_duplicated_cells.html):
  `is_primary_data` is the intended duplicate filter. A cross-dataset donor label
  alone is not evidence that this filter failed.
- [Census feature-presence documentation](https://chanzuckerberg.github.io/cellxgene-census/notebooks/api_demo/census_dataset_presence.html):
  measured feature sets can differ across source datasets; absence must not be
  silently represented as measured zero expression.
- [Anafi et al., CYCLOPS, PNAS 2017](https://doi.org/10.1073/pnas.1619320114):
  the published method used temporally ordered data for validation. Its validation
  does not transfer automatically to this reconstructed single-cell application.

