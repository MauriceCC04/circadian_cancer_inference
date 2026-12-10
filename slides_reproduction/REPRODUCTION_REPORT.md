> **Superseded (2026-12-09).** The current status is in [SLIDE_VALIDATION_REPORT.md](SLIDE_VALIDATION_REPORT.md). This file is kept unchanged below as a historical record. Known outdated statements: (1) bulk slides 6–9 *are* reproduced exactly from raw STAR counts (see `bulk_raw_counts/`); the TPM-based discrepancies listed here are explained by that preprocessing difference; (2) biological Census fits *were* executed (30 main, 72 regularisation, 63 HPC control fits; `reproduction_results/review_evidence_20261208/`); (3) Pal, mouse-liver and kinase-peak work exists in the repository and is listed in [SIDE_ANALYSES.md](SIDE_ANALYSES.md).

# Independent reproduction of the circadian-transcriptomics presentation

**Historical initial report.** The current independent execution and the newly attached `(2).pdf` verification are documented in [EXECUTION_20261203.md](EXECUTION_20261203.md). Its new output record supersedes the earlier numerical record for checks rerun in that continuation. Biological Census execution remains unverified.

**Date:** 2026-12-03. **Target:** the supplied 28-page `CronoConfMilanoBuffa(1).pdf`.
**Repository branch:** `reproduction/census-cyclops-20261203`.

## Scientific verdict and execution boundary

The paired TCGA-BRCA analysis was executed on the committed biological matrix.
It supports differences in circadian-associated gene expression and
coexpression, while leaving material discrepancies in the presentation's
gene-level effects, significance categories and tumor PCA. The printed Kuiper
table contains strong numerical evidence of an incorrect tail calculation.
The proposed normal-cell hierarchy also changes substantially with the chosen
concentration statistic.

The new central pipeline provides commands to recover and freeze Census
observations, export verified raw counts, construct cosine KNN minibulks, and
train a learned circular autoencoder with the described uniformity loss. It
produces phase distributions, trajectories, heatmaps and all 21 gene windows.
Mathematical checks and end-to-end synthetic runs exercise its computational
behavior. **No actual biological Census model was fitted in this environment.**
Thus the malignant-versus-normal phase distributions, the expanded-panel result
and the functional/arrested-clock interpretation remain unreproduced.
Implementation and synthetic execution are not marked as completion of those
analytical slides.

Final verification passed **55 tests** (51 Census/model/statistics/integration
tests and four shared-sampling regressions), with no failures or skipped tests.
The fresh synthetic run completed all **nine** requested stage/population fits
and all **six** short diagnostic suites without a blocked check. These use
1,620 artificial cells and zero cells from the presentation's Census cohort.
The exact records are in `reproduction_results/validation/` and
`reproduction_results/synthetic/SYNTHETIC_EXECUTION.json`.

There are two distinct limitations. First, the original cohort membership,
complete training panels and numerical settings are not disclosed in the slides
or available branch heads. Those omissions prevent an exact reproduction even
with unrestricted compute. Second, this execution host returned HTTP 403 for the
Census release endpoint, PyPI and the GDC API. Optional Census dependencies and
biological inputs were therefore unavailable locally. That is a technical access
failure, **not evidence that the public datasets are irrecoverable**. Exact Mac
commands are in [README.md](README.md).

## What was recovered from the complete presentation

All 28 pages were rendered and visually inspected. Native embedded images were
examined where figure text was small. The final two pages contain acknowledgements
and promotional material, not additional methods. The complete transcription is
in [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md).

The presentation is internally inconsistent in several places:

| Item | Directly observed in the supplied slides | Implication |
| --- | --- | --- |
| Textual core panel | Slide 5 says 17 genes but lists 18 | The correction family and input feature set are ambiguous |
| Bulk plotted panel | Slides 7/9 display 17 names, excluding TIPIN | Both 17/18 variants must remain distinguishable |
| Single-cell plotted panel | Core legends display 17 names, excluding ARNTL and retaining TIPIN | These legends identify plotted genes, not necessarily every training feature |
| Expanded panel | Slide 20 says 50; slide 21 exposes 40 names | Ten training features cannot be invented |
| Differential-expression panels | Slide 6 contains 15 visible genes and two detached star annotations | CRY2/NFIL3 original gene-level plots are absent, despite the 12/17 claim |
| BRCA tumor count | Slide 4 says 1,111; slides 7/8 say 1,113 | A count of 1,111 is not automatically inconsistent with the entire deck |
| Small normal populations | Raw lactocyte/progenitor counts 763/678 become 734/670 in slide 23 | The filtering reason remains unknown |
| Six printed raw counts | Their sum is 209,704, but other slides include additional populations | This sum is not the full universe of all plotted cell populations |
| R and polar arrows | R is undefined; the arrow legend explicitly scales length by Kuiper V | Original R, mean resultant length and arrow length cannot be equated |

The source inspection also resolved accession errors without selecting another
cohort. GSE161529 is the Pal single-cell resource; GSE161892 is the separate Pal
sorted-cell bulk resource; GSE176078 is the Wu single-cell resource. GSE132465
and GSE144735 are the original Korean and Belgian Lee 2020 cohorts. GSE146771
belongs to Zhang 2020, and GSE200997 to Khaliq, *Genome Biology* (2022). These
corrections identify public resources; they do not establish which observations
the presentation selected from Census. Primary links and exact limitations are
in [DATASET_ACCESSION_CORRECTIONS.md](reproduction_specification/DATASET_ACCESSION_CORRECTIONS.md).

## Repository consolidation

The available branch heads confirm the starting problem: PR #1 and PR #2 branch
separately from `main`. PR #2 did not inherit the corrected pairing and export
behavior. The new workflow restores PR #1's patient/aliquot selection,
`export_pal.R` stream/atomic-export fixes and useful audit/export code while
retaining PR #2's relevant shared helper extensions. Historical alternative work
is retained but is not used as Census reproduction evidence.

The sampling helper now draws independently for each sample from candidates
sorted by stable cell identity. Selection is invariant to unrelated normal
populations, row order and duplicate dataframe indices. The regression with
500 selected malignant cells retains **500/500** when the normal reference
changes. This repair is global in the shared helper; it is not restricted to
one later comparison.

All authoritative new outputs live under `reproduction_results/`. Historical
numerical summaries that could not be revalidated are excluded from this record.
The current branch trees contain the compact paired BRCA matrix and its
provenance; complete full-BRCA, CRC and Census expression checkpoints were not
found there. A targeted history request stalled and was stopped. We do not
claim an exhaustive historical search or that those files never existed.

## Executed paired BRCA results: slides 4-9

### Data and analysis

The input is the committed 18-gene GDC STAR `tpm_unstrand` matrix, with 113 normal
and 119 tumor columns from 113 paired patients. The default chooses the first
sorted full barcode for each patient/type. Four patients have multiple tumor
candidates, yielding 36 possible combinations. All combinations were evaluated.
The reported difference is the mean within-patient tumor-minus-normal difference
in `log2(TPM+1)`. Paired t and Wilcoxon tests and BH adjustment are saved for
both declared panel families.

### Direct numerical comparison

| Result | Presentation | Executed independent result |
| --- | ---: | ---: |
| Significant genes, plotted 17-gene family | 12/17 | **11/17** by default; 11-12 across aliquot choices |
| Significant genes, textual 18-gene family | Not a consistent 18-gene claim | **12/18** by default; 12-13 across choices |
| CSNK1E mean paired difference | -0.17 | **-0.128083** |
| CSNK1E Wilcoxon BH q, 17-gene family | q < 0.01 | **0.051887**; range 0.023089-0.124443 |
| RORB mean paired difference | -0.74 | **-0.220054**; range -0.220054 to -0.183851 |
| RORB Wilcoxon BH q, 17-gene family | q < 0.01 | **0.014902**; range 0.014902-0.035296 |
| Normal PCA PC1/PC2 | 34.5%/21.9% | **34.285531%/22.105922%** |
| Tumor PCA PC1/PC2 | 34.9%/14.8% | **33.815723%/10.817021%** |

Rerunning both correction families resolves an important numerical distinction.
CSNK1E reaches q < 0.05 in **11/36** choices for the 17-gene panel and **15/36** for
the 18-gene panel. The historical 15/36 number cannot be attached to the 17-gene
result. These fractions describe alternative barcode selections, not biological
probabilities.

Neither gene reaches the printed q < 0.01 under any available aliquot choice
for the 17-gene panel. RORB's printed effect of -0.74 also remains outside the
observed range. No available combination matches both tumor PCA
percentages at slide precision across the fixed 17/18-gene, standardized and
centered-only variants. These bounded sensitivities do not identify the original
input matrix or justify choosing a favorable preprocessing variant.

The directions of all ten highlighted correlation changes are also recovered
in the 113-per-group paired subset. Full Spearman matrices, patient bootstrap
intervals, average-linkage heatmaps, linkage tables, scores, loadings and
explained variance are saved. The approximate PC1 loading-order comparisons
also remain imperfect: the sign-invariant absolute rank correlations with the
slide's visual order are 0.463 in normal and 0.868 in tumor. Numeric slide
loadings are not available. The larger tumor cohort in the slide is a different
sample set; this paired result is not described as its reproduction.

### What remains blocked in bulk

Full-cohort BRCA and CRC were not executed here. Their complete matrices and
historical output checkpoints were absent from the inspected branch heads;
GDC access was blocked. The implementation and exact export/analysis commands
are preserved. The combined COAD/READ paired and all-sample variants explicitly
report their actual sample IDs and counts. We do not reproduce the slide's 51
per group by adding or removing samples arbitrarily.

**Bulk assessment:** approximate biological reproduction with unresolved
numerical discrepancies. Expression and coexpression differences are supported
in the available paired cohort. Untimed bulk RNA, changing cell composition,
PCA shape and correlation changes do not independently establish malignant-cell
circadian phase, oscillatory amplitude, synchronization or functional clock loss.

## The implemented Census-to-CYCLOPS reconstruction: slides 10-21

### Cohort and feature freeze

The reconstruction pins Census 2025-11-08 and records the exact query, observations,
source dataset versions and inclusion/exclusion reasons. It uses primary human
breast/mammary data, nine directly named leaf annotations, a healthy-normal
disease-token rule for the eight nonmalignant groups, malignant annotation for
cancer, and documented 10x 3'/5' UMI assay families. The pooled epithelial
population is a union of selected normal cells, not duplicate rows in the input
manifest. These rules are declared approximations because the author's filters
are unknown.

The exporter retains whole-transcriptome `raw_sum`, joins by fixed cell/feature
IDs and checks source-feature presence. It distinguishes missing/ambiguous genes
from observed zeros. The primary export stops on unsafe mappings or unavailable
features. A separately declared common-feature intersection can be run as an
availability sensitivity, with all dropped genes and unavailable windows
retained in the record. It cannot supply the unidentified ten expanded genes.

Hashes bind the cohort, expression matrix, row/feature identity, configuration
and implementation before model fitting. Completed-fit markers bind output
hashes; stale or incompatible outputs cannot be silently resumed. An unknown
donor or sample is not replaced with a dataset ID. Collection-scoped donor
labels remain an imperfect biological identity resolution across source cohorts.

### Actual learned model

The implemented mapping is an affine encoder to two coordinates, exact unit-circle
normalization, and an affine decoder trained by reconstruction. The angle of the
learned circular bottleneck is the output. It does not derive phases from PCA
scores. The objective combines standardized-feature mean squared reconstruction
error with the slide's log pairwise Gaussian uniformity objective, using
off-diagonal pairs, explicit temperature and explicit loss weight.

The original author README supports the linear/circular architecture and
documents seed filtering, relative-dispersion scaling, SVD/eigengene reduction
and multiple starts. The original Julia program tree could not be retrieved
through the stalled source request. We do not claim to have translated or
executed that program. Direct log-normalized gene inputs, training-only weighted
standardization, Adam and the chosen training schedule are documented departures
or approximations to missing slide settings.

The primary configuration uses 200 epochs, three starts, batch 256, learning
rate 0.003, uniformity weight 0.1 and temperature 2. Checkpoint selection uses one
fixed label-free training subset of at most 512 rows. Full-input reconstruction
loss and subset objective are separate diagnostics. Rank-deficient/constant
training data are rejected; undefined latent radii have invalid masks and NaN
phases instead of a fabricated zero-angle observation.

### Three stages and downstream products

The workflow runs core 17 single cells, core 17 cosine-KNN minibulks, and
expanded 40 cosine-KNN minibulks. `Nk=10000` is reconstructed as a cap on distinct
anchors, with all eligible population cells retained as potential neighbors.
The default mean includes the anchor itself and averages log-normalized
expression. Exact neighbor membership, effective k, reference-cell reuse,
overlap, unique averaged profiles and donor mixing are saved. The default fails
when a group has fewer than 50 eligible cells; an explicit reduced-k sensitivity
records degeneration.

Every fit produces phase vectors, histograms, polar plots, fixed-bandwidth
periodic densities, defined mean resultant length, Kuiper V, full gene-expression
trajectories and row-normalized heatmaps. All 21 window genes remain represented.
High-expression intervals are every connected bin region at or above 0.75 of a
gene's own normalized range. Coordinates of the smoothed profile's peak bins are
reported separately; they are not fitted harmonic peaks. Missing/constant profiles
do not receive invented windows.

The primary density estimator has 36 equal bins; periodic von Mises KDE uses κ = 8.
Bin-count and origin sensitivity are saved. Expression trajectories use 36 bins
and circular smoothing of sums/counts with σ = 1 bin before row min-max scaling.
These are explicit approximations, not recovered author settings. A relative
0-24 axis does not calibrate biological time, and separately fitted populations
do not share an identified phase origin.

## Corrected printed statistics and rankings: slides 22-25

### Kuiper tail calculation

All ten printed p-values are compatible, after allowing for rounded V, with

`p = 2 exp(-2 lambda^2)`

where `lambda = (sqrt(n) + 0.155 + 0.24/sqrt(n)) V`. That bare exponential is not
the appropriate Kuiper tail. The implementation uses a validated finite-N
Stephens/Paltani calculation; its behavior was independently checked with uniform
Monte Carlo samples. The original analysis code is not available, so this is a
numerical diagnosis of the printed table, not a claim to have inspected the
author's p-value function.

| Population | Printed n/V | Printed p | Corrected nominal p | Independent uniform Monte Carlo p |
| --- | ---: | ---: | ---: | ---: |
| Lactocyte | 734 / 0.0532 | 0.0298 | **0.2175459** | **0.2184478**, 100,000 replicates |
| Luminal progenitor | 670 / 0.0422 | 0.1779 | **0.6776431** | **0.6772732**, 100,000 replicates |

The Monte Carlo 95% intervals are 0.21588-0.22101 and 0.67436-0.68017, respectively.
They agree with the corrected approximation within simulation uncertainty.
The lactocyte row no longer rejects uniformity at 0.05 even under the idealized
iid fixed-angle model. The printed small populations use 734/670, not the earlier
raw 763/678 counts.

A correct nominal tail is only a mathematical correction. Here the angles are
estimated, regularized, correlated within donors and potentially produced from
overlapping neighborhoods. Therefore the cell/minibulk count is not a valid
independent biological sample size. Extremely small corrected nominal p-values
in other rows do not solve those problems.

### The hierarchy is metric dependent

Using the six populations with both a printed maximum density and Kuiper V,
basal cells rank **second** by density and **last** by V; luminal epithelial cells
rank **last** by density and **second** by V. There are seven strict pairwise rank
reversals and one tied pair. Descriptive Spearman rank correlation is 0.05798;
Kendall tau-b is 0. These summaries concern six printed values, not independent
donor observations or a new biological hypothesis test.

Malignant cells have the largest printed density and V among these populations.
That is a statement about the reported circular coordinates. It does not turn
the metric-dependent normal hierarchy into a validated differentiation hierarchy
or justify the labels “functional,” “partial,” or “arrested.” Original R remains
undefined; our R is explicitly `abs(mean(exp(i*theta)))`, with weights when
declared, and can behave differently from V or a maximum density.

The earlier approximate slide 21 histogram maxima near 0.572/0.249 versus the
slide 22 table's 0.58/0.23 cannot be resolved exactly without the original phase
vectors and estimator settings. Both graphic estimates and exact printed
targets are kept separate from newly generated values.

### Heatmaps and windows

The supplied slide 25 bars were transcribed for all 21 genes in both populations:
42 gene/population records and 56 visible linear bar segments, with endpoints
graphically estimated to the nearest 0.5 unit on the plotted phase axis. These
are graphical estimates, not the author's numerical results. The new pipeline generates actual row-normalized
heatmaps and windows from its fitted phases. No two-kinase harmonic peak
analysis is substituted for this target.

Without phase registration, direct endpoint differences are not interpretable.
The comparison tool therefore distinguishes total window span and connected
component count from absolute phase shifts. Row normalization also removes
between-gene absolute scale: these figures cannot alone demonstrate expression
amplitude, rhythmicity or clock function.

## Bounded independent checks and what they can establish

The checks are restricted to the reconstructed pipeline:

- Uniformity weights 0, 0.01, 0.1 and 1 and three declared seeds, with saved losses and
  rotation/reflection-invariant embedding agreement.
- Unsmoothed, core-minibulk and expanded-minibulk comparisons and explicit KNN overlap,
  effective-neighborhood, donor-mixing and degenerate-profile diagnostics.
- Common versus separate fitting on the same prepared matrices and graphs.
- Independent gene permutations within dataset, donor, cell type and library-depth
  strata, rebuilding the graph and refitting the model. These preserve stratum
  marginals and are descriptive targeted controls, not calibrated biological
  permutation tests.
- Within-donor neighborhoods, equal-donor/equal-population fitting and donor
  resampling with complete model refits. Shared donor identities retain shared
  bootstrap/fold membership. Twenty refits provide exploratory sensitivity
  quantiles, not a calibrated population confidence interval.
- Prespecified gene and donor holdouts: excluded genes do not enter either the
  neighbor graph or the phase model; held-out donors do not fit preprocessing or
  model parameters. The resulting score tests coexpression generalization, not
  accuracy against circadian collection time.

The source code and synthetic execution exercise these pathways. **None of these
checks has yet established robustness of the human Census result**, because the
biological expression input was not accessible here. No further Pal/PCA,
mouse-liver, panel-optimization, Tempo/scRitmo or other-cancer research program
was developed.

## Claim-by-claim assessment

| Claim | Original number recovered? | Survives corrections? | Biological interpretation |
| --- | --- | --- | --- |
| Paired circadian-associated expression differs in BRCA | Qualitatively and for many genes; exact 12/17 default and individual effects differ | Most gene calls stable; CSNK1E threshold depends on panel/aliquot | Supports paired bulk expression differences; not functional clock loss |
| Full BRCA/CRC coexpression figures reproduced | No; full inputs unavailable | Not revalidated here | Historical direction summaries excluded from new execution claims |
| Tumor PCA supports clock disruption | Printed tumor variances not recovered | Discrepancy persists over finite declared variants | PCA structure alone cannot identify circadian disruption |
| Modified CYCLOPS reconstructs the original Census phase distributions | Implementation and synthetic pathways exist; biological result not executed | Human robustness undetermined | Cannot establish genuine phase recovery without the required biological run and independent timing evidence |
| Malignant cells have strongest clock disruption | Largest printed density/V is a recovered table statement | Sensitivity to cohort, graph, objective and donors untested biologically | “Strongest disruption” does not follow from concentration alone |
| Normal cells follow a consistent functional-clock hierarchy | Printed rankings are recomputed and differ between metrics | Seven strict rank reversals among six matched populations | Functional hierarchy unsupported by the presented metrics |
| Lactocyte distribution is significantly nonuniform | Printed p diagnosed as incompatible with proper Kuiper tail | Corrected nominal p ≈ 0.218 | No nominal rejection at 0.05; biological inference additionally requires accounting for dependence and model fitting |
| 21-gene windows demonstrate circadian timing/amplitude differences | All printed bars graphically transcribed; human reconstructed windows not generated | Original phase registration and window rule unknown | Relative expression windows are not absolute time, amplitude or independent rhythm validation |

## Remaining work that is genuinely required

The next executable steps are the Census metadata/export commands and the full
bulk exports in the readme. Once actual Census metadata are available, the
candidate cohort can be frozen with dataset/donor/cell identities and compared
against the printed counts. The existing code then performs all three fits and
the bounded checks without changing the estimator or substituting another atlas.

An exact reproduction would additionally require the original observation list,
full training feature lists, preprocessing, neighborhood/anchor definitions,
fitting settings and phase vectors. If those remain unavailable, the output
must continue to be called an approximate reconstruction. Known collection times
or independent rhythmicity evidence would be required for a stronger claim about
biological circadian phase or functional clocks. These limitations are recorded
as unresolved specification or blocked execution, rather than disguised as
successful reproduction.

## Evidence and executable records

- `reproduction_results/bulk/bulk_summary.json` and `BULK_EXECUTION.md`: executed
  biological results, provenance and direct comparisons.
- `reproduction_results/slide_statistics/`: printed-table mathematical checks,
  source hashes, ranking diagnostics and figures.
- `reproduction_specification/slide23_nominal_formula_check.tsv`: the executed
  independent 100,000-replicate simulations and seed/uncertainty records.
- `census_cyclops/MODEL_SPECIFICATION.md`: model equations, original-source
  comparison, numerical tests and inference limitations.
- `census_cyclops/CENSUS_SPECIFICATION.md`: query, freeze, identity, feature and
  normalization rules.
- `reproduction_results/synthetic/`: explicitly synthetic end-to-end outputs;
  never counted as a human Census reproduction.
- `reproduction_results/validation/`: final 55-test log, test summary and
  explanation of the synthetic validation scope.
- `reproduction_results/environment/access_and_dependencies.json`: exact access
  failures and runtime versions.
- `SLIDE_CHECKLIST.tsv`: each slide's original target, executed evidence,
  corrections, discrepancies and final assessment.

Primary methodological sources: [Anafi et al. (2017)](https://doi.org/10.1073/pnas.1619320114),
[author CYCLOPS README](https://github.com/ranafi/CYCLOPS),
[Wang and Isola (2020)](https://proceedings.mlr.press/v119/wang20k.html),
[Census release documentation](https://chanzuckerberg.github.io/cellxgene-census/cellxgene_census_docsite_data_release_info.html),
[Census schema](https://chanzuckerberg.github.io/cellxgene-census/cellxgene_census_schema.html),
and [Astropy's documented Kuiper implementation](https://docs.astropy.org/en/stable/_modules/astropy/stats/funcs.html).
