> **Superseded (2026-12-09).** The current status is in [SLIDE_VALIDATION_REPORT.md](SLIDE_VALIDATION_REPORT.md). This file is kept unchanged below as a historical record. Known outdated statements: (1) bulk slides 6–9 *are* reproduced exactly from raw STAR counts (see `bulk_raw_counts/`); the TPM-based discrepancies listed here are explained by that preprocessing difference; (2) biological Census fits *were* executed (30 main, 72 regularisation, 63 HPC control fits; `reproduction_results/review_evidence_20261208/`); (3) Pal, mouse-liver and kinase-peak work exists in the repository and is listed in [SIDE_ANALYSES.md](SIDE_ANALYSES.md).

# Independent execution and remaining evidence gaps

## Outcome

**The available paired BRCA analysis and printed-statistic checks have been independently executed. The Census biological reproduction remains incomplete.** The current repository already contains the modified circular-autoencoder workflow requested in the attached brief. This continuation verifies that implementation, fixes a result-integrity defect, and records newly executed results without treating synthetic output or reported Mac logs as biological evidence.

The dedicated branch is `reproduction/census-execution-20261203`, based on remote `main` commit `27a48b6a4be003761755a706cefd7951f5237c5d`. At inspection, both PR #1 and PR #2 were merged. Their separate historical branches remain preserved. The starting state in the brief therefore predates the actual repository state; reimplementing the existing model would duplicate completed work.

The new execution record is [reproduction_results/continuation_20261203/](reproduction_results/continuation_20261203/). Earlier output folders remain historical records. The [slide checklist](reproduction_results/continuation_20261203/SLIDE_CHECKLIST.tsv) states the evidence and remaining limits for every page. The earlier detailed [model specification](census_cyclops/MODEL_SPECIFICATION.md), [cohort specification](census_cyclops/CENSUS_SPECIFICATION.md), and [methodology differences](METHODOLOGY_DIFFERENCES.md) continue to describe the inherited workflow.

## What this continuation changed

1. **Verified biological result imports now check the results themselves.** Previously, `compare_slides.py` checked current code/configuration fingerprints but did not compare the saved metrics and windows with completion-time hashes. It could therefore accept altered numerical files. The reader now verifies every declared output hash, requires hashes for the files it uses, checks both fit configuration records, and requires the fit's cohort provenance to match the run. The regression exercises altered metrics, altered windows, omitted required hashes, and a different frozen cohort.
2. **Nominal Kuiper simulation can write a new result without replacing the historical reference.** `verify_slide23_nominal.py` now accepts an output path, seed base, and replication count, and writes a provenance sidecar. A fresh seed was used for two 100,000-replicate simulations.
3. **Slide 21 density extraction is executable.** `reproduction_specification/digitize_slide21_histograms.py` reads the supplied PDF's native images using documented pixel calibration, checks image dimensions and approximate density integrals, and preserves every recovered bin height.
4. **Available biological bulk output and current source validation were rerun.** The new record includes both gene panels, all aliquot choices, numerical comparisons, figures, validation logs, and technical access attempts. The updated bulk runner distinguishes missing inputs from a network request actually performed by a separate check.

The six scientific modules used to fingerprint fitted CYCLOPS models were preserved byte-for-byte. In particular, the cohort module retains the Mac-tested feature resolver with SHA-256 `022f03dd66bbe1598b1481e82c9a679fdc0e6321d4d3220d7d9f899462ad4110`. Existing checkpoints remain subject to the original input, configuration, and output verification; no metadata were rewritten to make an incompatible checkpoint pass.

## Evidence classes and completed execution

| Work | Evidence in this continuation | What it establishes |
|---|---|---|
| Paired TCGA-BRCA | Biological matrix; 113 patient pairs; 17- and 18-gene analyses; all 36 tumor-aliquot combinations | Recomputed expression contrasts, co-expression within the paired subset, clustering, PCA and sensitivity |
| Current Census/model/statistics integration | 53 passing test cases | Computational checks including analytic gradients, circular normalization, collapse handling, feature identity, and output integrity |
| Shared sampling helper | Four passing regression cases; all 500 malignant cells retained when the normal reference changes | The previous reference-dependent sampling defect is corrected globally in the shared helper |
| Three-stage CYCLOPS workflow | Nine completed fits on an explicitly artificial fixture: three stages by three populations | End-to-end generation of models, phases, neighborhoods, densities, trajectories and all 21 named window entries |
| Printed Kuiper statistics | All ten rows recalculated; two new 100,000-replicate independent-uniform simulations | A mathematical check of the reported p-values under a nominal iid null |
| Supplied presentation | All 28 pages inspected; eight existing target files independently confirmed; slide 21 raster bins digitized | Verified graphical and numerical targets, with source hash and reading uncertainty |
| Census human cells | No frozen biological input or completed biological output available here | No biological phase reproduction or robustness claim can be made |
| Full-cohort BRCA and CRC | Required complete matrices absent from the inspected repository record | Original full-cohort co-expression remains blocked; paired-subset output cannot substitute for it |

All synthetic outputs are labeled as such. The synthetic fixture deliberately uses the same periodic expression functions in every named population and changes only the phase-sampling distribution for its artificial malignant label. It is not a simulation of cancer biology and cannot support an arrested-clock conclusion. The current run did not repeat the historical quick synthetic robustness grid; the relevant unit/integration checks and all three main stages completed, and additional synthetic repetitions would not resolve the missing biological input.

## Direct presentation verification

The source is `CronoConfMilanoBuffa(2).pdf`, 28 pages, SHA-256 `d642096fad49149e92a1c67df060e01111bac3fe61b3b7046566ab56a185076c`. Pages 27-28 add no methodological appendix. The [source verification record](reproduction_results/continuation_20261203/source_verification/ATTACHED_SLIDE_VERIFICATION.md) and its JSON preserve the full inspection.

The gene-panel inconsistencies are real. Slide 5 lists 18 genes while claiming 17. Bulk matrix/PCA labels display 17 without TIPIN. The core single-cell legends display 17 without ARNTL but with TIPIN. Slide 21 displays 40 expanded names, while slide 20 claims 50. The 21 window genes are all recoverable. A plotted gene list is evidence about the displayed output; it does not conclusively reveal all training inputs. The ten missing expanded names remain unknown and were not invented.

The value 209,704 is a **subtotal of six explicitly numbered groups**, comprising 134,563 malignant cells and 75,141 cells across five normal annotations. Pooled normal plots include three additional annotations whose raw counts are not printed. Consequently, matching 209,704 cannot establish the full original Census cohort. Lactocytes change from 763 to 734 and luminal progenitors from 678 to 670 between slides 15 and 23 without a stated filtering rule.

There are internal bulk inconsistencies as well. Slide 4 says 1,111 BRCA tumors, while slides 7-8 say 1,113. Slide 6 contains 15 visible gene panels; CRY2 and NFIL3 panels are missing. Slide 7 does not state its correlation coefficient, whereas slide 8 explicitly uses Spearman. The displayed BRCA matrices differ between those slides. These are not differences that can safely be repaired by arbitrary sample selection.

## Biological bulk findings

The [new bulk execution record](reproduction_results/continuation_20261203/BULK_EXECUTION.md) contains the detailed comparisons and output locations. The primary panel is the 17 genes displayed in the bulk figures; the 18-gene textual panel is reported separately.

| Quantity | Presentation | Recomputed primary 17-gene panel |
|---|---:|---:|
| Paired patients | 113 | 113 |
| Wilcoxon BH q below 0.05 | 12/17 | 11/17 |
| CSNK1E mean paired log2 difference | -0.17 | -0.128083 |
| CSNK1E Wilcoxon BH q | Below 0.01 | 0.051887 |
| RORB mean paired log2 difference | -0.74 | -0.220054 |
| RORB Wilcoxon BH q | Below 0.01 | 0.014902 |
| Normal PC1 / PC2 variance | 34.5% / 21.9% | 34.2855% / 22.1059% |
| Tumor PC1 / PC2 variance | 34.9% / 14.8% | 33.8157% / 10.8170% |

The textual panel gives 12 significant genes out of 18, which does not recover the claim of 12 out of the displayed 17. The sensitivity analysis enumerates all 36 possible tumor-aliquot choices. For CSNK1E, the primary-panel q-values range from approximately 0.0231 to 0.1244. Thus aliquot choice changes whether this gene passes 0.05, but none of these choices reproduces the printed q below 0.01. Its mean-effect range also does not reach -0.17. Selection among those aliquots cannot resolve the full discrepancy.

The normal PCA explained variance is close to the presentation. Tumor PC2 remains about four percentage points lower. Similar explained variance does not imply matching loading structure: the saved loading-rank comparison is separate, and eigenvector signs are treated as arbitrary. The paired expression contrasts support differences in circadian-associated gene expression in these tissue samples. They do not establish altered circadian time, rhythmic amplitude, synchronization, or a malignant-cell-autonomous effect.

Full BRCA and CRC results remain distinct unfinished targets. Their historical direction-concordance summaries are not promoted to newly verified results without their complete input matrices and executable provenance. The source-count inconsistencies and CRC 51-per-group labels cannot be resolved by manufacturing patient pairs.

## Kuiper correction and descriptive hierarchy

All ten printed p-values are compatible, after allowing for the four-decimal rounding of V, with the bare exponential `2 exp(-2 lambda^2)` identified in the brief. This numerical agreement diagnoses the pattern; it does not prove which unpublished program produced it. The corrected calculation follows the finite-N Stephens/Paltani expressions in [Astropy's official implementation](https://docs.astropy.org/en/stable/_modules/astropy/stats/funcs.html#kuiper_false_positive_probability).

| Population | n and rounded V | Printed p | Corrected nominal p | New simulation p | 95% Monte Carlo interval |
|---|---|---:|---:|---:|---:|
| Lactocyte | 734; 0.0532 | 0.0298 | 0.217546 | 0.218908 | 0.216340-0.221476 |
| Luminal progenitor | 670; 0.0422 | 0.1779 | 0.677643 | 0.677973 | 0.675064-0.680866 |

These are **independent-uniform angle simulations**, not refitted expression nulls or donor-level biological tests. Their Monte Carlo intervals quantify simulation precision, not uncertainty in the biological claim. Correcting the nominal tail removes the lactocyte result's nominal 0.05 significance. It does not repair donor dependence, KNN overlap, model fitting, regularization or an unverified cohort. A large nominal cell count cannot supply independent biological replication.

The printed malignant group ranks first by both maximum density and Kuiper V. The normal-cell hierarchy is inconsistent across the two summaries: basal cells move from density rank 2 to V rank 6; luminal epithelial cells move from density rank 6 to V rank 2. Among all 15 pairwise comparisons of the six shared groups, seven are strict rank reversals and one is tied in one metric. This is a descriptive inconsistency, not a population-level significance test. The slide's R column remains undefined; it is not silently equated with mean resultant length.

## Density, heatmaps and all 21 windows

Independent digitization of the slide 21 histograms gives maxima of 0.57190 for malignant cells and 0.24928 for luminal epithelial cells. The approximate density integrals are 1.00162 and 1.00067, supporting the pixel calibration. Slide 22 prints 0.58 and 0.23. The luminal difference is substantially larger than the two-pixel reading allowance of about 0.00144. A different estimator or run could explain the discrepancy, but neither is specified. The recovered bars are graphical targets, not recovered cell phases.

The inherited downstream code generates row-minmax heatmaps, periodic expression trajectories, and connected high-expression intervals for **all 21 named genes**, with peaks recorded separately. Default reconstruction choices are 36 phase bins, a von Mises density with kappa 8, Gaussian trajectory smoothing of one bin, and a high-window threshold of 0.75. These settings are disclosed assumptions, not recovered author settings. Synthetic execution verified those outputs; the human plots and windows remain blocked until the actual frozen inputs or verified phase outputs are supplied.

The original window targets are approximate bar readings on an apparent 0.5-hour grid. Their origins are unregistered. The comparison therefore treats total span and circular component count as descriptive quantities; it does not align endpoints or call a model angle an observed clock time. Row scaling erases absolute expression and amplitude, and apparent ordering in training genes is not independent validation. The inherited held-out-gene/donor check excludes validation genes from both graph construction and the model, but its biological result remains unavailable.

## Census reconstruction and consequential assumptions

| Original specification | Independent implementation | Reason for difference | Consequence for comparability |
|---|---|---|---|
| Census release, exact cells and datasets unreported | Explicit release 2025-11-08, primary human non-spatial RNA, documented tissue/cell labels and healthy-normal disease rules | Exact original membership cannot be recovered from slides | An approximate cohort must be identified by actual observation/dataset versions before fitting |
| Expression preprocessing unreported | UMI-assay restriction; log1p(10,000 times raw counts divided by whole-transcriptome raw_sum); training-only per-gene standardization | Avoid panel-sum normalization and incompatible full-length read scaling | Assay selection and transformation may differ from the presentation |
| Circular bottleneck plus uniformity formula | Learned affine encoder, radial unit normalization, affine decoder, MSE plus off-diagonal Gaussian log-energy | Faithful mathematical elements with explicitly reconstructed architecture/training | Learned circular coordinates; no PCA-derived angles; exact author model not claimed |
| Uniformity weight, temperature and optimizer unreported | Weight 0.1, temperature 2, Adam, 200 epochs, three starts; declared sensitivity grid | Settings must be fixed without choosing slide agreement | Objective and random initialization can influence distribution; biological sensitivity remains required |
| k=50, cosine; Nk=10000 undefined | Exact cosine neighbors; up to 10,000 distinct anchors with all eligible population cells as candidate neighbors; self included | Explicit interpretation of incomplete methods | Overlapping neighborhoods and cross-donor mixing are recorded; minibulks are not independent donors |
| Core panels inconsistent | Displayed single-cell 17 as primary; textual 18 as separate sensitivity | No complete training list | Faithful displayed-feature reconstruction only |
| Expanded panel claims 50; 40 names visible | 40-name reconstruction; explicit availability intersection when source genes are not measured | Ten names unreported; source absence cannot be encoded as measured zero | The reported local Mac export would use 38 expanded genes and requires input verification |
| Phase densities, R and windows incompletely defined | Explicit estimator settings; R defined as mean resultant length; connected windows separate from peaks | Necessary to make quantities reproducible | No unsupported equivalence to undefined printed quantities or absolute time |

The original [CYCLOPS author repository](https://github.com/ranafi/CYCLOPS) and the [Wang-Isola uniformity publication and code](https://proceedings.mlr.press/v119/wang20k.html) provide the methodological reference. The latter objective explicitly encourages a uniform representation. Consequently, interpreting the resulting uniformity as independent evidence of clock function requires controls on the fitted procedure itself.

## Precise remaining blockers

The repository's earlier [continuation notes](CONTINUATION.md) report a Mac export with **1,430,625 cells in 14 source datasets**, 38 common measured genes, and nine completed core single-cell fits. Those are reported local logs, not attached observations or output manifests. Their counts, source-dataset identities, donor composition, feature availability, and fitted phases were not independently verified in this environment. No claim is made that this cohort matches the presentation.

The inspected repository contains the paired biological matrix and implementation, but not that frozen Census bundle or the corresponding biological output folders. Direct Census metadata recovery stopped on missing dependencies. Installing `cellxgene-census==1.17.0` failed because the package index returned HTTP 403; a separate Census release request timed out; GDC's status endpoint returned HTTP 403. The [environment record](reproduction_results/continuation_20261203/environment/) preserves the actual attempts. These are temporary environment/access limitations, distinct from the original methods that are genuinely unreported.

The essential next input is the existing `data/census/2025-11-08/frozen_feature_intersection/` folder and `analysis_feature_intersection.json`, plus any completed biological result folders. An attachment can be verified without a new Census download. Full BRCA/COAD/READ matrices or access to GDC remain necessary for the full-cohort targets. The exact original 50-gene list, cohort/query and unpublished fitting settings remain necessary for a stronger claim of exact reproduction even if the approximate biological workflow completes.

## Scientific verdict

- **Circadian-associated gene-expression differences:** supported for several genes in the available paired BRCA matrix; exact reported effect sizes and significance are only partially reproduced.
- **Original full-cohort co-expression and tumor PCA numbers:** full-cohort co-expression remains blocked; the available paired tumor PCA differs materially, especially PC2.
- **Learned circular-autoencoder implementation:** mathematically and computationally exercised, with synthetic execution of all three stages. This establishes software behavior, not human circadian phase recovery.
- **Malignant concentration versus normal uniformity:** visible as a descriptive claim in the slides; not independently reproduced on biological Census inputs here. Effects of regularization, sparsity, depth, donor composition and KNN remain biologically untested.
- **A consistent differentiation hierarchy:** not supported by the presentation's own density and V rankings.
- **Functional, impaired or arrested clocks:** not established by the available evidence. Untimed expression snapshots and fitted angle distributions, especially when uniformity is in the objective, do not by themselves distinguish biological oscillation, synchronization, arrest or sampling/technical structure.

This is a completed execution of the feasible checks and a documented continuation of the implementation. **It is not completion of the requested biological Census reproduction.** The existing local frozen bundle, requested for attachment, is the concrete dependency required to continue it.

## Exact Mac commands

Use the existing repository and Python 3.12 environment. The main scientific fit code is unchanged by this continuation, but resume verification remains mandatory.

```bash
cd ~/PycharmProjects/circadian_cancer_inference
git fetch origin
git switch reproduction/census-execution-20261203
cd slides_reproduction
source .venv-reproduction/bin/activate
python -m pip install -r requirements-reproduction.txt
```

If that environment does not exist, create it with `python3.12 -m venv .venv-reproduction` before activation. The NumPy model does not require PyTorch. The repository's GPU notebook remains a separate backend with its own validation gate; no CUDA execution was performed here.

Verify and continue the already exported biological intersection:

```bash
python -m census_cyclops.cohort verify \
  --frozen data/census/2025-11-08/frozen_feature_intersection

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m census_cyclops.pipeline \
  --frozen data/census/2025-11-08/frozen_feature_intersection \
  --config data/census/2025-11-08/analysis_feature_intersection.json \
  --out reproduction_results/census_2025-11-08_intersection \
  --resume

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m census_cyclops.robustness \
  --frozen data/census/2025-11-08/frozen_feature_intersection \
  --config data/census/2025-11-08/analysis_feature_intersection.json \
  --out reproduction_results/census_2025-11-08_intersection_robustness

python -m census_cyclops.compare_slides \
  --census-results reproduction_results/census_2025-11-08_intersection \
  --out reproduction_results/census_2025-11-08_intersection_comparison
```

If resume rejects a different source/configuration/input identity, preserve the old directory and use a new output directory. Do not edit hashes or relabel GPU checkpoints as CPU output. The comparison requires completed expanded-minibulk records; an interrupted core-only run cannot produce those results.

To make the existing frozen data available for verification without rerunning exports:

```bash
tar -czf ~/Desktop/census_reproduction_input.tar.gz \
  data/census/2025-11-08/frozen_feature_intersection \
  data/census/2025-11-08/analysis_feature_intersection.json
```

Attach that archive and, if available, an archive of the completed `reproduction_results/census_2025-11-08_intersection` folder. This preserves the existing membership, normalization inputs and manifest hashes.

To regenerate the feasible checks in a fresh output directory:

```bash
python execute_bulk_reproduction.py --out reproduction_results/mac_verification/bulk
python -m census_cyclops.compare_slides --out reproduction_results/mac_verification/slide_statistics
python reproduction_specification/verify_slide23_nominal.py \
  --out reproduction_results/mac_verification/new_uniform_null.tsv \
  --seed-base 20261204 --replicates 100000
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m unittest discover -s census_cyclops/tests -v
python -m unittest discover -s tests -p test_legacy_sampling.py -v
```

Full-cohort acquisition and execution commands remain in [README.md](README.md#full-brca-and-crc-when-gdc-access-is-available). Outputs must retain their download provenance; 51 normal CRC barcodes must not be equated automatically with 51 verified pairs.
