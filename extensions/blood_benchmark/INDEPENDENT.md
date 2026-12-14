# Timed training, independent single-sample blood prediction

**Status (2026-12-14):** run complete; verdict QUALIFIED (harmonic ridge kept), see "Result: independent_v1" at the end.
Design, stop rule and code written and committed before any run on real data.
Code: `independent.py`, `timemachine.R`, `fetch_timemachine.sh`; tests: `tests/test_independent.py`.
This is proposal 1 of the outside review of 2026-12-13 (section B.1 and its shared evaluation rules).

## Why

`single_v1` (SINGLE.md) stopped. It also had two restrictions that a single-sample deployment does not need,
and one that breaks it:

1. **Discarded training information.** Training kept one draw per person. A single-sample *deployment* can still
   be *trained* on every repeated, timed draw of the training donors.
2. **Target-cohort centring.** `align_cohort` subtracted the target study's own mean. A sample's prediction then
   depends on which other patients are present. That is cohort inference, not single-sample prediction.
3. Repeated draws do not add biological units; error is averaged per donor.

The question here: with longitudinal timed training and strictly per-sample deployment, does any predictor
recover the collection time (and the time since melatonin onset) of one independent blood draw well enough to
carry forward? A positive result changes the conclusion about single-sample prediction only. It leaves the
failed small-cohort reference-free expansion (blood_v1, single_v1, brain) unchanged.

## Data and units

| Role | Study | Eligible units | Timing endpoints |
|---|---|---|---|
| Training / CV | GSE39445 controls (sufficient sleep), Agilent GPL15331 | 24 donors, 221 draws, ~3-hourly (same units as blood_v1/single_v1) | clock time; DLMO-relative where measured |
| **Primary external test** | GSE48113 controls (in phase), Agilent GPL15331 | 22 donors, 145 draws | clock time; DLMO-relative where measured |
| Secondary external test | GSE113883, whole-blood RNA-seq (TPM), public 2018-10-08 | 11 donors, 2-hourly over 28 h (153 draws in TimeMachine's table) | clock time and DLMO-relative for all |
| Reference rhythms (frozen_ref only) | GSE56931 baseline, GPL10379 | 14 people | not a test set |

* **DLMO endpoint.** Time since dim-light melatonin onset = `CPhrs` of TimeMachine's sample table
  (`all.meta` in `data/TMexampleData.Rdata`, commit 122d095d), joined by sample id. One definition for all three
  studies. The run records how well TimeMachine's `LocalTime` agrees with the GEO draw times we parse.
* **GSE113883** sample ids, donors and times come from the same table (study `V3`). Expression is
  ln(TPM + 1); TimeMachine used log2(TPM + 1), which differs only by a constant factor.
* Data files and their SHA-256 are recorded in `run_config.json`. They are the GEO files already used by
  blood_v1, plus `GSE113883_TPM_processed_data.txt.gz`.

## Deployment rule: every step uses the sample itself plus frozen quantities

* **Probe to gene and gaps.** `loaders.expression` picks each gene's probe by the cohort mean and fills gaps
  with the cohort mean. Both are cohort steps. Here (`Preprocess`) the probe choice, the missingness filter and
  the gap-fill values are learned on the training draws only. Every target draw is then mapped on its own.
  * Same platform (GSE48113): the frozen probe map is applied.
  * GSE113883: genes are matched by symbol. A gene it lacks gets the frozen training value.
* **Arm transforms.** Centring, scaling and feature construction use training statistics (frozen_ref, ridge,
  slides) or the sample alone (TimeMachine's within-sample ratios and z-scores).
* **Calibration** (rotation and reflection of the unsupervised arms) is learned on training draws and their
  labels for the endpoint being scored.
* **Not removable.** The deposited Agilent matrices carry the submitters' series-level normalisation. That
  step is outside our pipeline and affects every arm equally. It is a caveat, not a test failure.

### Structural check (a pass/fail gate for every arm)

For each external test set, each target draw is predicted three ways through the whole deployment pipeline:

1. alone;
2. with the full target cohort;
3. with only the daytime draws (clock 08:00–20:00).

The largest change in any draw's prediction must be ≤ 0.001 h. Any larger dependence on other target samples
disqualifies the arm, whatever its error.

The pipeline is checked from the frozen preprocessing onward. That preprocessing is itself per sample, and a
unit test checks this.

As a positive control, `frozen_ref_cohort` (frozen_ref with single_v1's target-cohort centring) runs through
the same check and must fail it. It is never scored.

## Arms

Every arm is trained on all draws of the training donors with a label for the endpoint scored. Unsupervised
phases use all training draws, and calibration uses the labelled ones.

| Arm | What it is | Training inputs | Tuning |
|---|---|---|---|
| `schedule_only` | Training-only schedule predictor: the constant time with the lowest donor-averaged training error | training labels | none |
| `slides` | Frozen slides configuration (cyclops_uniformity, 15-gene panel, training mean/sd scaling); retrained per split as in blood_v1. Seeds 1, 2, 3, averaged per donor | expression | none (frozen config) |
| `frozen_ref` | single_v1's frozen-reference estimator: fixed GSE56931 cosines of the top 100 non-clock reference genes, training-mean centring, κ from training; **target-cohort adjustment disabled** | expression + external reference | κ on training |
| `harmonic_ridge` | Supervised harmonic ridge: (cos, sin) of the endpoint on all expressed genes (training-mean ≥ 25th percentile), standardised by training mean/sd; atan2 back to hours | expression + labels | λ over 25 values (10⁰–10⁶) by donor-level inner 5-fold CV, criterion donor-averaged circular MAE |
| `timemachine` | Official TimeMachine (`TimeStampFns.R`, commit 122d095d): 37 genes, within-sample pairwise log2 ratios, `cv.glmnet` mgaussian on (sin, cos) | expression + labels | **donor-level inner 5-fold** `foldid`; α ∈ {0.01, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1}, λ = lambda.min; the α with the lowest cvm is kept |

Information arms (not in the stop rule):

* `tm_zscore`: TimeMachine's within-sample z-score variant, tuned the same way.
* `tm_ratio_paper`: the paper's fixed setting (ratio, α = 0.2, s = 0.31), no tuning.
* `ridge_tm37z`: the harmonic ridge on TimeMachine's 37 within-sample z-scored genes. This is a
  matched-feature comparison: elastic net against ridge on the same features.

### TimeMachine implementation notes

* `timemachine.R` sources the official `TimeStampFns.R` and calls `trainTimeStamp`.
* Figure1.R's per-sample features are computed exactly, written so that a one-sample matrix keeps its shape.
* The prediction is `predTimeStamp`'s formula, made robust to a single row.
* A unit test reproduces Figure1.R's own ratio predictions on TimeMachine's example data to < 1e-8 h, with
  every sample predicted alone. In this container, the official fit reproduces the paper's median errors:
  * training/test: 1.66 h (1:39);
  * V1 = GSE48113: 2.70 h (2:41);
  * V3 = GSE113883: 1.89 h (1:53).
* `Figure1.R` assigns its inner folds at sample level. Here the folds are by donor.
* Its published fit uses fixed α and s, so those folds never changed that fit.
* When the chosen λ keeps no gene, `trainTimeStamp`'s coefficient bookkeeping errors. The wrapper then refits
  with the identical `cv.glmnet` call. This is seen under the null.

## Scoring

* **Endpoints.** Clock time and DLMO-relative time are scored separately. Within a comparison, every arm is
  trained and calibrated on the same endpoint.
* **Errors.** Error is the shortest circular distance in hours. Each test draw is predicted on its own, error
  is averaged per donor, then over donors.
* **Splits.**
  * CV: 5 donor folds of GSE39445 (seed 20261213, the blood_v1/single_v1 folds). Tuning folds are nested in
    the training donors.
  * External: train on all 24 GSE39445 donors, test on GSE48113 (primary) and GSE113883.
* **Paired differences** are per donor, with a 95% donor bootstrap (9,999 resamples). They are reported
  against `schedule_only`, TimeMachine against each simple arm, ridge against frozen_ref, and the information
  arms against TimeMachine.
* **Deployment variability.** single_v1's one-draw-per-donor sampling is repeated 20 times: draw d uses seed
  (20261213, 4242, d), with the same draws for every arm. We report the mean and the 2.5–97.5% range over
  draws. Repeated draws are not extra biological units.

## Stop rule (fixed before any real-data run)

These are decision rules for allocating effort, not power calculations or biological thresholds. They are
applied per endpoint on the **primary external study, GSE48113**. Clock time is the primary endpoint;
DLMO-relative time gets its own verdict.

**Qualification.** An arm (slides, frozen_ref, harmonic_ridge, timemachine) qualifies for further transfer work
if all three hold:

* **Q1:** it passes the structural check;
* **Q2:** its donor-averaged circular MAE is ≤ 3 h;
* **Q3:** it beats the schedule-only predictor: the paired difference (arm − schedule_only) has its upper 95%
  bound below 0.

**Adoption.** The simple predictors are `frozen_ref` and `harmonic_ridge`; the more elaborate candidate is
`timemachine`. The best simple predictor is the qualifying simple arm with the lowest MAE.

* If a simple predictor qualifies, adopt `timemachine` over it only if TimeMachine qualifies, its paired
  improvement is ≥ 0.5 h, and the upper 95% bound is below 0. Otherwise keep the simple model.
* If no simple predictor qualifies, adopt `timemachine` if it qualifies.
* If nothing qualifies: **STOP** for that endpoint.

`slides` can qualify, and that is reported. It is the frozen comparator, not a candidate for adoption.

**Information, not gates:**

* CV on GSE39445;
* GSE113883;
* the information arms;
* the one-draw range;
* the time-shift null below.

### Null (HPC; information)

* **What it does.** Each training donor's labels (both endpoints) are shifted by one random amount from
  U(0, 24) h (seed (20261213, 991, draw)). This keeps the donor's own time course and destroys agreement
  across donors.
* **What is refitted.** The whole arm is refitted with the main run's inner folds, including the expression
  screen, λ/α tuning and calibration. It is then scored on the true GSE48113 labels.
* **Phase arms.** slides and frozen_ref do not use labels to fit phases, so only their calibration is
  refitted.
* **Size and p-value.** 199 draws per arm, with p = (1 + #{null ≤ observed}) / 200.

## Caveats stated in advance

* **TimeMachine's gene list is not independent of these donors.** Its 37 genes (`cycling_list.RData`) were
  found on the GSE39445 participants, so its CV within GSE39445 is optimistic. The same holds for
  `ridge_tm37z`.
* **TimeMachine's validation sets.** GSE48113 and GSE113883 were TimeMachine's published validation sets
  (V1, V3), and the paper's fixed α and s were chosen in that work. This is an implementation and deployment
  benchmark with external-study transfer, not an independent replication of the published method.
* **TimeMachine's training set here.** The paper trained on half the GSE39445 donors under both sleep
  conditions. Here every arm trains on the same control draws.
* **The published median is not our metric.** It is not directly comparable to the donor-averaged mean used
  here. Both are reported for TimeMachine (`per_sample.tsv.gz` has the draws).
* **GSE113883 is RNA-seq.** The array-trained frozen transforms of slides, frozen_ref and harmonic_ridge are
  applied to it unchanged, as the deployment rule requires. Large errors there measure platform transfer, and
  only TimeMachine's within-sample features were designed for it.
* **What success means.** Success means useful single-draw blood prediction under these conditions. It gives a
  training strategy for other tissues, not permission to apply blood coefficients to breast tumours.
* **What failure means.** Failure means that even supervised, independently normalised prediction stays weak
  under these transfers.

## Compute

* **Mac: initial fit.**
  * Every arm, all 7 splits, both endpoints and the structural checks.
  * Needs Python 3.12 with torch for slides, and R with glmnet.
  * The synthetic run takes about 2 min. Expect 15–40 min on the real data.
* **HPC (`bocconi-hpc`, CPU partition `stud`, 4 CPUs, 16 GB).**
  * The 199-draw nulls: one job per arm, `independent_null.sbatch`.
  * No GPU is needed.

```bash
bash extensions/blood_benchmark/fetch_timemachine.sh            # pinned clone + metadata export
python3.12 -m pytest -q extensions/blood_benchmark/tests/test_independent.py
python3.12 extensions/blood_benchmark/independent.py run --source geo \
    --out extensions/blood_benchmark/results/independent_v1 2>&1 | tee extensions/blood_benchmark/results/independent_v1/run.log
# HPC, one job per arm (slides, frozen_ref, harmonic_ridge, timemachine):
sbatch --account=$(whoami) --partition=stud --qos=stud --export=ALL,ARM=timemachine extensions/blood_benchmark/independent_null.sbatch
python3 extensions/blood_benchmark/independent.py nullsummary --out extensions/blood_benchmark/results/independent_v1
```

Outputs, in `results/independent_v1/`:

* `per_sample.tsv.gz`, `summary.tsv`, `paired.tsv`;
* `structural.tsv`, `one_draw.tsv`, `fits.tsv` (chosen λ/α, κ, constants);
* `decision.tsv`;
* `run_config.json` (command, git commit, config, seeds, code / data / TimeMachine hashes, R and glmnet
  versions, verdicts);
* `null_draws/`, `null_summary.tsv`.

## Result: independent_v1 (2026-12-13/14)

**Verdict (pre-registered rule, GSE48113): QUALIFIED for both endpoints; `harmonic_ridge` kept,
`timemachine` not adopted.** Design commit 37db157 (pushed before the run). Initial fit on the Mac (R 4.6.2,
glmnet 5.2, 20 min); nulls on bocconi-hpc (R 4.5.3, glmnet 5.0). Outputs: `results/independent_v1/`
(GSE113883 rows there are invalid, see below), `results/independent_v1_gse113883/`.

GSE48113 controls, 22 donors, donor-averaged circular MAE in hours (each draw predicted alone):

| Arm | Clock time | DLMO-relative | Time-shift null p (clock / DLMO), 199 refits |
|---|---|---|---|
| harmonic_ridge | **2.91** | **2.78** | 0.005 / 0.005 |
| timemachine | 2.74 | 2.81 | 0.005 / 0.010 |
| ridge_tm37z (information) | 2.67 | 2.63 | not run |
| frozen_ref | 3.99 | 3.81 | 0.090 / 0.010 |
| slides | 5.30 | 5.18 | 0.285 / 0.200 |
| schedule_only | 5.55 | 5.90 | |

* **Q1, structural check.** Every arm passed: a draw's prediction changed by < 3e-13 h between being scored
  alone, with its cohort, or with daytime draws only. The `frozen_ref_cohort` positive control moved by up to
  12 h.
* **Q2/Q3.** harmonic_ridge and timemachine have MAE ≤ 3 h and beat schedule_only. frozen_ref (3.99 h) and
  slides fail Q2.
* **Adoption.** On clock time, timemachine − harmonic_ridge = −0.17 h [−0.69, +0.34]; on DLMO-relative time,
  +0.03 h [−0.46, +0.50]. Neither meets the 0.5 h rule, so the simple model is kept.
* **CV within GSE39445** (information): ridge 2.75 / 2.35 h, TimeMachine 2.63 / 2.44 h (clock / DLMO).
* **Null p-values.** p = 0.005 is the smallest attainable with 199 refits; the observed error beat every refit.

**Secondary set, GSE113883** (RNA-seq, 11 donors; information, not gated). In independent_v1 the loader did
not split the deposited row names (`SYMBOL__ENSG…`), so no gene matched and every arm returned constant
predictions; those rows are invalid. Fixed in f74a5b9 (found after the run) and rerun alone
(`--only-target GSE113883`, same seeds):

| Arm | Clock time | DLMO-relative |
|---|---|---|
| timemachine | **3.73** | **3.52** |
| tm_ratio_paper | 3.92 | 3.00 |
| ridge_tm37z | 4.28 | 3.97 |
| harmonic_ridge | 5.28 | 6.24 |
| schedule_only | 6.38 | 6.04 |
| slides | 6.41 | 6.27 |
| frozen_ref | 6.60 | 6.52 |

* **TimeMachine vs harmonic_ridge:** −1.55 h [−1.98, −1.10] on clock time and −2.71 h [−3.14, −2.22] on DLMO.
  TimeMachine was better for all 11 donors.
* **The other arms:** harmonic_ridge does not beat schedule_only on DLMO (+0.20 h [−0.17, +0.57]), and
  frozen_ref is worse than schedule_only (+0.22 h).
* **Structural check:** passed for every arm.

### What can be claimed

* **Same platform.** With timed longitudinal training and strictly per-sample deployment, one independent
  blood draw gives about 2.8–2.9 h donor-averaged error on a second Agilent study. This is clearly above the
  time-shift null.
* **What reverses single_v1.** single_v1's one-sample failure came from its design: it discarded the
  longitudinal training draws and centred on the target cohort. The signal was there.
* **Same-platform choice.** TimeMachine's elastic net on 37 within-sample ratios adds nothing over a ridge on
  all genes.
* **Matched features.** On the same platform, ridge on TimeMachine's 37 z-scored genes is at least as good as
  TimeMachine. On GSE113883 it is worse (+0.55 h [+0.35, +0.80] clock, +0.44 h [+0.24, +0.66] DLMO).
* **Across platforms (array → RNA-seq).** Only the within-sample-normalised predictors (the TimeMachine
  family) transfer. Arms that use training-scale expression collapse to the schedule-only level.
* **Limits of that conclusion.** It comes from a secondary set of 11 donors that was also one of TimeMachine's
  published validation sets. The bug fix was made after the first run.
* **For tumours, which rarely share a training platform:** within-sample features should be the default.
  Blood coefficients themselves are not transferable to tumours.

### Next experiment

* **A pre-registered cross-platform test.** Train on GSE39445 and test on RNA-seq or another platform not used
  in TimeMachine's development. Gate the within-sample ridge (`ridge_tm37z`) and TimeMachine against
  harmonic_ridge.
* **A cancer-derived timed set with the same deployment rule.** The review's proposal 2 (pancreatic
  organoids, GSE262627, leave one donor out) is the next candidate.
