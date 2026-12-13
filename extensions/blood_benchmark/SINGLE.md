# One sample per person: does the hybrid still beat CYCLOPS?

**Status (2026-12-13):** design, stop rule and code written after blood_v1 and before any one-sample run on
real data. Code: `single.py`; tests: `tests/test_single.py`.

## Why

In blood_v1 (README, "Result: blood_v1") the hybrid beat published-style CYCLOPS by 1.94 h. However, it
tied CYCLOPS once both removed each person's own mean expression (3.34 h vs 3.38 h). Removing a person's
mean needs several samples from that person, and tumours give one sample per patient. This test asks
whether the hybrid keeps its lead over CYCLOPS when no method may use a person's own mean, as in tumour data.

## Design

* **Data.** Same studies and genes as blood_v1:
  * development: GSE39445 controls, 24 people;
  * transfer: GSE48113 controls, 22 people;
  * reference rhythms: GSE56931 baseline, 14 people;
  * 11,662 shared genes.
* **One sample per person.** For each of 20 draws, one control sample is picked at random per person,
  in both development and transfer. Draw d uses seed (20261213, 4242, d). A person's error is the mean
  over the 20 draws, and the reported error is the mean over people.
* **Folds and scoring.** The 5 folds by person are the same as in blood_v1 and are reused for every draw.
  * Training uses only the training people's single samples.
  * Calibration (rotation and reflection) is learned on those samples' draw times.
  * Held-out samples are scored by absolute clock-time error in hours.
* **Centring.** No step uses a person's own mean.
  * Cross-validation: genes are centred on the training people's mean.
  * Transfer: GSE48113 is centred on its own cohort mean, as a tumour cohort would be, then shifted to the
    development mean.
  * Each held-out sample's phase is inferred on its own. A unit test checks that predicting one person
    alone gives the same answer.
* **The reference.** GSE56931 is still fitted with person-centred cosinors. It is an external timed
  atlas that supplies gene phases and amplitudes, the kind of resource a tumour study could also use.
  This is supervision CYCLOPS does not get; that difference is stated, not hidden.

### Arms

* `hybrid`: the blood_v1 hybrid, with the person mesor replaced by the training cohort mean. Settings
  as in blood_v1: 100 genes, 5 passes, shrinkage λ = 1, clock-gene seed.
* `cyclops`: as published, on the reference's top 200 cyclers, training-sample scaling. Seed = draw + 1.
  The per-person-centred `cyclops_centred` of blood_v1 cannot exist here.
* `slides`: the slides model on its 15-gene panel.
* `clock_pca`: the simple baseline.
* `frozen_ref` and `seed_only`: reference cosines with no refit, on the top 100 reference genes and on
  the clock genes.
* `hybrid_noshrink`, `hybrid_pcaseed` and `hybrid_datadriven`: one factor changed at a time.
  `hybrid_datadriven` uses no external timing at all.
* `penn` is optional (torch).

## Stop rule (fixed before the run)

* **S1, beats CYCLOPS.** In cross-validation, `hybrid` beats `cyclops` and `slides` each by at least 0.5 h,
  with the upper end of the 95% person-bootstrap CI of the paired difference below 0.
* **S2, not chance.** The hybrid's CV error is below the time-permutation null, p ≤ 0.05.
  * The null permutes training draw times before calibration, across all draws and folds.
  * 999 permutations.
* **S3, transfers.** Transfer error ≤ CV error + 0.5 h.

**SUPPORTED** if S1–S3 all hold: the hybrid becomes the candidate for one-sample cohorts. The next test is
then an independent timed human set with one sample per person. Otherwise **STOP**: the method should not be
taken to tumours on this evidence.

Reported without being stop checks:

* `hybrid − frozen_ref`. If this difference is ≥ 0, the data-driven refit adds nothing with one sample per
  person, and any gain belongs to the reference itself. On synthetic data it is +0.35 h, so the refit hurts.
* `hybrid − clock_pca`, and `hybrid_datadriven` (the PENN-style claim with no external timing).
* Shuffled-reference null: 20 draws of random reference phases with amplitudes kept, refitted on the
  first 5 data draws.
* The cost of losing person means: one-sample hybrid error minus blood_v1's 3.34 h.

## Synthetic check

`--source synthetic --draws 5 --null-draws 2 --permutations 99 --cyclops-epochs 100`, 16 s. CV error:

| Arm | CV error |
|---|---|
| hybrid | 1.74 h |
| cyclops | 4.42 h |
| slides | 3.87 h |
| clock_pca | 2.74 h |
| frozen_ref | 1.39 h |
| seed_only | 2.97 h |
| hybrid_datadriven | 2.87 h |

S1–S3 pass and the verdict is SUPPORTED. The pipeline runs end to end, and synthetic data say nothing about
blood.

## Running it

```
python extensions/blood_benchmark/single.py --source geo --out extensions/blood_benchmark/results/single_v1
```

Outputs, as in blood_v1: `per_sample.tsv.gz` (with a `draw` column), `summary.tsv`, `paired.tsv`,
`null.tsv`, `decision.tsv` and `run_config.json`.

## Result: single_v1 (2026-12-13), verdict STOP

Run on the Mac, 22 min: `python3.12 single.py --source geo --arms <9 arms> penn --out results/single_v1`, 20 draws, 999 time permutations, 20 shuffled-reference draws. Design committed first (cfe843b).

Mean absolute clock-time error, hours (CV, 24 people / transfer, 22 people): frozen_ref 3.82 / 3.25; clock_pca 4.81 / 5.06; slides 4.98 / 5.07; seed_only 5.04 / 5.41; cyclops 5.28 / 5.15; penn 5.60 / 5.63; hybrid_datadriven 5.62 / 6.04; hybrid_pcaseed 5.82 / 5.82; hybrid_noshrink 5.88 / 5.78; hybrid 5.91 / 5.62. Chance is about 6 h.

Stop checks: S1 fails (hybrid is 0.63 h worse than cyclops, CI +0.26 to +1.02, and 0.93 h worse than slides, CI +0.53 to +1.31). S2 fails (time-permutation p = 0.293; null median 6.00 h). S3 passes. Shuffled reference: median 5.81 h, level with the hybrid.

What this supports:
* With one sample per person the hybrid's data-driven refit fails. The gene screen picks 100 genes from about 8,700 using about 19 training samples, without person means to remove between-person differences, so it mostly selects noise and the passes lose the reference signal. Every hybrid variant is near chance.
* The frozen reference cosines (no refit) were the best arm: 2.09 h better than the hybrid (CI +1.59 to +2.57 in the hybrid's disfavour), and 1.46 h better than CYCLOPS in CV. This comparison was not a pre-registered stop check, so it is a lead, not a result.
* CYCLOPS and PENN are close to chance in this setting.
* Together with blood_v1: the hybrid's claim to beat CYCLOPS does not hold, with several samples per person (tie with person-centred CYCLOPS) or with one (loses).

Next test (not run): frozen reference cosines as the pre-registered candidate against CYCLOPS and clock_pca, one sample per person, on an independent timed human set (GSE113883, RNA-seq, downloaded but not yet loaded).
