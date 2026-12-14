# Reference-anchored phase on GSE145197: results (run 2026-12-10)

**Run:** Bocconi HPC, one job, 24 arms (3 scenarios × 4 units × 2 estimators), no errors.
4,918 cells, 10 mice. Reference: 10 clock genes from the Atger bulk liver time course
(`../../atger_clock_reference.tsv`): ARNTL, CLOCK, PER1, PER2, CRY1, CRY2, NR1D1, NR1D2, DBP, NFIL3.
Code: PR 9 branch at `7b5eb76`. The estimators are deterministic; only the pools depend on the seed.

This is an **extension**. No Droin collection time enters any estimate: there is no registration,
no rotation and no reflection. Errors below are absolute, in ZT hours. Chance is about 6 h.

## 1. Mouse pseudobulk: absolute time without any labels

| scenario | estimator | error (h) | p | ZT0–ZT6 gap (truth 6) | R of mouse phases (truth) |
|---|---|---|---|---|---|
| balanced | projection | 1.39 | 0.001 | 8.3 | 0.08 (0) |
| balanced | anchored | 1.28 | 0.001 | 9.4 | 0.23 (0) |
| half_cycle | projection | 2.90 | 0.10* | **11.7** | 0.16 (0.72) |
| half_cycle | anchored | **1.30** | 0.10* | **8.4** | 0.46 (0.72) |
| dominant | projection | 1.40 | 0.001 | 8.1 | 0.10 (0) |
| dominant | anchored | 1.40 | 0.001 | 9.0 | 0.22 (0) |

\* Five mice allow only 10 distinct label permutations, so p cannot go below about 0.1.

- **Time is recovered to about 1.3–1.4 h with no labels.** The best learned model needed the
  other mice's collection times to orient its circle and reached 1.7–1.8 h. The two numbers are
  not strictly comparable (leave-one-mouse-out there, none needed here), but anchoring is at
  least as accurate while using strictly less information.
- **No systematic lag.** The best constant offset between inferred and true time is −0.1 to
  +0.5 h. Clock-gene amplitude in the pseudobulks is 0.86–0.91 of the reference amplitude.
- **One mouse drives much of the error.** ZT00A (GSM4308343) reads 3.3–4.2 h early with both
  estimators and in every scenario. Without it the balanced error is 1.0–1.2 h. This also makes
  the ZT0–ZT6 gap read 8–9 h even when all ten mice are fitted.

## 2. Bunched true times: the anchored estimate does not depend on which other mice are present

- **Projection behaves like the learned models.** With only ZT0 and ZT6 mice it pushes them to
  opposite sides (gap 11.7 h, R 0.16) and each mouse's estimate moves by 1.7 h on average
  relative to the ten-mouse fit.
- **Anchored keeps them where they were.** Gap 8.4 h, against 9.4 h for the same mice in the
  ten-mouse fit. Each mouse's estimate moves by 0.5 h on average (0.7 h at most). Absolute error
  stays at 1.3 h, and the mirror solution (5.3 h) was not selected.
- **Concentration is still underestimated** (R 0.46 against a truth of 0.72). The same five
  mice give R 0.34 in the ten-mouse anchored fit, so the shortfall is per-mouse error (mainly
  ZT00A), not an effect of removing the other mice. With five mice, R is a coarse readout.

## 3. Pools and single cells

- **Projection on pools** gives 1.3–1.6 h (random or KNN, balanced and dominant).
  From single cells the mouse-mean phase is still within 2.4–2.6 h, but individual cells scatter
  widely (within-mouse R 0.37, amplitude 0.17 of the reference).
- **Anchored on pools** recovers a near-true gap in `half_cycle` (6.7–7.1 h) but lands on the
  mirror solution for absolute time (5.4–5.5 h, mirror 1.6–3.0 h). Use pseudobulk for it.
- **Anchored on single cells fails**, as on synthetic data (all cells at one phase, R 0.99).
- **KNN pools look less synchronised than random pools from the same mouse.** Within-mouse R is
  0.79 for KNN pools and 0.95 for random pools (balanced, projection). Every cell in a mouse was
  collected at one time, so choosing neighbours by clock-gene similarity adds apparent phase
  spread. This bears on slides 17–19.

## What it means

| Question | Effect of this run |
|---|---|
| Can phase be read in real time without a uniformity loss? | Yes at mouse-pseudobulk level in liver, to about 1.3 h, with rhythms fixed from an independent data set. |
| Is phase concentration measurable? | Better than with learned models: estimates do not move when the population changes. Still coarse with few animals. |
| Does it work per cell? | No. This agrees with the earlier finding that the time signal sits at the animal level. |

## Caveats

- This is the best case for a reference: same species, tissue and light schedule. For human
  breast, a reference would have to come from another source (for example a GTEx-based rhythm
  atlas), and tumours may differ from it in amplitude and peak times, which is the very thing
  under test.
- Ten mice, four scheduled times, one data set.
- The 0.5 threshold on reference R² was fixed before the run. No other variant was tried.
- With trusted amplitude, a damped rhythm reads as bunched phases. This run cannot separate them.
