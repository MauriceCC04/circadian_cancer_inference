# GSE145197 timed-objective benchmark: results (run 2026-12-10)

**Run:** Bocconi HPC, 4 array tasks × 27 arms, all 108 arms completed with no errors.
The settings were 200 epochs × 3 restarts, k = 50, 999 permutations, and one seed (20261203).
There were 4,918 cells (≤ 500 per mouse) and 8,426 genes. Code: PR 9 branch at `7fac99a`. The
HPC copy was not a git checkout, so `git_commit` in `run_config_task*.json` is empty.

This is an **extension** (slide 26 future work). It uses mouse liver with 4 scheduled times and
10 mice. It does not test human breast cancer, and it is not part of the slide reproduction.

## How to read the numbers

- Chance level is about 5.7 h (the median of the permutation null).
- A model that gives every mouse the same phase scores **12 h** under leave-one-mouse-out
  registration (checked with `register()`). So an error of 10–12 h means the mice collapsed to
  one phase, and a small permutation p in those rows is meaningless.
- `inferred_R_mouse_means` is the concentration of the 10 (or 5) mouse mean phases. The true
  values are 0 in `balanced` and 0.72 in `half_cycle`.
- `dominant` keeps the mouse-level truth at R = 0 and changes only cell counts. Its cell-weighted
  true R is 0.545. The run predates the `*_cell_weighted` columns; the numbers below were
  recomputed from `per_mouse.tsv`.

## 1. Only the fixed clock panel carries time information

Leave-one-mouse-out error in the `balanced` scenario, in hours:

| genes / input | uniformity | plain | cosine L1 | distance |
|---|---|---|---|---|
| clock / random pools | **1.71** (p = .001) | 2.44 | 2.39 | 7.57 |
| clock / KNN | 2.93 | 3.44 | 11.49 (collapsed) | 8.78 |
| clock / single cells | 3.05 | 5.78 | 10.51 (collapsed) | 10.42 (collapsed) |
| screened (seed-free) | 6.1–6.8 | 6.0–7.6 | 6.3–6.9 | 9.2–11.3 |
| mixed | 6.4–6.7 | 6.6–7.0 | 6.0–6.9 | 9.3–11.2 |

- **Seed-free selection (PENN/DCPR idea) failed.** Every screened arm is at chance, with
  p = 0.37–0.82. The held-out clock genes do not follow the phase it finds (cosinor R² 0.002–0.014,
  against 0.03–0.15 for clock-panel fits). The screen locked onto another axis of variation, most
  likely zonation, but this run did not save the selected genes to confirm it. They are recorded
  from now on (`full_fit_genes`).
- **Mixing destroys the signal.** Adding 100 screened genes to the clock panel brings error back
  to chance.

## 2. KNN minibulks were worse than random pools from the same mouse

At the same k = 50 with clock genes, random pools beat KNN for every objective (1.71 vs 2.93 h
with the uniformity loss). KNN was barely better than single cells (2.93 vs 3.05 h). Choosing
neighbours by clock-gene similarity added no time information beyond what pooling gives. A random
pool from one mouse is effectively that mouse's pseudobulk. The time signal sits at the
animal/donor level, which bears on slides 17–19. Note that the slides' KNN pooled across donors;
here every pool stays within one mouse.

## 3. The uniformity loss erased truly clustered phases

In `half_cycle` (true R = 0.72):

| clock genes | uniformity | plain | cosine L1 | distance |
|---|---|---|---|---|
| KNN: R (in-sample error, h) | 0.23 (2.4) | **0.71 (0.23)** | 0.96 (1.9) | 0.95 (1.7) |
| single: R (in-sample error, h) | 0.20 (2.6) | **0.78 (0.38)** | 1.00 (2.7) | 0.98 (2.2) |
| balanced, KNN, for comparison (true R = 0) | 0.05 | 0.09 | 1.00 | 0.94 |

- **The uniformity loss.** It reported near-uniform phases both when the truth was uniform and
  when it was concentrated. In this setting it cannot tell a uniform population from a clustered
  one, which supports the audit's concern about slides 12 and 22–23.
- **Removing the loss.** Without it (`plain`), the same model followed the truth in both
  directions (0.09 → 0.71 in this seed; 0.46–0.71 over 4 seeds, see Replication) and placed the mice within about 15–25 minutes in-sample. This held for
  KNN and single-cell inputs only. With random pools, `plain` also spread the phases out
  (R = 0.18), so removing the loss is not enough on its own.
- **The borrowed objectives did not fix it.** With KNN or single-cell inputs, cosine L1 and
  distance-preserving reported high concentration whatever the truth was (distance-preserving with
  every input), so they replace imposed uniformity with imposed clustering.
  L1 fitting of sparse, zero-heavy inputs plausibly pulls toward a constant.

## 4. Mixed or null results

- **`dominant` scenario.** The cell-weighted readouts sit near the truth (0.545) for the
  clock-panel uniformity, plain and cosine arms (0.39–0.70). Distance-preserving over-concentrates
  (0.78–0.98). It does not discriminate between the arms much.
- **Half-cycle permutation p.** Five mice allow only 10 distinct label permutations, so no
  half-cycle p can go below about 0.1.


## Replication: 4 seeds of the clock-panel arms (added 2026-12-10)

Seeds 1–3 (`../droin_clock_seeds_v1/`, 108 arms, no errors) were pooled with seed 20261203 from
this run. All values are min–max over the 4 seeds.

- **Random pools beat KNN in every seed and every objective** (balanced). KNN error minus
  random-pool error: 1.04–1.88 h with the uniformity loss, 0.53–1.00 h without it. The best arm
  (clock, random pools, uniformity loss) gives 1.71–1.82 h, with p = 0.001–0.004 against a null
  median of 5.7 h. **Holds.**
- **The uniformity loss suppresses real clustering, but less starkly than seed 0 suggested.**
  The readout is the change in mouse-mean R from `balanced` to `half_cycle`; the true change
  is +0.72.

  | input | uniformity | plain | cosine L1 | distance |
  |---|---|---|---|---|
  | KNN | +0.04 to +0.22 | **+0.40 to +0.63** | −0.04 to 0.00 | −0.01 to +0.02 |
  | single | +0.13 to +0.19 | −0.01 to +0.49 | −0.02 to +0.06 | −0.03 to +0.01 |
  | random | −0.04 to −0.01 | −0.06 to +0.05 | 0.00 to +0.08 | −0.02 to −0.01 |

  With the uniformity loss and KNN input, half-cycle R stayed at 0.23–0.27 in all seeds. Without
  the loss, it reached 0.46–0.71 (median 0.51). Seed 0's 0.71 was the top of that range, and the
  single-cell version is unstable across seeds. Removing the loss lets about half to most of the
  true clustering through with KNN input. **Holds in direction; the size is seed-dependent.**
- **Random pools hide clustering for every objective** (shift close to 0). They give the most
  accurate times but no concentration signal. Pooling choice alone decides whether the
  concentration readout can work.
- **Cosine L1 and distance-preserving stay stuck.** Their R does not move with the truth, and
  their errors are again collapse-level (9–12 h). **Holds.**
- **`dominant`.** True cell-weighted R is 0.545. The cell-weighted readouts are 0.55 (uniformity,
  KNN), 0.64 (plain, KNN), 0.41 (uniformity, random) and 0.74–0.98 (distance-preserving). They
  separate the arms little.

## Caveats

- Four seeds for the clock-panel arms, one for the screened and mixed arms.
- The scheduled collection time is not each cell's own phase, and zonation and library effects
  are present.
- The cosine and distance arms are simplified versions of the papers: a linear encoder, no
  pretraining and a fixed period. They test the losses, not the full published methods.

## What it means for the original claims

| Claim | Effect of this run |
|---|---|
| Slides 12 and 22–23: uniform phases indicate a functional clock | Weakened. On timed data, the uniformity loss produced near-uniform phases even when the true times were clustered. |
| Slides 17–19: KNN minibulk preserves temporal structure | Not supported here. Same-mouse random pools did better. |
| Seed-free genes as a fix for scarce data | Not supported on single-cell liver. |
| Whether inferred phase tracks circadian time at all | Partly: a clock-panel CYCLOPS recovers mouse collection time to about 1.7–3 h. |

## Next

1. Done: clock-panel arms replicated with 3 more seeds (section above).
2. Re-run `screened` with the gene lists saved, to name what it found.
3. Benchmark Tempo on the same cells.
