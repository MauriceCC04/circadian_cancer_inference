# GSE145197 timed-objective benchmark at 1,000 epochs (run 2026-12-10/11)

**Why:** a check on synthetic cells (`../synthetic_epochs_check/`) suggested that two losses were
not converged at 200 epochs. This run repeats the full `droin_v1` grid with five times the
training to see whether any finding changes.

**Run:** Bocconi HPC, 4 array tasks × 27 arms, all 108 arms completed. Settings are identical to
`droin_v1` (same seed 20261203, 3 restarts, k = 50, 999 permutations) except `--epochs 1000`.
Fit time summed over arms was 48 hours (cosine L1 1.3 h; the other three losses 14–18 h each).
The HPC copy was not a git checkout, so `git_commit` in the run configs is empty; the code is
the PR 9 branch at `9951252`.

This is an **extension** (slide 26 future work), not part of the slide reproduction.

## Result: no finding changes

Across the 108 arms, the 200-epoch and 1,000-epoch results correlate at 0.97 (leave-one-mouse-out
error) and 0.98 (R of mouse mean phases). The median absolute change is 0.12 h in error and 0.004
in R. For the clock-panel arms the changes are about the size of the seed-to-seed spread already
measured at 200 epochs (`../droin_clock_seeds_v1/`).

| Finding (from `droin_v1`) | 200 epochs | 1,000 epochs | Verdict |
|---|---|---|---|
| Best arm: clock genes + random pools + uniformity loss, error | 1.71 h | 1.72 h | stands |
| KNN pools worse than random pools (same arm, KNN) | 2.93 h | 2.90 h | stands |
| Seed-free gene sets at chance, balanced (24 arms; chance ≈ 6 h) | 6.0–11.3 h, none p < 0.05 | 6.1–11.3 h, none p < 0.05 | stands |
| Held-out clock genes do not follow seed-free phase (max cosinor R², balanced) | 0.014 | 0.015 | stands |
| Uniformity loss hides clustering: half cycle, KNN, R (truth 0.72) | 0.23 | 0.23 | stands |
| Plain CYCLOPS keeps it: half cycle, KNN / single, R | 0.71 / 0.78 | 0.72 / 0.78 | stands |
| Random pools hide clustering for plain CYCLOPS: half cycle, R | 0.18 | 0.25 | stands |
| Cosine L1 collapses mice to one phase: balanced, KNN / single, R (truth 0) | 1.00 / 0.99 | 1.00 / 1.00 | stands |
| Cosine L1 error in those arms | 11.5 / 10.5 h | 11.4 / 11.3 h | stands |
| Distance-preserving collapses: balanced, clock, R | 0.86–1.00 | 0.87–1.00 | stands |

The cosine L1 and distance-preserving collapse is therefore not undertraining. Seed-free genes
at chance is not undertraining either.

## What did move

- **Plain CYCLOPS, half cycle, clock genes:** held-out error improved from 1.88 to 1.56 h (KNN)
  and from 1.36 to 0.93 h (single cells). Both are inside or at the edge of the 200-epoch seed
  range, so this is at most a small gain.
- **Seed-free arms, half cycle:** a few errors dropped sharply (screened + KNN + cosine L1 from
  5.5 to 3.0 h; mixed + random pools + distance-preserving from 6.3 to 2.3 h). These are not
  evidence of time recovery. The scenario has 5 mice at 2 time points, so the whole-mouse
  permutation test cannot go below p = 0.109, these arms sit at p = 0.20–0.41, and the held-out
  clock genes still do not follow the phase (cosinor R² ≤ 0.02 in those arms). Other half-cycle
  seed-free arms moved the other way by similar amounts.
- **Plain CYCLOPS, dominant, KNN:** error worsened from 4.46 to 5.70 h and R rose from 0.42 to
  0.57 (truth 0), outside the 200-epoch seed range. Longer training without the uniformity term
  made this arm more concentrated, not less.

## Convergence records

The selected checkpoint was late in most fits (median epoch 855 of 1,000), yet the evaluation
objective improved by a median of 0.008% over the second half of training (largest 3.6%). The
objective keeps creeping down without changing the phases. On these data, 200 epochs were enough.

## Why the synthetic check differed

The synthetic check used 1,500 cells, so 200 epochs were 1,200 gradient steps. The real fits had
1,600–4,000 steps at 200 epochs. The synthetic warning was real for that size but did not
transfer.

## Limits

One seed at 1,000 epochs. Mouse liver, 4 scheduled times, 10 mice. Simplified versions of the
papers' models (no deep encoder, no layer-wise pretraining, no learnable period).
