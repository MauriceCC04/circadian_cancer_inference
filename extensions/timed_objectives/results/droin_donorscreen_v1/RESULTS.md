# Donor-level clock-free discovery on GSE145197: results (run 2026-12-11)

**Run:** Bocconi HPC, one CPU job, `run_donorscreen.slurm` (`donorscreen.py --source droin`), seed
20261203, 999 permutations. 4,918 cells, 8,426 genes, 10 mice. Code: `claude/faithful-dcpr-penn` at
`f63fc0f` (the HPC copy is not a git checkout). Outputs in this folder were copied back and inspected.
Scoring is the slides-baseline protocol (rotation and reflection from training mice). The paired
comparison is against the saved `droin_v1` + `droin_clock_seeds_v1` runs (4 seeds, same cells and mice).
Chance is about 6 h.

This is an **extension**, not part of the slide reproduction.

## 1. The reference-free donor screen failed on liver

Balanced scenario, mouse pseudobulk read:

| arm | error (h) | p | clock peak error (null ≈ 6 h) | selected genes rhythmic in Atger (candidates 18%) |
|---|---|---|---|---|
| donor (between-mouse screen) | 5.45 | 0.36 | 5.3 | 13% |
| donor_once | 7.58 | 0.83 | 9.2 | 11% |
| donor_n300 | 5.84 | 0.46 | 7.5 | 24% |
| cellvar | 5.57 | 0.36 | 6.8 | 10% |
| cellorder | 6.31 | 0.55 | 8.3 | 10% |
| all_genes (no screen) | 4.12 | 0.14 | 1.5 | 23% |
| random genes | 5.36 | 0.35 | 5.5 | 23% |
| clock_panel (not clock-free) | **1.72** | 0.001 | 0.9 (not independent) | n/a |

The other units (random pools, KNN, single cells) and the `dominant` scenario give the same picture.

**Why it diverged from the synthetic check.** The between-mouse screen did what it was built to do.
But in these ten mice the largest between-mouse variation is not time. The genes it kept most often
across folds are ribosomal proteins (RPL41, RPL13, RPL36, RPS15 and others: 7 of the 8 genes kept in every fold, and 69 of the 304 distinct genes kept in any fold), which suggests capture or
technical quality that differs by mouse. The rest are pericentral zonation markers (GLUL, OAT, CYP1A2,
RNASE4, CYP4A10/12A), which suggests that each mouse's dissociation sampled a different portal/central
mix. The selected genes are *depleted* for independently rhythmic genes (13% vs 18% of candidates).
The synthetic data had non-circadian mouse effects but no technical or composition axis that
outweighed the rhythm. This is the confound the project instructions warn about (composition, depth).

**Verdict.** With 10 animals at 4 times, nothing in the data alone singles out time. The dominant
between-animal structure is composition and technical, and the rhythm is a smaller component that
can only be found with gene-level prior knowledge. Regressing out per-mouse composition and ribosomal
fraction is the one remaining reference-free fix. But with 9 training mice it spends the degrees of
freedom the 2-D time signal needs, and it would be one more variant tried on the same 10 mice. It is
not worth pursuing on this data set. A reference-free test needs many donors with continuous times.

## 2. What does beat the slides: drop KNN and the uniformity loss

Same run (fresh). The `clock_panel` arm uses the slides' clock panel, a pseudobulk PCA for order, a
per-gene cosine fit and a Poisson read. There is no training, no uniformity loss and no KNN.

| clock_panel read | error (h) | vs slides KNN + uniformity (3.13 h, 4 seeds): paired diff [95% CI], mice better |
|---|---|---|
| random pools | 1.52 | −1.61 [−2.47, −0.79], 8/10 |
| pseudobulk | 1.72 | −1.41 [−2.56, −0.14], 8/10 |
| KNN pools | 2.39 | −0.75 [−1.59, +0.22], 6/10 |
| single cells | 2.45 | −0.68 [−1.50, +0.19], 7/10 |

Against the trained CYCLOPS on random pools (1.77 h), random-pool `clock_panel` differs by −0.25 h
[−0.74, +0.25]. So a linear cosine model with no training matches the trained autoencoder once KNN is
dropped. The improvement over the slides comes from the pooling rule, not from the network or the loss.
Within-mouse R is 0.96 for random pools against 0.60 for KNN pools: KNN pooling scatters cells that
were all collected at one time.

**Still not fixed:** bunched times. In `half_cycle` ZT0 and ZT6 come out 10.2 h apart (truth 6) and
R is 0.21 (truth 0.72). This is the expected gauge limit of any reference-free spacing with four times.

## Next

`clock_seed` (added after this run): DCPR's seeded mode without a timed reference. The clock panel
gives the rough order; PENN's cosine screen picks 100 non-clock genes; the held-out mouse is read from
those alone. Atger enrichment of the learned genes is the independent check. On synthetic data:
0.25 h, 60% rhythmic against 2% of candidates. The question for liver is whether it holds clock_panel's
~1.5–1.7 h with genes disjoint from the seed, and whether those genes are enriched for rhythm.
