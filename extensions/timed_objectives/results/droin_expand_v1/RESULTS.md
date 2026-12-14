# GSE145197: more genes with anchored time (run 2026-12-11)

**Run:** Bocconi HPC, one CPU job, `expand.py --source droin`, seed 20261203, 999 permutations.
4,918 cells, 8,426 genes, 10 mice. Code: PR 9 branch at `9951252` (the HPC copy is not a git
checkout). No model training is involved.

This is an **extension** (slide 26 future work), not part of the slide reproduction. Mouse liver,
4 scheduled times. Errors are for each mouse's mean phase against its collection time, in
absolute ZT hours with no registration step. Chance is about 6 h.

## A. Panel size: more reference genes, rhythms fixed

The panel is the ten clock genes, or the N most rhythmic genes of the independent Atger bulk
liver series, each with its reference rhythm held fixed.

**All four times (balanced), error in hours:**

| Panel | Mouse pseudobulk, anchored | Mouse pseudobulk, projection | KNN pools, projection | Single cells, projection |
|---|---|---|---|---|
| 10 clock genes | 1.28 | 1.39 | 1.43 | 2.36 |
| top 30 | 0.97 | 0.97 | 1.09 | 1.93 |
| top 100 | 0.78 | 0.80 | 0.73 | 0.98 |
| top 300 | 0.79 | 0.82 | 0.72 | 0.66 |
| top 1,000 | 0.87 | 0.86 | 0.86 | 1.44 |

All have permutation p = 0.001.

- **Error falls from 1.3 h to about 0.8 h** with 100 to 300 reference genes, then rises slightly at
  1,000.
- **Single cells become usable.** With 300 genes, the cells of one mouse agree with each other
  (median within-mouse R 0.80, against 0.37 with the clock panel) and the mouse mean is within
  0.66 h. With 1,000 genes this degrades (R 0.60, 1.44 h).
- **The ZT0 to ZT6 separation approaches the truth** (6 h): 9.4 h with the clock panel, 6.9 h with
  100 or more genes (anchored pseudobulk).

**ZT0 and ZT6 mice only (bunched; true R 0.72, true separation 6 h), mouse pseudobulk:**

| Panel | Anchored: error | Anchored: R | Anchored: separation | Projection: error | Projection: R | Projection: separation |
|---|---|---|---|---|---|---|
| 10 clock genes | 1.30 h | 0.46 | 8.4 h | 2.90 h | 0.16 | 11.7 h |
| top 30 | 0.89 h | 0.56 | 7.6 h | 3.04 h | 0.18 | 11.9 h |
| top 100 | 0.59 h | 0.65 | 6.6 h | 2.91 h | 0.18 | 11.8 h |
| top 300 | 0.69 h | 0.62 | 6.9 h | 2.88 h | 0.18 | 11.7 h |
| top 1,000 | 0.81 h | 0.58 | 7.3 h | 2.88 h | 0.18 | 11.6 h |

- **The anchored estimator recovers bunched times** almost correctly with 100 genes (R 0.65
  against 0.72; separation 6.6 h against 6 h).
- **The projection estimator fails on bunched times at every panel size**, for pseudobulk, pools
  and single cells alike (separation 10.5 to 12 h). It centres each gene on the sample mean, which
  is wrong when the samples do not cover the cycle. More genes do not fix this. The anchored
  estimator is implemented only for mouse pseudobulk.
- The bunched scenario has 5 mice, so its permutation p cannot go below 0.109.

## B. Anchor, then expand: rhythms learned from anchored time

Leave one mouse out. On the other nine, phase comes from the ten anchored clock genes with no
labels, every other sufficiently expressed gene is fitted to that phase, and the best N are
kept. The held-out mouse's time is read from those genes alone (no clock genes).

| Genes used on the held-out mouse | Error | Permutation p |
|---|---|---|
| 10 anchored clock genes (same folds) | 1.59 h | 0.001 |
| 30 learned genes | 1.66 h | 0.001 |
| 100 learned genes | 1.28 h | 0.002 |
| 300 learned genes | 1.38 h | 0.001 |
| 30 / 100 / 300 random candidate genes, same fitting | 3.18 / 2.47 / 2.29 h | not tested |

- **Genes learned without any known rhythm carry time on an unseen mouse** as well as the anchor
  panel does (1.3 to 1.7 h against 1.6 h). With 10 mice, the differences between these rows are
  not distinguishable.
- **The selected genes are enriched for independently known rhythmic genes.** 45 to 73% of them
  are rhythmic in the Atger reference, against 18% of candidates. Their learned peak times differ
  from the reference peak times by a median of 0.6 to 1.0 h.
- **Selection is moderately stable:** 36 genes are in the top 100 in all ten folds (318 distinct
  genes across folds).
- **Random genes also do far better than chance** (2.3 to 3.2 h). Many liver genes vary with time
  of day, and mice collected at the same time were probably processed together, so part of this
  signal could be batch and not rhythm. The enrichment and peak-time agreement above are the
  evidence that the selected genes are circadian; the held-out error alone is not.

## What this establishes

- With an external timed reference, phase estimates improve with more reference genes, and
  clustered true times are reported as clustered. This is the property the slides' method lacks.
- The clock panel can bootstrap a larger gene set from untimed data, and that set gives time
  evidence that does not reuse the clock genes (the independent check slides 24 to 25 lack).

## Limits

- Reference, test cells and species are all mouse liver: a best case. The top Atger genes are
  liver-rhythmic and will not transfer to breast tissue.
- 10 mice, 4 time points, one seed. Time and processing batch may be confounded.
- Bunched-times results rely on the anchored estimator, which works on mouse pseudobulk only.
- No knockout or arrhythmic control yet.
