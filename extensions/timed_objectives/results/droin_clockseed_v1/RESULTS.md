# Clock-seeded discovery on GSE145197: results (run 2026-12-11)

**Run:** Bocconi HPC, one CPU job, `run_donorscreen.slurm --arms clock_panel clock_seed clock_seed_iterate
--out results/droin_clockseed_v1`, seed 20261203, 999 permutations. 4,918 cells, 10 mice. Code:
`claude/faithful-dcpr-penn` at `cf665b1` (HPC copy not a git checkout). Outputs in this folder were
copied back and inspected. Scoring and the paired baseline are as in `../droin_donorscreen_v1/RESULTS.md`.
Chance is about 6 h. This is an **extension**, not part of the slide reproduction.

## Method

This is DCPR's seeded mode, using no timed reference. The slides' clock panel gives only the rough order
(PCA of training-mouse pseudobulks). PENN's cosine screen then picks 100 **non-clock** genes, and each
gene is fitted as level + cosine of phase. The held-out mouse is read from those genes alone (no clock
gene enters the readout). `clock_seed_iterate` re-reads the training mice from the learned genes and
rescreens until the phases stop moving. Atger enrichment of the learned genes is the independent check.
The clock-peak check is not independent here, because the seed used the clock genes.

## Balanced scenario

| arm / read | error (h) | vs slides KNN + uniformity (3.13 h): paired diff [95% CI], mice better | learned genes rhythmic in Atger (candidates 18%) | ZT0–ZT6 gap (truth 6) |
|---|---|---|---|---|
| clock_panel / random pools | 1.52 | −1.61 [−2.47, −0.81], 8/10 | n/a (clock genes) | 9.2 |
| clock_panel / single cells | 2.45 | −0.68 [−1.47, +0.21], 7/10 | n/a | 9.1 |
| clock_seed / pseudobulk | 1.99 | −1.14 [−2.14, −0.09], 6/10 | 45% | 3.4 |
| clock_seed_iterate / pseudobulk | 1.76 | −1.38 [−2.16, −0.58], 9/10 | 55% | 6.7 |
| clock_seed_iterate / single cells | 1.82 | −1.31 [−2.00, −0.63], 8/10 | 55% | 6.3 |
| clock_seed_iterate / KNN pools | 1.83 | −1.30 [−2.18, −0.37], 8/10 | 55% | 7.0 |

All permutation p ≤ 0.001.

- **Genes found from the data, outside the clock panel, carry time on unseen mice.** They do it as well
  as the trained CYCLOPS on random pools (−0.02 h [−0.76, +0.56]) and as well as the clock panel itself
  at mouse level (+0.03 h [−1.32, +1.22]).
- **They are enriched for rhythm, not batch.** 55% are rhythmic in the independent Atger series,
  against 18% of candidates, which is 3×. Only 11 of 404 distinct learned genes are ribosomal, compared
  with 69 of 304 in the reference-free screen. Held-out clock-gene peaks land 0.8 h from Atger (not
  independent, see above).
- **Error is the same for every read** (1.75–1.83 h for pseudobulk, pools, KNN and single cells), while
  the clock panel degrades to 2.4 h on single cells and KNN. The paired single-cell gain over the
  clock panel is −0.63 h [−1.52, +0.32] (6/10 mice). That is suggestive, but 10 mice do not establish it.
- **Spacing improved in the balanced design.** The ZT0–ZT6 gap is 6.7 h with the learned genes,
  against 9.6 h with the clock panel. That is close to the 6.9 h of Atger anchoring with 100 genes.
- **Iteration matters** (1.99 → 1.76 h; gap 3.4 → 6.7 h).

## Where it fails

- **`half_cycle`** (5 mice, 2 times): 4.9–6.2 h. A cosine screen on two bunched times is degenerate:
  any gene that differs between them fits. This is the documented gauge limit.
- **`dominant`** (ZT0 mice keep 500 cells, the others 100): 3.0–3.3 h, against 1.5 h for the clock
  panel. The learned genes are screened on 9 pseudobulks, 6 of them from only 100 cells, so the screen
  is sensitive to pseudobulk depth. Learned sets need deep, balanced donor pseudobulks.

## What it establishes

On mouse liver with 4 balanced collection times, the slides' clock panel can seed a data-driven set of
non-clock rhythmic genes. That set recovers collection time on held-out mice 1.3–1.4 h better than the
slides' pipeline at every read level. It is enriched for independently rhythmic genes, and it needs no
uniformity loss, no KNN and no timed reference. This is the DCPR/PENN idea in the form that works here.
It does not fix bunched times, and it does not show transfer to another tissue, species or to cancer.

## Limits

10 mice, 4 times, one seed, one data set. The `clock_seed` arms were added after the reference-free
screen failed. They were motivated by that failure, so treat them as one further prespecified variant
on the same 10 mice, not as an independent confirmation.
