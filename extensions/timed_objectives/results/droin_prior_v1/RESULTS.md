# Reference prior on GSE145197: results (run 2026-12-11)

**Run:** Bocconi HPC job 820097, `run_prior.slurm` (`prior.py --source droin`), seed 20261203,
999 permutations. Code: branch `claude/faithful-dcpr-penn` at `d62decd` (the HPC copy is not a git
checkout). 10 mice, mouse pseudobulks, leave one mouse out. Reference: top 30 / 100 / 300 genes of
the Atger bulk liver series (`atger_rhythmic_reference.tsv`).
**Saved output inspected so far:** the log tail (`half_cycle` and `dominant`). The `balanced` rows
are in `prior_summary.tsv` and were not yet read.

This is an **extension** (option 1: make the timed reference the method). No collection time is used
for fitting or for choosing the shrinkage. Errors are absolute ZT hours on the held-out mouse.
Chance is about 6 h.

## Model

Each gene's rhythm (a, b) is fitted to the training mice with a ridge penalty pulling it toward
the Atger value. `lam = inf` fixes the rhythms at the reference (plain anchoring, the comparator);
`lam = 0` lets them move freely from the anchored start. `auto` chooses `lam` by inner
leave-one-mouse-out reconstruction error. The `shuffled_prior` control puts the same reference
rhythms on random expressed genes.

**Relation to CYCLOPS 2.0** (official code, `ranafi/CYCLOPS-2.0` at `56dbacb`): there the
mouse-atlas acrophases of 17 clock genes are used only *after* training, to rotate (and reflect)
the fitted circle, and collection times can optionally enter training as `t * (1 - cos(theta - tau))`
for a subset of samples. CYCLOPS 2.0 does not shrink individual gene rhythms toward a reference.
Our `lam = inf` is the analogue of its fixed-reference alignment; the per-gene shrinkage is closer
to Tempo's prior on clock-gene acrophases.

## Held-out error (hours)

| scenario | genes | lam = inf (fixed) | auto | best finite lam | lam = 0 | shuffled prior (inf / auto) |
|---|---|---|---|---|---|---|
| dominant | 30 | 1.35 | 1.33 | 1.35 (3) | 2.03 | 6.18 / 6.02 |
| dominant | 100 | **0.85** | 0.87 | 0.87 (3) | 1.67 | 5.78 / 5.85 |
| dominant | 300 | **0.73** | 0.76 | 0.76 (3) | 1.18 | 5.60 / 5.68 |
| half_cycle | 30 | 1.67 | 1.75 | 1.69 (0.03) | 1.82 | 2.85 / 3.11 |
| half_cycle | 100 | 0.58 | 0.71 | 0.64 (3) | *0.29* | 6.60 / 7.65 |
| half_cycle | 300 | 0.69 | 0.77 | 0.74 (3) | *0.31* | 8.64 / 8.53 |

ZT0–ZT6 separation in `half_cycle` (truth 6 h): fixed 8.8 / 6.6 / 6.9 h for 30 / 100 / 300 genes;
`lam = 0` 9.0 / 6.4 / 6.5 h; `auto` 8.9 / 7.2 / 7.2 h. Inferred R (truth 0.72): fixed 0.37 / 0.66 /
0.62. `dominant` permutation p = 0.002 for every reference arm. `half_cycle` has 5 mice, so p cannot
go below 0.10.

## What it shows

- **The prior does not improve on fixed anchoring.** Error falls monotonically as `lam` rises in
  `dominant`, and `lam = inf` is best or within 0.03 h of best. The label-free choice mostly picks
  `lam = 1` to `3` and lands within 0.1 h of fixed.
- **`lam = 0` in `half_cycle` (0.29 h) is not evidence for free rhythms.** Error is non-monotonic in
  `lam` there (0.29, 1.92, 1.69, 0.88, 0.73, 0.64, 0.58 h for 100 genes), and with 4 training mice
  at 2 times, free rhythms nearly interpolate the training set. The same setting is the worst
  reference arm in `dominant`. Five mice cannot separate this from noise.
- **The time signal is rhythm, not batch.** Putting the reference rhythms on random genes gives
  5.6–8.6 h everywhere with 100 or 300 genes. (At 30 genes in `half_cycle` the control reads 2.8–3.1 h
  but collapses all mice to one phase, R 0.97, p 0.5–0.9.) This addresses the batch concern from the
  anchor-then-expand run for anchored panels, though not for learned panels.
- **This is the expected outcome on liver.** A prior can only help where the reference is wrong.
  Atger is the same species, tissue and light schedule, so its rhythms already fit; letting them move
  only adds variance. The test of a prior is a reference that does *not* match the target.

## Caveats

- **Clock genes were not held out** in this run: 3, 6 and 8 of the top 30 / 100 / 300 reference
  genes are clock-panel genes. The v2 code removes them and validates each arm's phases against
  the Atger clock-gene peaks (`clock_peak_error_hours`). The conclusion above does not depend on this
  (all arms share the same panel), but the absolute errors are not clock-independent.
- 10 mice, 4 times, one data set; `half_cycle` has 5 mice.
- Synthetic check (v2 code, 100 genes, reference peaks perturbed by 3 h SD and amplitudes by 0.3–2×):
  fixed 7.1 h, `lam = 0.03` 0.55 h, `auto` 0.70 h. The rescue works only in a narrow band of `lam`
  (0.01–0.1); `lam = 0` drifts (6.2 h) because reconstruction error cannot see a rotation of the time
  frame. A reference-gene cross-validation selector was tried there and did worse than `auto`
  (1.7 h), so it was dropped.

## Next experiment, if this line continues

Run v2 on liver with a deliberately miscalibrated Atger reference
(`--ref-noise-hours 3 --ref-amp-scale 0.3 2`), with clock genes held out. It asks the only question
the prior can answer: does shrinkage rescue a wrong reference on real data? A common shift
(`--ref-shift-hours`) cannot be rescued by any label-free method and would only confirm that.
