# Timed-data objective comparison (exploratory extension)

> **Status superseded (2026-12-11):** see [../EXTENSIONS_REPORT.md](../EXTENSIONS_REPORT.md) for current results and status. This file is kept as the method description.

**Status:** full 108-arm run on GSE145197 completed 2026-12-10. Results and their interpretation are in
[results/droin_v1/RESULTS.md](results/droin_v1/RESULTS.md). It used a single seed and needs replication.
This is slide 26 future work (validation on timed data), not a reproduction of slides 10–25,
and nothing here is cited as evidence in `slides_reproduction/SLIDE_VALIDATION_REPORT.md`.

## Question

Slides 12 and 22–23 read a uniform inferred phase distribution as a functional clock and
clustering as disruption. The phases come from a model trained with a uniformity loss.
The question is whether that loss produces the uniformity it is later used to detect.
On data where the true collection times are known and deliberately made non-uniform,
does each objective:

1. recover held-out collection time, and
2. report phase concentration that follows the truth, not the loss?

## Data

Droin et al. 2021 mouse hepatocytes, [GSE145197](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145197).
Ten mice, one each sacrificed at ZT0 (3 mice), ZT6 (2), ZT12 (3) and ZT18 (2).
QC, clock-panel eligibility and the 500-cell-per-mouse sample (seed 321) are the same as in
`slides_reproduction/validate_timed_hepatocytes.py`, so both benchmarks use the same cells.
All genes are kept for the seed-free arms.

## Arms

| Factor | Levels | Source of the idea |
|---|---|---|
| Objective | `cyclops_uniformity` (λ = 0.1, T = 2, lr = 0.003: the frozen slides reconstruction), `cyclops_plain` (λ = 0), `cosine_l1`, `distance_preserving` | Slides; PROTECT/PENN; DCPR |
| Genes | `clock` (slides panel minus CSNK1D/E and RORB), `screened` (seed-free, clock genes excluded), `mixed` (both) | Slides; PENN/DCPR |
| Input | `single` cells; `random` same-mouse pools of k = 50; `knn` same-mouse cosine KNN, k = 50 | Control; slides 17–19 |
| True times | `balanced` (all mice), `half_cycle` (ZT0 + ZT6 mice only), `dominant` (ZT0 mice keep all cells, others 100) | This design |

All objectives share the reconstruction's encoder: linear to R², normalized onto the unit circle.

- **`cosine_l1`.** PROTECT's final loss fits each feature as `L + A cos(ωφ + ψ)` with absolute
  error (q = 1, λ = 0). With a fixed 24-hour period, that curve is exactly a linear decoder from
  the circle, which is what CYCLOPS already uses. So this arm differs from `cyclops_plain` only
  in using L1 instead of squared error. The test `test_cosine_curve_equals_linear_decoder`
  records this identity. The papers' real differences are a deep, layer-wise pretrained encoder
  and (in PROTECT) a learnable period. Neither is implemented here.
- **`distance_preserving`.** Reconstruction MSE plus the cross-entropy between Gaussian pair
  affinities in the standardized input and on the circle (DCPR's second loss term). The input
  bandwidth is the median squared distance; the circle bandwidth is δ = 1. DCPR's exact
  bandwidths are not recoverable from the paper text.
- **`screened`.** Rough order from the first two principal components of training cells (DCPR's
  pre-sort; PENN uses MDE instead). Every candidate gene is cosinor-fitted to that order, and the
  top 100 by F-test are kept. Candidates are the 2,000 most variable genes detected in ≥ 10% of
  training cells. Clock-panel genes are excluded, so their fit to the inferred phase
  (`clock_gene_cosinor_r2`) is an independent check. Selection uses training mice only.
- **Left out on purpose.** DCPR's cosinor-fitted input, which makes the input periodic by
  construction; its attention and matrix-factorization modules; and PROTECT's outlier removal.

## Readouts and what they would establish

- **`lomo_mae_hours`, `permutation_p`.** Leave-one-mouse-out error in hours. Rotation and
  reflection are learned from training mice only. The null permutes whole-mouse times. This tests
  whether the angle tracks collection time at all (the slides never test this).
- **`inferred_R_mouse_means` vs `true_R_collection_times`, and their difference.** This is the
  phase-concentration readout. If `cyclops_uniformity` stays near R = 0 in `half_cycle` and
  `dominant` (true R ≈ 0.72 and higher), while the other objectives follow the truth, then the
  slides' uniformity readout is set by the loss.
- **`kuiper_V_cells_equal_mouse`.** The slides' statistic, on cells.
- **`knn` vs `random` at equal k.** Does choosing neighbours by expression add accuracy, or only
  concentration (slides 17–19)?
- **`clock_gene_cosinor_r2` in the `screened` arm.** Do the held-out clock genes follow a cycle
  found without them? In liver, the screen may instead pick up zonation; inspect the selected
  genes before interpreting this.

In `half_cycle` the five mice allow only ten distinct label permutations, so the smallest
attainable p is about 0.1; that scenario is for the concentration readout, not for testing.

Limits: one tissue in mouse, four scheduled times, ten mice (five in `half_cycle`). Collection
time is not each cell's own phase. Hepatic zonation and library effects can carry signal.
Nothing here transfers directly to human breast cancer.

## Reference-anchored phase (`anchored.py`)

**Status:** run on GSE145197 on 2026-12-10. Results:
[results/droin_anchored_v1/RESULTS.md](results/droin_anchored_v1/RESULTS.md).

The first run showed that models which learn the gene rhythms from the untimed cells cannot
measure how spread out the phases are. In `half_cycle` the ZT0 and ZT6 mice are 6 h apart; over
four seeds the uniformity loss put them 10.5–11.9 h apart and the cosine loss with KNN 0.1–2.1 h.
This arm fixes each clock gene's rhythm (cosine and sine coefficients) from an independent timed
bulk liver series (Atger et al. 2015, `atger_clock_reference.tsv`, built by `build_reference.py`)
and estimates only each unit's phase and the gene levels. Consequences: phase is in ZT hours with
no rotation or reflection to learn, there is no uniformity term, and nothing can collapse.

- **Reference genes.** Clock-panel genes with reference partial R² ≥ 0.5 (fixed before any Droin
  run): ARNTL, CLOCK, PER1, PER2, CRY1, CRY2, NR1D1, NR1D2, DBP, NFIL3. RORA and TIPIN are not
  rhythmic in the reference; NPAS2, PER3 and TIMELESS are absent from the Atger table.
- **`projection`.** Centre genes across units, regress each unit on the reference coefficients.
  Unbiased when true phases are balanced; pushes bunched phases apart, like the learned models.
- **`anchored`.** Joint least squares with the reference amplitude trusted. This is what lets
  bunched phases stay bunched. Two limits: with only two distinct true phases there is a mirror
  solution with the same gap (`mirror_solution_mae_hours`), and it fails on single cells, where
  noise dwarfs the unit amplitude.
- **Readouts.** `abs_mae_hours` (no registration at all, permutation null), `zt0_zt6_gap_hours`
  (truth 6), `inferred_R_mouse_means` vs `true_R_collection_times`,
  `median_amplitude_vs_reference` (how strongly the clock genes follow the reference).
- **What it would establish.** If absolute time is recovered and the ZT0–ZT6 gap stays near 6 h,
  a fixed reference removes the need for the uniformity loss and makes concentration measurable.
  Bunched phases and damped rhythms remain confounded unless the amplitude is trusted, and
  tumours may truly have lower amplitude.

```bash
python extensions/timed_objectives/anchored.py --source synthetic --out /tmp/anchored_syn   # ~15 s
python extensions/timed_objectives/anchored.py --source droin                               # or run_anchored.slurm
```

## More genes, still anchored (`expand.py`)

**Status:** code, tests and a synthetic check. Not yet run on GSE145197.

- **`panel_size`** (DCPR's seed genes from a timed reference, with the rhythms fixed too). Uses the
  30, 100, 300 or 1,000 most rhythmic genes of the Atger series (`atger_rhythmic_reference.tsv`,
  1,438 genes with partial R² ≥ 0.5) instead of the ten clock genes. It asks whether more
  reference genes make pools or single cells usable.
- **`anchor_expand`** (PENN's two-stage screen, with a real-time first pass). Leave one mouse out.
  On the other nine: phase from the ten anchored clock genes, then fit every other gene as level +
  cosine + sine of that phase and keep the best 30, 100 or 300. The held-out mouse's time is then
  read from those newly found genes alone. Only ten genes need a known rhythm. Checks: random
  gene sets of the same size, label permutations, the share of selected genes that are rhythmic
  in the independent reference, and how close their learned peak times are to the reference.
  Because the clock genes are excluded from the selected set, this is also time evidence that is
  independent of the anchor panel (the kind slides 24–25 lack).

## Training length

The first runs used the frozen slides-reconstruction budget (200 epochs, 3 restarts, batch 256,
learning rate 0.003). The Census fits had 10,000 rows, so 8,000 gradient steps per restart. The
timed fits have 2,000–4,900 rows, so 1,600–4,000 steps. On synthetic cells, the `cyclops_plain`
and `cosine_l1` arms were not converged at 200 epochs in `half_cycle`
(`results/synthetic_epochs_check/`). The grid is therefore being re-run at 1,000 epochs
(`results/droin_epochs1000_v1/`). Until then, treat the `droin_v1` results for those two losses
as provisional. Summaries now record `full_objective_trace` and the selected epoch.

## Run

```bash
pip install -r slides_reproduction/requirements.txt   # numpy, scipy, pandas, threadpoolctl
python -m unittest discover -s extensions/timed_objectives/tests -v   # ~30 s
# synthetic smoke run (no download)
python extensions/timed_objectives/benchmark.py --source synthetic --epochs 60 --restarts 1 --out /tmp/syn
# real data: archive at slides_reproduction/data/GSE145197/GSE145197_RAW.tar (see run_array.slurm)
python extensions/timed_objectives/benchmark.py --source droin --workers 8
```

The full grid is 3 scenarios × 3 gene sets × 3 inputs × 4 objectives × 1 seed = 108 arms. Each
arm is 11 fits (10 folds plus a full fit), CPU only. A 3,000-cell synthetic arm took about
8 CPU-minutes at 200 epochs × 3 restarts, so expect roughly 15 CPU-minutes per arm on the
5,000 Droin cells and about a day of CPU time for the full grid. Use `run_array.slurm` on the HPC
and `combine.py` to merge the task outputs. Seeds, versions, the git commit and the arguments are
written to `run_config*.json`. Outputs are `summary.tsv` (one row per arm) and `per_mouse.tsv`.

## Donor-level clock-free discovery (`donorscreen.py`)

**Status:** run on GSE145197 on 2026-12-11. The reference-free screen failed (5.5 h, chance); the clock-panel arm of the same pipeline beat the slides by 1.4–1.6 h. Results: [results/droin_donorscreen_v1/RESULTS.md](results/droin_donorscreen_v1/RESULTS.md). `clock_seed` arms added after the run.

Goal: improve on the slides' method (clock panel, KNN minibulks, CYCLOPS with uniformity loss)
using DCPR's idea (no predefined clock list; clock genes held out for validation) and PENN's
(data-driven cosine screen, each gene fitted directly as a cosine of phase), with **no timed
reference**. Earlier reference-free screens (`droin_v1` `screened`, `faithful_methods`) were at
chance. They ranked genes by cell-to-cell variation, where zonation dominates. A donor's cells
share roughly one clock time, so the screen and the rough order here use **between-mouse**
variation (one-way ANOVA F on mouse identity, then PCA of training pseudobulks), followed by
PENN's cosine screen. The held-out mouse is then read from its pseudobulk, pools or single cells.

- **Scoring** is the slides-baseline protocol (`benchmark.register`: rotation and reflection from
  training mice), so `donorscreen_vs_slides.tsv` gives paired per-mouse differences against the
  saved `droin_v1` + `droin_clock_seeds_v1` runs (KNN, random-pool and single-cell
  `cyclops_uniformity`, 4 seeds).
- **Independent checks:** held-out clock-gene peaks (absolute and relative to each other) against
  Atger, and enrichment of selected genes for Atger-rhythmic genes (rhythm vs batch). The Atger
  tables are never used to fit.
- **Ablations:** `cellvar` and `cellorder` (old screen level), `all_genes` (no screen), `random`,
  `clock_panel` (slides' panel through the same pipeline), `donor_once`, `donor_n300`.
- **Limit:** with four collection times the spacing is not identifiable without a reference; the
  PCA/whitening gauge assumes balanced coverage, so `half_cycle` documents a failure, not a test.
- **Synthetic check** (60 rhythmic genes, strong within-mouse axis, 1,000 genes with
  non-circadian mouse effects): `donor` 0.35 h pseudobulk / 0.23 h single cells; `all_genes` 2.7 h;
  `random` 4.0 h; selected genes 45% rhythmic against 2% of candidates.

```bash
python -m pytest -q extensions/timed_objectives/tests/test_donorscreen.py   # ~5 s
sbatch ... extensions/timed_objectives/run_donorscreen.slurm               # a few minutes on CPU
```
