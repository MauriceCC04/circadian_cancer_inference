# Faithful DCPR and PENN vs the CYCLOPS reproduction (extension)

> **Status superseded (2026-12-11):** see [../EXTENSIONS_REPORT.md](../EXTENSIONS_REPORT.md) for current results and status. This file is kept as the method description.

**Status:** code, tests and a synthetic pilot (`results/synthetic_pilot/`). Not yet run on GSE145197.
This is an extension. Nothing here changes `slides_reproduction/` or the outputs of
`extensions/timed_objectives/`; it reuses that benchmark's cells, scenarios, alignment and null.

## Why this exists

`extensions/timed_objectives` tested *simplified* DCPR-style (distance-preserving) and PENN-style
(cosine) losses on a shared shallow CYCLOPS encoder. Both collapsed all mice to one phase, and
seed-free screening was at chance. Those arms left out what the papers say does the work.
This folder runs the methods as published, on the same timed mouse liver data and metrics, to ask
whether the failure was the idea or the simplification.

| | Simplified arm (failed) | Here |
|---|---|---|
| **DCPR** | Pair-affinity loss on a linear encoder | **Official code**, pinned commit `d148b42`, unchanged model: PCA pre-order, cosinor screening (top 1,000 genes by q), cosinor-reconstructed periodic targets, gene/sample circular factorisation, multi-head attention, phase-correction layer, 16-term loss with the repository's default weights, 20,000 full-batch epochs |
| **PENN** | L1 cosine loss on a linear encoder (identical to CYCLOPS' decoder) | **2024 paper** (Neural Comput Appl 36:20653) reimplemented in PyTorch: PyMDE rough phase, cosinor screening (amplitude ≥ 1, p threshold for ~200 genes), 512-256-128-64-32-2 linear DNN, greedy layer-wise pre-training, cosinor-initialised mesor/amplitude/phase, 300 full-batch epochs with D-Adapt SGD on Eq. 4 |

## Clock genes are held out of everything

`units.HELD_OUT_CLOCK` (slides panel plus TEF, HLF, BHLHE40/41, CIART, RORC, ARNTL2) is removed from
the gene universe before any method sees the data: screening, PCA/MDE pre-ordering, cosinor
targets, KNN/pooling, fitting, tuning and phase alignment. The genes come back only in
`clock_validation`:

- `clock_cosinor_r2`: how well held-out clock genes follow the inferred phase.
- `clock_peak_error_hours`: their fitted peak times against the independent Atger 2015 timed liver
  series, after the best rotation and reflection fitted on the clock genes alone (never on
  collection times). `clock_peak_error_chance_hours` is the same for random peaks.

The CYCLOPS reproduction is the exception by design: its intended input *is* the clock panel, so its
clock readouts are not independent (`clock_genes_in_input = True`).

## Units, methods, readouts

- **Units.** Disjoint random same-mouse pools of k = 50 cells (log CP10k pseudobulk), from the same
  500-cell-per-mouse sample as the earlier benchmark. Random pools beat KNN minibulks before, and
  disjoint pools share no cells. Scenarios as before: `balanced`, `half_cycle`, `dominant`.
- **Methods** (`compare.py run`, inductive, refit with each mouse held out):
  `pca_angle` (simple baseline: angle of the first two PCs, all clock-free genes),
  `cyclops_repro` (frozen slides reconstruction, clock panel input),
  `penn2024` (as published), `penn2024_centered` (one change: the 2-D code is centred before the
  unit circle, see below), `cyclops_on_penn_genes` (CYCLOPS objective on PENN's screened genes:
  separates gene selection from the model).
- **DCPR** (`run_dcpr.py`, transductive). Its network is sized to the number of samples, so it can
  only order one cohort jointly. Every fold therefore reuses the joint fit, and only the alignment
  is learned without the held-out mouse. That is a relative-order test, weaker than the inductive
  one, and the summary says so in `scope`. Two modes: `none` (all-gene) and `atger` (rhythmic
  seed genes from the independent Atger mouse liver series, homologous species and matched tissue,
  clock genes removed). `dcpr_*_preorder_only` scores DCPR's PCA pre-order on its even 24 h grid,
  before training, to show what the network adds.
- **Readouts** as in `timed_objectives`: `lomo_mae_hours` (alignment on training mice only),
  `permutation_p` (whole-mouse permutations, repeating the alignment), `inferred_R_mouse_means` vs
  `true_R_collection_times`, `zt0_zt6_gap_hours` (truth 6 in `half_cycle`), plus the clock checks.

## What was found in the code and papers (before any run)

1. **DCPR assumes evenly spaced samples.** Its pre-order places the PCA-ordered samples on an evenly
   spaced 0–24 h grid, fits cosinor curves to that grid, and trains towards those curves; the
   phase-correction layer also compares against an even sine grid. In `half_cycle` and `dominant`
   it should therefore spread bunched phases out, as the uniformity loss did. The bunched scenarios
   test this directly.
2. **DCPR's `run.py` aligns predictions to the true times on all samples** (`get_corrected_phase`).
   That step is not used here.
3. **DCPR's `preprocess.py` does not parse at the pinned commit** (duplicated `else`, lines 567–570,
   in a loader not used here). `run_dcpr.py` removes the duplicate in memory and changes nothing else.
4. **The 2023 PENN repository is not the 2024 method.** It uses 4 PCA eigengenes, an 8-4-2
   encoder, a softmax decoder with reconstruction plus 0.1 × cosine loss, a learnable period, SGD
   and no pre-training. The 2024 paper has no public code. Unresolved from the text: MDE settings,
   whether Eq. 4 is squared (squared used, as in the 2023 code), and the exact p threshold (picked
   label-free from the paper's grid as the one nearest 200 genes).
5. **PENN-as-published collapses on the synthetic pilot.** With linear layers and biases, the 2-D
   code sits off the origin, so after unit-circle normalisation most samples share one angle; the
   cosine-fit loss then fits each gene to that bunched phase. Centring the code before normalising
   (`penn2024_centered`) removes the collapse on synthetic data. This is a deviation and is reported
   as a separate method.

## Run it (Bocconi Slurm)

```bash
# 0. Environments (login node, once)
conda create -y -n faithful python=3.11 && conda activate faithful
pip install numpy scipy pandas scikit-learn threadpoolctl torch pymde dadaptation pytest
git clone https://github.com/NJAU-CDSIC/DCPR_V1.0 ~/DCPR_V1.0 && git -C ~/DCPR_V1.0 checkout d148b42456b5d3ba4bf802c8d5b90cbed7581324
conda create -y -n dcpr python=3.11 && conda activate dcpr
pip install "tensorflow==2.12.*" "numpy<1.24" pandas scikit-learn umap-learn CosinorPy seaborn statsmodels matplotlib openpyxl

# 1. Units (login node or short job; needs the GEO archive used by timed_objectives)
conda activate faithful
python -m pytest -q extensions/faithful_methods/tests
python extensions/faithful_methods/compare.py prepare --source droin --out extensions/faithful_methods/results/droin_v1
mkdir -p logs

# 2. Inductive methods: 3 jobs
for S in balanced half_cycle dominant; do
  sbatch --account="$(whoami)" --partition=stud --qos=stud --cpus-per-task=4 --mem=16G --time=12:00:00 \
    --job-name=fm_$S --output=logs/fm_%x_%j.out --export=ALL,SCENARIO=$S extensions/faithful_methods/run_inductive.slurm
done

# 3. DCPR pilot first: one arm, 1,000 epochs, to check runtime and that it runs
sbatch --account="$(whoami)" --partition=stud --qos=stud --array=0 --cpus-per-task=4 --mem=16G --time=02:00:00 \
  --export=ALL,EPOCHS=1000 --output=logs/dcpr_pilot_%A_%a.out extensions/faithful_methods/run_dcpr.slurm
#    then the full 20,000-epoch runs, 6 arms x 1 seed, at most 4 at once (use 0-17 for three seeds)
sbatch --account="$(whoami)" --partition=stud --qos=stud --array=0-5%4 --cpus-per-task=4 --mem=16G --time=24:00:00 \
  --output=logs/dcpr_%A_%a.out extensions/faithful_methods/run_dcpr.slurm

# 4. Score and merge
conda activate faithful
python extensions/faithful_methods/compare.py dcpr extensions/faithful_methods/results/droin_v1/dcpr/*seed* \
  --out extensions/faithful_methods/results/droin_v1
python extensions/faithful_methods/compare.py collect --out extensions/faithful_methods/results/droin_v1
```

Each run writes `run_config*.json` with the code revision, arguments, seeds and (for DCPR) the DCPR
commit and TensorFlow version. Push `results/droin_v1` without the `units_*.npz` files if they are large.

## What a result would establish

- A method beats `pca_angle` and `cyclops_repro` on `lomo_mae_hours` with p < 0.05 in `balanced`:
  it recovers coarse collection time in mouse liver without clock genes. Five seeds should agree.
- `inferred_R_mouse_means` near `true_R_collection_times` in `half_cycle`/`dominant`, and a ZT0–ZT6
  gap near 6 h: its phase concentration can be read. Expected to fail for DCPR by construction.
- `clock_peak_error_hours` well below chance: the clock-free phase agrees with the clock.
- Gains of `cyclops_on_penn_genes` over `cyclops_repro` come from gene selection; gains of
  `penn2024_centered` over `cyclops_on_penn_genes` come from the network and loss.

Not established by any of this: transfer to human tissue or tumours, or a cancer claim. With ten
mice and four times, processing batch can still be confounded with time (the random-gene control
from `expand.py` beat chance).
