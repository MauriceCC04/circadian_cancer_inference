# Executed computational validation

This record verifies software and numerical behavior. It is not a biological
reproduction of the presentation's Census cells.

## Final test run

`unit_test_summary.json` and `unit_tests.log` record **55 tests passed**, with
zero errors, failures, or skipped tests: 51 Census/model/statistics/integration
tests and four shared-sampling regressions. Run from `slides_reproduction`:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m unittest discover -s census_cyclops/tests -v
python -m unittest discover -s tests -p 'test_legacy_sampling.py' -v
```

Tests cover analytic objective gradients, optimizer behavior, circular constraints,
undefined/collapsed representations, training-only weighted preprocessing, nominal
Kuiper tails, tied weighted distributions, deterministic sampling/neighborhoods,
cohort/feature identities, donor and gene holdouts, missing features, saved output
integrity, stale completion markers, and all 21 window entries.

The deliberately blocked mock fits printed during integration tests are expected
negative cases. They do not indicate a failed end-to-end run.

## Fresh synthetic workflow

The canonical `../synthetic/SYNTHETIC_EXECUTION.json` reports nine completed fits
(three stages by malignant, pooled epithelial and luminal epithelial fixtures),
all six quick robustness suites, no blocked checks, and **zero presentation Census
cells used**. All intermediate input matrices, graph membership, models, training
logs, phase estimates, diagnostics, curves and figures are retained.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m census_cyclops.synthetic_validation   --out reproduction_results/synthetic_local
```

The fixture has 1,620 artificial cells (nine leaf populations, three distinct
synthetic donors per leaf, 60 cells per donor), 41 exported genes and shared
periodic gene functions across populations. Its malignant label changes only
the distribution of sampled true phases. It does not simulate loss of a clock.
Known phase is stored separately and never used for training or model selection.

The end-to-end core single-cell circular agreement, allowing rotation/reflection,
is 0.637585 for the artificial malignant category, 0.933014 for pooled epithelium
and 0.880870 for the luminal epithelial category. These are fixture-dependent
software diagnostics, not human biological timing accuracy. The cleaner
noiseless-circle unit example and its separately documented agreement of
0.999891 are a different experiment.

The short synthetic check uses 60 epochs and two starts for main fits, and
40 epochs/one start for robustness. It exercises all six diagnostic pathways
with reduced repetitions; it is not the full biological robustness grid.

## Interpreted figures

The paired bulk PCA/heatmaps, printed-statistic comparison figure and representative
synthetic phase/trajectory/21-window figures were visually inspected. Synthetic
figures are explicitly labeled. Relative 0–24 coordinates have arbitrary origin
and do not establish clock time or oscillation amplitude.
