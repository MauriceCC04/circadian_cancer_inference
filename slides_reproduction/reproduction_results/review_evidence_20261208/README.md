# Census reconstruction and HPC validation evidence — 2026-12-08

This directory preserves selected original, full-precision aggregate results from the uploaded Mac and HPC review archives. No biological models were refit for this publication. The `mac/` and `hpc/` prefixes retain the original archive paths. `SELECTED_FILES.json` links every selected file to its original hash; `ARCHIVE_PROVENANCE.json` records archive hashes and completion-reference checks. These are partial review archives, not self-contained runnable data or full verification of omitted arrays. The full archives and frozen inputs should be retained privately. Individual donor labels, per-cell data, donor draws and other identity-bearing records are not published.

## Scientific interpretation

- Earlier reconstruction: 30 biological fits and 72 regularization experiments. The approximate cohort has 1,430,625 cells and 38 common features, not the exact original cohort or 50-gene panel. ARNTL, CIART and NOCT are unavailable.
- HPC validation: 63 additional full-setting fits (3 fitting-scope, 8 matched-panel, 24 permutation, 22 donor, 6 held-out); no blocked suites or held-out folds. CUDA pilot gate passed; pilot agreement is not proof of full-cohort numerical equivalence.
- Expanded minibulk observed malignant-minus-normal Kuiper V = 0.37416979; mean of three within-stratum independent gene permutations = 0.37694359. The null retains between-stratum biological and technical structure; eligibility and model seeds differ. Three permutations do not support a calibrated tail probability.
- Common fitting reduces the contrast to approximately 0.06543; donor-restricted common fitting to 0.03321; equal donor weighting to 0.04463. Donor bootstrap refit exploratory interval includes zero. Maximum density ranking changes under common fitting. These are different analysis designs, not an additive causal decomposition.
- Matched-panel factorial results show substantial graph/model interaction; expanding the fitted genes with the core graph gives the largest contrast. One seed and one uniformity weight are not a stability assessment.
- Held-out gene/donor prediction: 56/63 positive R2 values, mean 0.121195, median 0.093639, against training mean. This supports generalizable coexpression, not validated circadian phase.
- No study or collection contributes both malignant and normal cells; malignancy is not identifiable separately from unrestricted study effects.

The reconstructed contrast is not specific evidence of clock disruption (slides 22–23). The controls challenge the interpretation, not the possibility that cancer clocks are disrupted. Source-matched cohorts and independently timed phase validation remain necessary.

Historical generating commit: `8008e6e171b064ee925aca61a9dde3228104dedf`. Execution package: [HPC scripts](../../hpc/README.md). All published aggregate tables remain distinct from synthetic software results.
