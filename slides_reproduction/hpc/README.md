# Historical HPC execution package (8 December 2026)

The source used for the completed HPC rerun is pinned to `8008e6e171b064ee925aca61a9dde3228104dedf`, not the merged main. The recovered GPU backend, installer and gate match the original recorded SHA-256 values. The remaining files are recovered copies; compare or replace with the original files from `~/buffa_hpc/buffa_gpu_hpc/` on the cluster. The original environment lock is included with the results.

Use a separate HPC working directory containing `buffa_gpu_hpc/`, a pinned checkout named `code/`, `census_colab_input.zip` (the original frozen input), and `requirements-gpu.lock`. See the actual original scripts for preparation, gate, scope, panel, null, donor, heldout and review. The live gate is mandatory; do not bypass identity or checkpoint checks. Do not submit duplicate jobs or repeat completed fits. Historical package is not a claim of successful execution on the newly merged main.

Results: [review evidence](../reproduction_results/review_evidence_20261208/README.md).
