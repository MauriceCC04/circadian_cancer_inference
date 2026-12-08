# Software validation record, 2026-12-08

**This directory contains synthetic software evidence, not new biological
validation of the presentation.** Base repository commit:
`bd91ba5656cbe751937532613e96cccb8bfc1efa`.

## Completed checks

| Check | Observed result | Record |
|---|---|---|
| Census/model/validation tests | 91 passed | `unit_tests.log` |
| Existing sampling regressions | 4 passed | `legacy_sampling_tests.log` |
| Complete CLI robustness demonstration | All six suites, 46 small synthetic fits | `robustness_first.log`, `SOFTWARE_VALIDATION.json` |
| Complete-suite resume | Zero new fits | `robustness_resume.log`, `SOFTWARE_VALIDATION.json` |
| Matched-cell panel control | Eight synthetic graph/model arms | `matched_panel_first.log`, `synthetic_arm_metrics.tsv` |
| Matched-panel resume | All completed fit manifests preserved | `matched_panel_resume.log`, `SOFTWARE_VALIDATION.json` |
| Source-overlap diagnostic | Detects intentionally separated synthetic sources | `cohort_audit.log`, `SOFTWARE_VALIDATION.json` |
| Compact review archive | Included hashes checked; omitted binaries explicitly remain unverified | `review_bundle_create.log`, `review_bundle_verify.log` |

The standalone demonstration used 360 artificial cells, six artificial donor
labels, 41 genes, k=50, three epochs and one restart. These reduced optimization
settings exercise the interfaces and recovery behavior. They are not a biological
fit, a performance benchmark, or a scientific accuracy estimate. The two artificial
groups share the same generative periodic functions; the category called malignant
does not simulate cancer or clock disruption.

The 95 tests include recovery after a real interrupted synthetic fit, exact
phase/metric equivalence to an uninterrupted run, zero-refit resume, input/config
mismatch and output corruption rejection, legacy-directory rejection, donor/gene
holdout leakage checks, graph isolation, fixed anchor/reference identities,
source-rank checks before/after panel exclusion, and partial-archive integrity.
Repeated-interruption tests check preservation of previously saved summaries.

`VERIFICATION.json` records the source hashes and unchanged scientific-engine
comparison. All six original fitting modules retain their base-commit bytes.
The GPU notebook change was inspected statically; CUDA and a live Colab reconnect
were not run.

## Reproduce the demonstration

From `slides_reproduction/`, in the existing numerical environment, use new
work and record directories:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python reproduction_results/validation_next_20261208_software/run_software_validation.py \
  --work /path/to/new/synthetic_workspace \
  --out /path/to/new/software_record
```

The driver creates the explicitly synthetic frozen export, runs the actual module
CLIs, checks completed fit counts and resume behavior, and writes the summary.
It does not fetch Census data. Detailed per-path bundle-verification records can
be regenerated from the ZIP in the work directory; the committed logs retain
counts and the full-report digest to keep this record compact.

The recorded runtime was Python 3.12.16, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0,
scikit-learn 1.8.0 and threadpoolctl 3.6.0 on Linux x86-64. Runtime identity does
not establish complete BLAS, thread-scheduling or hardware equivalence. Keep a
resumable biological run's environment fixed; this record is not an instruction
to upgrade an existing run's dependencies.

## Not executed here

No new biological atlas fit, donor bootstrap, held-out biological analysis,
matched-panel biological control, independent timed benchmark, live GPU run, or
complete import of the locally stored biological result bundle was performed.
The commands for those inputs are in [VALIDATION_NEXT_STEPS.md](../../VALIDATION_NEXT_STEPS.md).
