# Circadian cancer inference

Reproduction and validation of F. Buffa, *AI, single-cell data and circadian rhythmicity*.

**Start here: [slide-by-slide validation report](slides_reproduction/SLIDE_VALIDATION_REPORT.md).** It states for each slide what was reproduced, which method choices were forced by ambiguity, what is wrong in the slides, and whether the biological claim is supported.

- Bulk slides 6–9 from raw counts: [bulk_raw_counts/](slides_reproduction/bulk_raw_counts/README.md)
- Census fit and control summaries: [validation_summary/](slides_reproduction/validation_summary/)
- Work outside the reproduction: [SIDE_ANALYSES.md](slides_reproduction/SIDE_ANALYSES.md)

## Extensions (not part of the reproduction)

**Current summary of all extensions: [extensions/EXTENSIONS_REPORT.md](extensions/EXTENSIONS_REPORT.md)** (what improves on the slides, what failed and why, human skin replication, limits, ranked next ideas). Methodology audit: [extensions/audit/](extensions/audit/METHODOLOGY_AUDIT_2026-12-11.md).

- [Timed-data objective comparison](extensions/timed_objectives/README.md): uniformity loss vs cosine-fit (PROTECT/PENN) vs distance-preserving (DCPR) objectives, and seed-free gene selection, on mouse hepatocytes with known collection times. First run on timed mouse liver done; see its [results](extensions/timed_objectives/results/droin_v1/RESULTS.md).

## Historical documents

The documents below predate the report and are marked superseded.

Start with the [next validation steps](slides_reproduction/VALIDATION_NEXT_STEPS.md),
the [reproduction workflow](slides_reproduction/README.md), and
[historical continuation record](slides_reproduction/CONTINUATION.md).

- [Colab notebook for the current validation (CPU)](slides_reproduction/Circadian_Validation_Colab.ipynb)
- [Colab setup and continuation](slides_reproduction/COLAB_VALIDATION.md)
- [Earlier GPU continuation notebook](slides_reproduction/Circadian_CYCLOPS_GPU_Continuation.ipynb)
- [Scientific reproduction report](slides_reproduction/REPRODUCTION_REPORT.md)
- [Slide-by-slide checklist](slides_reproduction/SLIDE_CHECKLIST.md)
- [Methodological differences](slides_reproduction/METHODOLOGY_DIFFERENCES.md)
- [Paired bulk analysis](slides_reproduction/BULK_EXECUTION.md)

The validation continuation adds source-overlap and panel-eligibility audits,
matched-cell graph/model panel controls, resumable robustness fits, and compact
review bundles. Existing results keep their original identities. Completed
biological runs remain separate from synthetic software checks; new biological
controls require the original frozen inputs. The original presentation cohort,
complete 50-gene training panel and functional circadian timing remain unresolved.
