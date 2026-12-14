# Circadian cancer inference

Reproduction and validation of F. Buffa, *AI, single-cell data and circadian rhythmicity*.

**Start here: [slide-by-slide validation report](slides_reproduction/SLIDE_VALIDATION_REPORT.md).** It states for each slide what was reproduced, which method choices were forced by ambiguity, what is wrong in the slides, and whether the biological claim is supported.

- Bulk slides 6–9 from raw counts: [bulk_raw_counts/](slides_reproduction/bulk_raw_counts/README.md)
- Census fit and control summaries: [validation_summary/](slides_reproduction/validation_summary/)
- Work outside the reproduction: [SIDE_ANALYSES.md](slides_reproduction/SIDE_ANALYSES.md)

## Extensions (not part of the reproduction)

**Final report: [extensions/EXTENSIONS_REPORT.md](extensions/EXTENSIONS_REPORT.md).** The project closed on
2026-12-14 under a stop rule: method development ended, one final experiment (the TCGA-BRCA paired tumour–normal
test) ran once under a rule committed beforehand, and its pre-set verdict was UNRESOLVED. The report gives the
ledger of every attempt against the slides model, what matched and what needed calibration, and which claims
are and are not supported. Methodology audit: [extensions/audit/](extensions/audit/METHODOLOGY_AUDIT_2026-12-11.md).

Run records (each folder's README is the design; its results note is the run):

- [Timed mouse liver](extensions/timed_objectives/README.md): uniformity loss vs cosine-fit vs distance-preserving objectives on hepatocytes with known collection times.
- [Faithful DCPR and PENN](extensions/faithful_methods/README.md): official DCPR code (pinned) and PENN reimplemented from the 2024 paper, on the timed liver splits.
- [Human transfer](extensions/human_transfer/results/RESULTS.md): skin biopsies with timed reference.
- [Blood](extensions/blood_benchmark/README.md), [muscle](extensions/muscle_pilot/README.md) and [brain](extensions/blood_benchmark/BRAIN.md) benchmarks.
- [Single-cell pilot and attribution](extensions/singlecell_pilot/README.md).
- [Clock-knockout control](extensions/knockout_control/results/RESULTS.md) and [mouse lung tumour pilot](extensions/lung_tumour_pilot/results/RESULTS.md).
- [TCGA paired tumour–normal test](extensions/tcga_paired/README.md) (final experiment; [result](extensions/tcga_paired/results/RESULTS.md)).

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
