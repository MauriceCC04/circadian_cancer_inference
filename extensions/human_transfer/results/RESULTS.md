# Timed human skin: reference transfer and clock-seeded discovery (run 2026-12-11)

**Run:** Bocconi HPC job 820288, `run_human.slurm`, outputs in `human_timed_v2/` and `human_seed_v2/`
(code: commit "parse dermis titles with a space, use muscle exon columns, match dermis to epidermis
subjects"). Epidermis GSE112660 and dermis GSE139300: 20 men each, 79 timed biopsies per tissue at
12:00, 18:00, 00:00 and 06:00. Earlier `*_v1` folders are epidermis-only (job 820276). Chance error is
about 6 h. Extension, not part of the slide reproduction.

**Not loaded:** muscle (GSE108539). Its count table is indexed by Ensembl ids, so the run had two
tissues instead of three. Dermis subjects (1001–1020) matched epidermis subjects (101–120) by
expression for 19 of 20 men under the id − 900 rule (1002 was ambiguous). Because the match was not
one-to-one, the job did not rename them. As a result the `cross` and `pooled` references below
include the target man's other-tissue biopsies, which makes them slightly optimistic. The pair
numbers were computed afterwards with the id − 900 rule, excluding 1002.

## 1. Reference transfer (pre-set continue criterion: clock panel, reference without the target tissue)

| Target | Reference | Error (h) | Constant offset (h) | Error after offset (h) | p |
|---|---|---|---|---|---|
| epidermis | epidermis, leave one man out | 1.94–1.98 | ≈0 | 1.95–1.98 | 0.001 |
| epidermis | dermis | 2.65–2.94 | +2.0 to +2.3 | 1.85–2.25 | 0.001 |
| dermis | dermis, leave one man out | 2.60–2.61 | ≈0 | 2.60–2.61 | 0.001 |
| dermis | epidermis | 3.23–3.39 | −2.0 to −2.2 | 2.79–2.96 | 0.001 |

Ranges are projection–anchored. Same-biopsy epidermis–dermis pairs under a pooled reference
(75 pairs): with the clock panel the mean difference is −2.2 to −2.3 h and the circular SD 2.6–2.7 h;
with top30 the circular SD is 2.1–2.3 h.

**Against the criterion:** p ≤ 0.01 passes. Error after offset ≤ 2.5 h fails for dermis (2.8–3.0 h).
Pair SD ≤ 2.5 h fails with the clock panel (2.6–2.7 h) and passes only with top30. The offset is about
2 h, which is under the 3 h limit. **The criterion is not met.** Part of the failure belongs to dermis
itself: even its own leave-one-out reference gives 2.6 h. CLOCK, CRY1, CRY2, DBP and RORA have
reference partial R² ≤ 0.14 in dermis, against 0.38–0.71 in epidermis.

## 2. Clock-seeded discovery against the slides model (pre-set replication criterion)

Leave one man out. The values below are the paired per-man difference from the slides model
(frozen `cyclops_uniformity`), with the bootstrap 95% CI.

| Tissue, input | slides | clock_panel | clock_seed | clock_seed_iterate |
|---|---|---|---|---|
| epidermis, raw | 2.11 h | −0.26 [−0.58, +0.04] | +0.01 [−0.38, +0.38] | +0.49 [+0.06, +0.92] |
| dermis, raw | 3.23 h | −0.14 [−0.48, +0.19] | −0.22 [−0.72, +0.35] | +1.07 [+0.29, +1.93] |
| epidermis, centred | 1.79 h | +0.03 | +0.06 | +0.26 |
| dermis, centred | 2.90 h | −0.25 | −0.42 [−0.87, +0.01] | +1.51 [+0.52, +2.46] |

**Against the criterion:** `clock_seed_iterate` was required to beat the slides model in 2 of 3
tissues. It is significantly **worse** in both tissues. Plain `clock_seed` ties the slides model.
Enrichment was not computed because the check tissue (muscle) was missing. **The liver gain did not
replicate.**

## What this establishes

- On timed human skin, every method recovers biopsy time well above chance: about 1.8–2.1 h in
  epidermis and 2.5–3.2 h in dermis. None beats the others by a margin that 20 men can resolve. This
  covers the slides model, a cosine fit on the clock panel, the clock-seeded learned genes and a fixed
  timed reference. The liver advantage of the seeded method (1.3–1.4 h) does not carry over. Its
  iterated form degrades on human bulk biopsies.
- Borrowing rhythms from another skin compartment shifts phase by about 2 h and adds scatter. Two
  tissues sampled at the same moment, under one common reference, disagree with a circular SD of
  about 2.6 h. For breast, this is the resolution limit of any paired tumour–normal phase contrast.
  It is also why absolute clock-time claims for breast are off under the pre-set rule.

## Limits

Two tissues from the same men, not three. Arrays only. Times at 6 h spacing. The cross and pooled
designs are slightly optimistic (see above).
