# Lung tumour pilot on GSE194097: results (container run, 2026-12-12)

**Run of record: `pariollaud_v3`.** Code: `lung_pilot.py` and `bulk_model.py` at the commit that adds this
file (analysis code first committed in `19ac491`, before any run; the three fixes below came after).
Seed 20261212; 1,000 rotation-null draws and 1,000 bootstraps for the primary gene set, 200 for the
sensitivity sets. Inputs and their SHA-256 are in `run_config.json` and
`slides_reproduction/data/lung_tumour/PROVENANCE_lung_tumour.txt`. Python 3.13, run in about 50 min
on 4 CPUs.

`run_config.json` has no git commit because the container copy is not a checkout. Its code hashes
identify the version.

## Changes after the first run (all are bugs, none touch the gates)

1. **Metadata parsing (no outputs kept).** The GEO characteristic key contains a colon ("12: 12ld"),
   so every sample was first read as LD. Fixed before any output was written: the jetlag groups were
   empty and the run stopped. A design check now fails loudly unless there are 2 lung and 6 tumour
   samples in each of the eight light × time cells.
2. **Phase-shift grid (`pariollaud_v1`, kept, superseded).** v1 searched shifts from −6 to +6 h. Both
   jetlag groups landed on the +6 h edge. The grid now covers the full day. The light-dark estimates
   (shifts −0.5 h and 0 h) did not change.
3. **Bmal1 name (`pariollaud_v2`, kept, superseded).** Current Ensembl calls Arntl "Bmal1", so Arntl
   had no reference rhythm and dropped out of every set. It ranks inside the top 40 by R², so it now
   enters the primary set, replacing Cyb5b, and completes the 12-gene CCD panel. v2 and v3 agree on
   every conclusion below.

## Gates (fixed in advance): both pass

| Gate | Value | Pass |
|---|---|---|
| G1 LD lung: kappa ≥ 0.3 | 0.70 | yes |
| G1 rotation-null p < 0.05 | 0.001 (gain 55.8 vs null median 7.8) | yes |
| G1 \|shift\| ≤ 3 h | 0.0 h | yes |
| G1 ≥ 3 of 4 LD lung samples within 3 h (leave one out) | 4 of 4, errors 0.75–1.07 h | yes |
| G2 LD tumours: rotation-null p < 0.05 | 0.001 (gain 143.7 vs 13.2) | yes |

LD tumours also read their own ZT to within 0.03–1.15 h (median 0.42 h) when left out. That is
optimistic: other tumours from the same mouse stay in the training set. All 32 samples express the
Y-linked Ddx3y and Kdm5d, so every mouse is male, and sex cannot recover which tumours came from
which mouse.

As a cross-check of the reference, the Zhang RNA-seq and Zhang array peak times agree to within a
median 0.73 h over 37 of the 40 primary genes.

## Group fits (primary set: 40 genes, ln TPM)

| Group | Samples | Amplitude kappa | Shift vs reference (h) |
|---|---|---|---|
| lung LD | 4 | 0.70 | 0.0 |
| tumour LD | 12 | 0.70 | −0.5 |
| lung CJL | 4 | 0.70 | +7.5 |
| tumour CJL | 12 | 0.45 | +8.25 |

All four groups follow the reference better than every one of 1,000 rotation draws (p = 0.001).

## Contrast A, tumour vs remaining lung under LD: no difference

* **Primary set:** amplitude ratio **1.00** [0.87, 1.08] when tumours and lung samples are resampled,
  and [0.71, 1.27] when genes are resampled. Shift −0.5 h [−2.25, +1.75].
* **Sensitivity sets agree:**
  * CCD-12 clock genes: 0.94 [0.94, 0.94] (samples) and [0.82, 1.25] (genes);
  * without the CCD genes: 0.91;
  * ubiquitously rhythmic genes only: 1.00.
* **The pre-set criteria for "weaker clock in tumours" are not met.** Read as a bound: a tumour
  amplitude more than about 13% below the remaining lung's is unlikely by the sample bootstrap, or
  about 29% by the gene bootstrap. The sample bootstrap treats tumours as independent, so it
  understates the true uncertainty.
* **Composition differs, but amplitude doesn't.** Tumours carry more epithelial signal (+0.46 ln
  TPM) and less endothelial (−1.09), immune (−0.40) and fibroblast (−0.51) signal than remaining
  lung, yet their amplitude and phase match.
* **Caveat:** the remaining lung also contains tumours, which would pull the two groups together.
  The authors' gene-level reductions (Per2, Cry2, Rev-erbα) are not tested gene by gene here.

## Contrast B, jetlag vs LD

* **Lung (the positive control) passes.** The clock reads **+7.5 h** [6.25, 10.25] later than the
  light schedule, with unchanged amplitude: ratio 1.00 [0.79, 1.43].
* **Tumours shift the same way:** **+8.75 h** [7.5, 11.0].
* **The shift is the size of the protocol's 8 h light advance.** On the day of collection, both
  tissues' clocks were still running close to the schedule from before the last advance. Jetlag
  here shows up mainly as **misalignment with the light cycle**.
* **Tumours and lung stay together under jetlag.** The tumour minus lung shift is +0.75 h
  [−1.0, +2.5], so the tumour clocks remain coupled to the host's timing.
* **Tumour amplitude under jetlag may be lower, but this is not established.**
  * Tumour CJL vs LD ratio: 0.64 [0.43, 0.85] (samples), [0.42, 1.00] (genes).
  * Clock genes alone: 0.80 [0.67, 0.93] (samples), [0.47, 1.06] (genes).
  * Ubiquitously rhythmic genes: 0.86 [0.69, 1.08].

  Judged by the rule set for contrast A, this fails: the gene interval reaches 1, one sensitivity
  set includes 1, and the tumour bootstrap is a lower bound on the uncertainty. Part of the drop may
  come from the heat-shock genes in the primary set (Hsp90aa1, Hspa5, Hsph1). These are HSF1 targets,
  and the authors report them raised under jetlag.
* **Phase readout under jetlag at the nominal ZT:** flat posteriors, error 6 h. This is expected:
  jetlag is not a timing test.

## The authors' CCD readout reflects the sampling phase

* **Observed CCD** (12 genes, against the Zhang lung array correlations): LD tumours 2.56, CJL
  tumours 3.89. The direction matches the paper's non-significant increase.
* **Simulated CCD** (`ccd_shift_check.py`), 12 samples at ZT9/ZT21 using the Zhang rhythms and the
  LD tumours' residual SD, 500 draws:

  | Simulated state | CCD median [5%, 95%] |
  |---|---|
  | no shift, kappa 0.7 (the LD fit) | 2.50 [2.35, 2.86] |
  | no shift, kappa 0.5 (dampening only) | 2.71 [2.43, 3.34] |
  | no rhythm | 6.93 [6.35, 7.31] |
  | +8 h, kappa 0.7 (shift only) | 4.80 [4.16, 5.44] |
  | +9 h, kappa 0.5 (close to the CJL fit) | 3.79 [3.29, 4.30] |

* **Conclusion:** with only two collection times, a phase shift alone raises CCD by more than the
  observed increase, and dampening alone barely moves it. So in this design CCD cannot separate
  misalignment from a loss of clock coherence.

## What this pilot establishes (one study, 8 mice, mouse model)

* An independent lung time course (Zhang 2014) describes the clock of remaining lung **and** of Kras
  lung tumours in a different lab's data. Each light-dark sample is timed to within about 1 h.
* Under a normal light-dark cycle, these tumours keep a clock with the same amplitude and phase as
  the remaining lung.
* Chronic jetlag shifts both tissues by about the size of the imposed light advance, and tumours
  stay coupled to the host. Any dampening in tumours under jetlag is at most suggestive.
* The paper's "disrupted clock" readout (higher CCD) is accounted for by the phase shift.

## What it does not establish

* Anything about human tumours.
* Gene-level differences.
* Effects at the level of individual mice. There are 2 mice per group, and tumours can't be
  assigned to mice.
* That a similar amplitude means an intact clock in every cell. A bulk readout can't see that, and
  this pilot has no Bmal1-knockout control showing that kappa drops when the clock is truly lost.
