# TCGA paired test: results (run `tcga_v1`, 2026-12-14)

**Run of record.** Cloud container, `python3 tcga_paired.py --source tcga --out results/tcga_v1`, code at
`2019610` (design `2081bb9` and amendments `2019610`, both committed before this run; `run_config.json` records
the commit, the SHA-256 of the code, the reference and all 232 GDC files). Seed 20261214. Python 3.13, about
2 min on 4 CPUs. 113 pairs, 226 samples; all 16 epidermis reference genes kept; size factors from 13,761 genes.
This is the single run allowed by the project stop rule. Nothing was rerun.

## Verdict under the pre-set rule: UNRESOLVED (B not met)

| Check | Value | Pass |
|---|---|---|
| G: normal breast follows the reference (adjusted F_N vs 1,000 shuffled references) | F_N 0.43 vs null median 0.16, p 0.001 | yes |
| C, adjusted: split coupling beats pairing (p ≤ 0.01) and random gene sets (p ≤ 0.05) | \|r_split\| 0.145 [0.056, 0.238]; p_pair 0.0013; p_genes 0.002 | yes |
| C, unadjusted: same | \|r_split\| 0.106 [0.030, 0.192]; p_pair 0.019; p_genes 0.037 | **no** |
| B: better than the slides model on this question (needs COUPLED) | | **no** |

C had to hold in both analyses. The unadjusted coupling missed the 0.01 bar, so the verdict is not COUPLED. The
adjusted p_pair is below 0.05, so it is not NOT COUPLED either. By the rule this is **UNRESOLVED**: the final
experiment did not give a controlled answer, and it did not beat the slides on the cancer question.

## What else the run shows (information, not gates)

* **The coupling is specific to clock genes in the adjusted analysis.** 1,000 random non-clock gene sets
  expressed like the clock genes, given the same reference pattern, reach a median \|r_split\| of 0.033
  (95th percentile 0.080) against 0.145 observed.
* **The coupling comes from the less pure tumours.** Split by the non-malignant score (a marker-gene proxy, not a
  purity estimate):

  | Tumour half | \|r_split\| adjusted | p_pair | \|r_split\| unadjusted | p_pair |
  |---|---|---|---|---|
  | More non-malignant cells (low purity) | 0.26 | 0.0001 | 0.21 | 0.0012 |
  | Fewer non-malignant cells (high purity) | 0.055 | 0.54 | 0.041 | 0.68 |

  Difference, low minus high purity: +0.20 [+0.02, +0.32] adjusted, +0.17 [−0.001, +0.27] unadjusted.
* **Tumours follow the human clock pattern less than half as well as normal breast.** Share of clock-gene
  co-variation in the reference pattern: tumour 0.18, normal 0.43; ratio 0.41 [0.34, 0.48]; within-patient
  label-swap p = 0.001. Tumours are still above shuffled references (p 0.014). This is the readout's version of
  the slides' co-expression loss (slides 7–8), and it survives adjustment for depth, composition and cell cycle.
* **No detectable phase shift:** tumour minus normal −0.8 h [−2.9, +0.7].
* **Amplitude of reference-shaped variance** (E_T/E_N): 0.62 [0.42, 0.87] with the epidermis reference and 1.05
  [0.65, 1.58] with dermis. It depends on the reference, so it is not interpreted.
* **Dermis reference (sensitivity):** same direction, weaker. Adjusted 0.116 (p_pair 0.007, p_genes 0.010);
  unadjusted 0.070 (p_pair 0.11).
* **Same-gene \|r\|** is 0.32 (p 0.0001). The synthetic check showed it is inflated by per-gene offsets shared by
  a patient's two samples, so it is not used.

## Slides arm

The frozen slides model, fitted on all 226 samples (15 genes, not collapsed, training R 0.03):

* Kuiper V tumour vs normal 0.78, label-swap p 0.001;
* concentration R_T 0.57 against R_N 0.60 (p 0.50);
* coupling 0.24, p_pair 0.003.

The Kuiper V and the coupling were also positive in the synthetic truths where the tumour clock was intact,
damped or random. They say nothing about the tumour clock.

## What can be claimed

* **Under the pre-set rule, nothing new.** The verdict is UNRESOLVED. The project stop rule applies: no rerun,
  no further experiment. The write-up follows.
* **A pattern, stated as a pattern.** After adjustment, tumour clock genes move with the adjacent normal's
  clock across patients more than random genes do, but only in the half of tumours with more non-malignant
  cells. Tumours also follow the human clock pattern at about 40% of normal breast's level. This is
  consistent with cancer cells carrying a weak or uncoupled clock, and with the coupled signal coming from
  admixed normal cells. A marker-gene purity proxy and a non-gating split cannot establish it.
* **What the design cannot separate.** Operation times are unknown. Weak coupling cannot be told apart from
  too little spread in operation times.

## Limits

* There is no timed human breast reference. The reference is human epidermis.
* Purity is a marker-gene proxy. No public purity table was used.
* The clock genes of these pairs were analysed before (slides 6–9), so their co-expression loss in tumours was
  known before the run.
* The coupling test and criterion B were amended after the synthetic check and before this run (README,
  "Amendments").
