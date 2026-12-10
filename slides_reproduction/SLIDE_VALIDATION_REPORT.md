# Slide-by-slide reproduction and validation report

**Presentation:** Francesca Buffa, *AI, single-cell data and circadian rhythmicity* (`CronoConfMilanoBuffa.pdf`, 28 pages).
**Status date:** 2026-12-09. **Summary verdict:** [FINAL_VALIDATION_REPORT.md](FINAL_VALIDATION_REPORT.md) (2026-12-10). **This file supersedes** the status statements in `REPRODUCTION_REPORT.md`,
`EXECUTION_20261203.md`, `CONTINUATION.md`, `SLIDE_CHECKLIST.md` and `VALIDATION_NEXT_STEPS.md`. Those files are kept unchanged as history.

Each slide has four parts:

1. **Reproduction.** Did we obtain the printed numbers or figures?
2. **Method differences forced by ambiguity.** These are choices we had to make because the slides do not specify the method. None of them is attributed to the authors.
3. **What is wrong in the slides.** Numerical errors, inconsistencies and invalid statistics.
4. **Biological assessment.** Does the result support the biological claim?

Evidence labels:

| Label | Meaning |
|---|---|
| **Executed** | Rerun from committed inputs in this branch. |
| **Recorded** | Aggregate output of the biological Mac and HPC runs published on main in commits `5ece1f8` and `2ae5050` (2026-12-08): 30 main fits, 72 regularisation fits and 63 HPC control fits (fitting scope 3, matched panel 8, permutation null 24, donor 22, held-out 6), under `reproduction_results/review_evidence_20261208/`. Summarised here, not refit. |
| **Transcribed** | Read from the slide images. |
| **Not done** | Says what would be needed. |

Scripts for this report:
- `bulk_raw_counts/raw_count_check.py` (slides 6–9, executed in about 35 s from the committed GDC files).
- `validation_summary/summarise_census_results.py` (slides 13–25, summarises recorded fits).

Outputs are in `bulk_raw_counts/outputs/` and `validation_summary/outputs/`.

## Summary

| Slides | Claim | Reproduced? | Is the claim supported? |
|---|---|---|---|
| 4–5 | 17-gene panel; TCGA cohorts | Panel listed (18 names) | Panel is mislabelled: 17 stated, 18 listed |
| 6 | 12/17 clock genes DE in BRCA | **Yes, exactly** (raw counts, 15/15 visible effects, every printed q) | DE is real and robust to normalisation. Does not show clock disruption on its own (time of day, cell composition) |
| 7–8 | Co-expression lost in cancer | Normal matrices **exactly**; BRCA tumor **exactly** (all 1,111 tumor samples, MAE 0.005); CRC tumor **no** (no TCGA sample set or recipe fits). **Validated on the full cohorts after depth normalisation:** ARNTL–negative-limb antiphase −0.56/−0.39 in normals vs +0.08/+0.10 in tumors (BRCA/CRC), paired p < 0.001 | Slide values are depth-inflated. After depth normalisation the biologically expected antiphase structure appears in normals and is lost in tumors, so the *direction* of the claim is better supported than the slides show |
| 9 | PCA agrees with disruption | Normal **yes**; tumor **no**, even on all 1,111 tumors (36.4/11.9 vs 34.9/14.8) | PC1 is mostly sequencing depth (\|r\| = 0.76–0.79). Not interpretable as clock structure |
| 10–12 | Uniform phase = functional clock; uniformity loss | Loss implemented | Premise not valid as stated (see slide 10–12 section). The loss sets the concentration level that is later interpreted |
| 13–16 | Census cohorts | **No, and not recoverable.** No Census release or strata selection gives the printed counts; lactocyte/progenitor are ~5% of their only source dataset | Malignant and normal cells come from disjoint studies, so cancer status is confounded with study |
| 17–19 | KNN minibulk k=50 | Implemented and run | Minibulks overlap, so n=10,000 is not a sample size. The contrast survives gene permutation, so it does not come from clock co-expression |
| 20–21 | 50-gene panel | **No.** 40 names visible; 38 usable | Expanding the gene set changes results with strong graph × model interaction |
| 22 | Max-density gradient | At weight 0.1, **no** (ρ = 0.32–0.52). At the slide-calibrated weight, **approximately** in core minibulk (ρ = 0.84; malignant 0.54 vs 0.58) | Gradient not reproduced. Table disagrees with the slide's own histograms |
| 23 | Kuiper deviation from uniformity | After tuning the weight to 0.15, malignant V **matches** (0.096 core minibulk) and pooled normal is close (0.058 vs 0.047). Other populations match only in rank (ρ 0.5–0.65). R ranks agree, but magnitudes are 3–13× the printed values | **p-values computed with the wrong formula.** n counts overlapping minibulks. At the calibrated weight, a 20-replicate gene shuffle reproduces the malignant–normal gap (p = 0.76–0.95 in core stages), so the contrast is composition, not clock |
| 24–25 | Expression along phase; gene peaks | Peak order partly reproduced in expanded minibulk only (2.4 h error, p = 0.001). The malignant 'bunched peaks' pattern is not reproduced in the core stages | Circular: the same genes define phase and then "confirm" it. Row normalisation removes amplitude. The slide's own normal panel lacks the expected RORE–E-box antiphase
| 26 | Summary claims | n/a | None of the three conclusions is supported as stated. The listed validation steps are future work |

---

## Slides 4–5: cohorts and gene panel

- **Reproduction:** transcribed. BRCA 1,111 tumors / 113 normals; COAD 41 and READ 10 normals.
- **Executed on the full GDC cohorts (2026-12-09 download, `bulk_raw_counts/full_cohort_check.py`):**
  - BRCA: 1,111 primary-tumor samples from 1,095 patients, plus 113 normals, all paired. This matches slide 4's 1,111.
  - READ: 166 tumors and 10 normals, matching the slide. Only 9 normals have a matching tumor.
  - COAD: 41 normals match, but there are **481** primary-tumor samples (458 patients) against 473 printed. The 8-sample gap is unexplained.
- **Wrong in slides:**
  - Slide 5 says "17 core circadian genes" but lists **18**: ARNTL, CLOCK, NPAS2, PER1–3, CRY1–2, NR1D1–2, RORA, RORB, CSNK1D, CSNK1E, TIMELESS, TIPIN, DBP, NFIL3. The bulk figures (slides 7, 9) plot 17 genes without TIPIN. The single-cell legends plot 17 genes without ARNTL and with TIPIN.
  - Slide 4 says 1,111 tumors; slides 7–8 say 1,113.
- **Biology:**
  - TIPIN is a replication-fork and checkpoint partner of TIMELESS, not a core clock component.
  - CSNK1D/E are post-translational regulators whose mRNA is not expected to oscillate strongly.
  - Including these genes is defensible as "clock-associated", but they should not be read as rhythmic outputs.
  - The DBP/NFIL3 pair (D-box activator and repressor) is appropriate.
- **Our choice:** every bulk test is run for both the 17-gene (no TIPIN) and 18-gene panels (`slide6_de_all_recipes.tsv`, `panel` column).

## Slide 6: differential expression (12/17)

**Reproduction (executed): exact.**

| Recipe | Matches 15 visible mean differences (±0.005) | Significant genes over 36 aliquot choices (Wilcoxon / paired t) |
|---|---|---|
| **log2(raw STAR count + 1)** | **15/15** (aliquot scenario 29 only) | 12 / 11–12 |
| log2(count / DESeq2 size factor + 1) | 3/15 | 12–14 / 12–13 |
| log2(TPM + 1) (earlier repo recipe) | 1/15 | 11–12 / 10–12 |

- **Ambiguity:** the slides do not name the expression unit, the test or the aliquot rule. Raw unnormalised counts are the only recipe that reproduces the printed numbers.
- **Aliquot choice:** four patients have several tumor aliquots. Only one of the 36 combinations reproduces all 15 values, and no simple rule (first or last barcode) selects it. This is an inferred choice, not a documented one.
- **Wrong in slides:** CRY2 and NFIL3 panels are missing from the figure (15 visible plots for a 12/17 claim).
- **Paired DE on raw counts:** this is a methodological weakness, although in a paired design the error is only a per-pair depth offset. The conclusions are robust: 12–14 genes are significant after normalisation. The main effects keep their direction under every recipe: PER1/2/3, NR1D1/2, RORA, NFIL3 and CRY2 down; TIMELESS up.
- **Biology: supports differential expression, not clock disruption.**
  - TCGA samples have no recorded collection time. A mean shift in clock-gene levels can come from different time-of-day sampling between tumor and normal surgery, or from a damped oscillation.
  - Composition matters more. "Solid tissue normal" breast is adipose- and stroma-rich, while tumors are epithelial-rich. Clock genes are expressed at different levels across these cell types.
  - TIMELESS up in tumors is consistent with higher proliferation (a replication function), not necessarily with the clock.

## Slides 7–8: co-expression

**Reproduction (executed):**
- Slide 7 normal matrix = **Pearson on log2(raw count + 1)**: 136/136 pairs within rounding (MAE 0.002).
- Slide 8 BRCA normal matrix = **Spearman on raw counts**: 136/136 (MAE 0.003).

The two slides therefore use different correlation methods for the same samples, and slide 7 does not say which.

**Full cohorts (executed 2026-12-10, `bulk_raw_counts/outputs/full_cohort/`):**
- **Slide 7 BRCA tumor matrix: reproduced.** Pearson on log2(raw count + 1) over all 1,111 primary-tumor samples gives MAE 0.0047 and r = 1.000 with the printed matrix. 65% of pairs are within rounding, and the largest error is 0.02. The slide therefore used every tumor sample, including second aliquots of the same patient: one tumor per patient (n = 1,095) fits worse (MAE 0.018). The label n = 1,113 is two more than GDC returns.
- **Slide 8 CRC tumor matrix: not reproduced.** No sample definition comes close: paired tumors (n = 50), all 647 tumors, COAD or READ alone, or the 51 normals. Spearman, Pearson and Kendall all give MAE 0.18–0.37 and r 0.34–0.60. Random sets of 51 tumors give at best MAE 0.22.
  - The printed matrix has mean off-diagonal 0.26, against 0.58 for TCGA CRC tumors under the same recipe.
  - The CRC matrix was therefore built from different data or a different recipe, which the slides do not state. A transcription error cannot be excluded either.
  - The "51 per group" label also cannot be paired tumor–normal: only 50 CRC patients have both.

**Wrong in slides:** sequencing depth inflates the correlations. Under the slide recipe every gene correlates with library size (mean r = +0.44 normal, +0.47 tumor), and the mean pairwise correlation is 0.28. After DESeq2 size-factor normalisation it is 0.03 (normal) and 0.06 (tumor) (`depth_dependence.tsv`).

**Biology (executed, `antiphase_pairs_by_recipe.tsv`):**
- In a working clock the BMAL1/ARNTL limb peaks in antiphase to the REV-ERB/DBP/PER limb. Across people sampled at different times, the two limbs should therefore be **negatively** correlated. This is the basis of the clock correlation distance of Shilts et al. 2018 (PeerJ 6:e4327).
- Mean Spearman correlation of ARNTL with NR1D1, NR1D2, DBP and PER3:

| | Normal | Tumor |
|---|---|---|
| Slide recipe (raw counts) | −0.18 | +0.35 |
| **Depth-normalised** | **−0.55** | **+0.10** |

- Normalisation therefore *reveals* the expected antiphase structure in adjacent normal tissue and shows it is lost in tumors. Within-limb pairs stay positive (NR1D1–DBP 0.72 → 0.40; NR1D2–PER3 0.91 → 0.70).
- All 10 highlighted tumor-minus-normal changes on slide 7 keep their sign under every recipe.
- **Conclusion:** the co-expression claim is directionally supported, and more convincingly with correct normalisation. It is consistent with published pan-cancer evidence.
- **Caveat:** cell-composition differences can also change co-expression. Bulk data cannot separate "disrupted clock in tumor cells" from "different mixture of cells".

**Validation on the full cohorts, depth-normalised (executed 2026-12-10, `bulk_raw_counts/outputs/full_cohort_depth/`).** This is not reproduction; it removes sequencing depth with DESeq2-style size factors computed over all protein-coding genes. Tumors are one sample per patient.

| Cohort | Group | n | Gene–depth r: slide recipe → size factor | Mean off-diagonal Spearman: slide → size factor | ARNTL vs NR1D1/NR1D2/DBP/PER3, size factor (95% patient bootstrap) |
|---|---|---|---|---|---|
| BRCA | normal | 113 | 0.44 → 0.02 | 0.28 → 0.01 | **−0.56** (−0.67 to −0.46) |
| BRCA | tumor | 1,095 | 0.45 → 0.03 | 0.28 → 0.06 | **+0.08** (0.04 to 0.13) |
| CRC | normal | 51 | 0.49 → 0.04 | 0.29 → 0.09 | **−0.39** (−0.56 to −0.19) |
| CRC | tumor | 624 | 0.75 → 0.05 | 0.61 → 0.05 | **+0.10** (0.06 to 0.16) |

- **The co-expression claim holds on the full cohorts once depth is removed.**
  - The expected negative correlation between the ARNTL limb and the PER/NR1D/DBP limb is clear in normal breast and colon.
  - In tumors it is lost, with a slightly positive correlation.
  - CPM gives the same direction (`depth_and_antiphase.tsv`).
- **Paired test** (`paired_label_swap_test.tsv`; 113 BRCA and 50 CRC patients; 5,000 within-patient label swaps):
  - The tumor-minus-normal change in the antiphase score is +0.66 (BRCA) and +0.49 (CRC) under size factors.
  - The whole 17-gene matrix also differs more than under any swap: distance 3.40 against a null mean of 1.50 for BRCA, and 3.86 against 2.32 for CRC.
  - Both give p < 0.001 (the smallest attainable p is 0.0002), and this holds under all three recipes.
- **Slide 7's specific pattern survives normalisation:** the tumor-minus-normal matrix correlates r = 0.90 (size factor) and 0.95 (CPM) with the printed delta, and all 10 highlighted pairs keep their sign.
- **What the slide recipe got wrong:**
  - The overall *level* of correlation is a depth artefact. The mean pairwise Spearman falls from 0.28 to 0.01–0.06 in BRCA, and from 0.61 to 0.05 in CRC tumors.
  - The slides' large CRC tumor correlations are therefore mostly library size.
- **Limits:** tumor purity and cell composition differ between tumor and normal tissue, and sampling time of day is unknown. A loss of antiphase across people is consistent with clock disruption in tumor cells, but it does not isolate it.

## Slide 9: PCA

- **Reproduction (executed):**
  - Normal PC1/PC2 = 34.46/21.91 (slide 34.5/21.9): standardised PCA on log2 raw counts.
  - Tumor 34.9/14.8 is **not reproduced, even on the full cohort**. The same standardised recipe on all 1,111 tumors gives 36.4/11.9; paired tumors give 35.5–37.0 / 10.3–12.7.
  - The closest variant is PCA on centred, unscaled log2 counts: 34.2/15.1 (17 genes) or 33.5/14.8 (18 genes). That is a different recipe from the one that reproduces the normal PCA exactly, so no single recipe matches both panels.
- **Full-cohort validation (depth-normalised):** under the slide recipe, PC1 tracks depth at |r| = 0.76 in all 1,095 BRCA tumors and 0.95 in CRC tumors, where PC1 explains 65%. After size factors, tumor PC1 falls to 21.4% (BRCA) and 22.6% (CRC), against 30.3% and 32.7% in normals. So, depth removed, tumors have *less* shared clock-gene structure than normals.
- **Wrong in slides:** PC1 correlates with log library size at |r| = 0.76 (normal) and 0.79 (tumor). The printed variance fractions mostly describe sequencing depth. After normalisation, normal PC1 is 30.2%, tumor PC1 is 21.9%, and |r(PC1, depth)| = 0.34 and 0.03.
- **Biology:** "PCA agrees with disruption" is not supported. The PC structure under the slide recipe is technical, and PCA shape alone cannot identify a clock state.

## Slides 10–12: hypothesis, CYCLOPS and the uniformity loss

**Reproduction:**
- A CYCLOPS-style circular autoencoder with the Wang & Isola uniformity loss (temperature t=2) is implemented in `census_cyclops/model.py`.
- It is a linear encoder to two coordinates, normalised onto the unit circle, with a linear decoder.
- The original CYCLOPS (Anafi et al. 2017) adds eigengene compression, seed-gene selection and multiple restarts. We did not use or translate the original Julia code.

**Ambiguity:** the slides give no uniformity weight, temperature, optimiser, epochs, input scaling or restart rule. We used weight 0.1, t=2, Adam, 200 epochs and 3 restarts. These are our choices.

**Wrong in the premise (biology):**
- **Uniformity reflects the sampling schedule, not clock function.** If every donor has a working, synchronised clock, the pooled phase distribution is the distribution of *collection times*. Surgical specimens are taken mostly during working hours, so a functional clock would give *clustered*, not uniform, phases.
- **Disruption does not predict clustering.** Desynchronised cells within a donor spread their phases, which looks *more* uniform. A damped, low-amplitude clock gives an undefined phase.
- **The loss imposes the distribution being tested.** Recorded regularisation grid: 3 seeds × 4 weights × 3 stages × 2 populations, `uniformity_weight_grid_summary.tsv`.
  - Malignant core single-cell V falls from 0.56 (weight 0) through 0.14 (0.1) to 0.04 (1). Every population moves the same way.
  - In the core stages the malignant-minus-normal V contrast is ≈ 0 or negative at weight 0 (−0.02 single-cell, −0.02 minibulk). It peaks at weight 0.1 (+0.07) and shrinks again at weight 1 (+0.02).
  - Expanded minibulk follows the same pattern: +0.17 at weight 0, +0.38 at 0.1, +0.02 at 1.
  - The size of the headline contrast is therefore set by an undocumented hyperparameter. It nearly vanishes at weight 1 in every stage.
- **Phases are not stable across seeds.** At weight 0.1, agreement between seeds after the best rotation/reflection is only 0.36–0.59.
- **Linear methods are not unsuitable.** The CYCLOPS encoder is itself linear before the circular projection.

## Slides 13–16: dataset selection

**Reproduction (recorded): not achieved.** Census 2025-11-08, primary data, healthy-normal versus malignant (`cohort_vs_slides_13_16.tsv`). The single-cell work confirmed that our cohort fingerprint matches an independent re-freeze, so the gap is between our filters and the authors' unknown ones.

| Cell type | Slide N | Our N | Ratio |
|---|---|---|---|
| Luminal secretory | 34,284 | 309,745 | 9.0× |
| Luminal hormone-sensing | 24,923 | 202,209 | 8.1× |
| Lactocyte | 763 | 15,973 | 20.9× |
| Luminal progenitor | 678 | 15,396 | 22.7× |
| Basal-myoepithelial | 14,493 | 146,792 | 10.1× |
| Malignant | 134,563 | 401,487 | 3.0× |

**Release audit (executed on Cameron's Mac, 2026-12-09):** no long-term Census release, and no selection of whole datasets, diseases or assays, reproduces the six counts. Details are under Remaining work, step 1.

**Ambiguity:**
- Census release, dataset list, disease filter, assay filter and QC are all unstated.
- The slides' smaller counts imply stricter filters or a subset of datasets.
- Lactocyte and progenitor counts drop from 763/678 (slide 15) to 734/670 (slide 23) without explanation.

**Wrong in the design (recorded, `cohort_audit.json`):**
- Normal cells come from 8 datasets and malignant cells from 6 other datasets, with **zero shared datasets or collections**.
- Cancer status is fully confounded with study (lab, dissociation, assay version, donor population, time of sampling). No within-study comparison exists.
- If the authors' cohort is a subset of these Census sources, it inherits the same confounding.

## Slides 17–19: KNN minibulk aggregation (k=50, Nk=10,000)

**Reproduction:** cosine KNN in clock-gene space, k=50, mean of neighbours including self. Nk=10,000 is interpreted as the number of anchors.

**Ambiguity:**
- Nk is undefined.
- Neighbours are drawn across donors, and the slides do not say whether they should be.
- Normalisation order, zero-profile handling and fewer-than-50 handling are unstated.

**Wrong / risky (recorded):**
- **Overlap:** overlapping neighbourhoods make 10,000 minibulks far fewer independent observations. The neighbours are also selected *in the space that defines phase*, so smoothing reinforces whatever structure the selection used.
- **Gene-permutation null** (`null_gene_permutation.tsv`): independently permuting each gene within dataset × donor × cell type × depth strata preserves each gene's distribution in each stratum but destroys clock co-expression. Malignant V is unchanged:

| Stage | Malignant V, observed | Malignant V, 3 permutations |
|---|---|---|
| Single-cell | 0.143 | 0.136–0.145 |
| Core minibulk | 0.167 | 0.129–0.139 |
| Expanded minibulk | 0.432 | 0.436–0.450 |

- The concentration in malignant cells therefore comes from stratum-level composition (dataset, donor, cell type, depth), not from coordinated clock-gene expression. Three further shuffles (replicates 4–6, run in a later CPU session) gave malignant V 0.13–0.17, consistent with the HPC result. Six permutations is still a diagnostic, not a calibrated test.
- **Technical tracking** (`phase_vs_technical_R2.tsv`): the inferred phase tracks detected-gene count with R² up to 0.34 (expanded minibulk), so part of the circle is a technical axis.

## Slides 20–21: expansion to 50 genes

**Reproduction: not possible as specified.**
- Slide 20 says 50 genes "optimised on mammalian normal function". Slide 21's legends show 40 names, and no list or selection criterion is given.
- We used 38 genes: the visible names available in every Census source. ARNTL, CIART and NOCT are not measured in all sources.

**Wrong in slides:**
- The 50-gene panel is unpublished.
- "Optimised" gene selection on the same data and then evaluated on it risks circularity.
- ARNTL, the core positive-limb gene, is missing from the expanded legends.

**Recorded matched-panel factorial** (same cells, 2×2 graph genes × model genes, `population_contrasts.tsv`): malignant-minus-normal V is

| Graph genes | Model genes | V contrast |
|---|---|---|
| Core | Core | 0.10 |
| Core | Expanded | 0.38 |
| Expanded | Core | 0.23 |
| Expanded | Expanded | 0.33 |

These are one seed and one weight. The "improvement" after expansion depends on which step uses the extra genes. That is not evidence that the extra genes carry circadian information.

## Slide 22: maximum phase density gradient

**Reproduction (recorded): not reproduced.**
- Rank agreement with the printed maxima across our three stages: Spearman ρ = 0.32–0.52 (`slides22_23_rank_agreement.tsv`).
- In both core stages basal-myoepithelial cells, not malignant cells, have the highest histogram peak. Core single-cell: 0.56 vs malignant 0.30.
- Malignant cells rank first only in the expanded minibulk stage.

**Ambiguity:** the density estimator, bins, origin, bandwidth and which fit produced the table are not stated. We used 36 bins and a von Mises KDE with κ=8.

**Wrong in slides:**
- The slide 22 table does not match the slide's own histograms: slide 21 bars read 0.572 (malignant) and 0.249 (luminal) against 0.58 and 0.23 printed.
- "Functional / partial / arrested" labels are assigned from a single descriptive number with no uncertainty and no timing data.
- The "gradient" ranking of normal subtypes reverses under slide 23's own metric. Basal is 2nd of 6 by density and last of 10 by V; luminal epithelial is last by density and 2nd by V.
- Luminal epithelial is labelled "functional" on slide 22 but ranks as the second most non-uniform on slide 23.
- Maximum density from a histogram also depends on bin width and on sample size.
- **Not reproducible between machines.** Malignant core-minibulk maximum density was 0.48 on the Mac run and 0.56 on a later rerun with identical code, configuration and cohort. Kuiper V barely moved (0.167 vs 0.165). Maximum density is too unstable to support a ranking at the two-decimal precision printed on slide 22.

## Slide 23: Kuiper deviation from uniformity

**Reproduction:**
- **Recorded:** malignant has the largest V in our fits, which agrees with the printed ranking (Spearman ρ with printed V = 0.53–0.58 over 10 populations).
- **Not matching at our default weight (0.1):** malignant V is 0.14–0.44 here against 0.096 printed.
- **Uniformity-weight sweep (executed 2026-12-09, HPC, 144 fits, `validation_summary/outputs/uniformity_weight_calibration.tsv`):**
  - V depends strongly on the undocumented weight. Malignant core single-cell V falls from 0.143 at weight 0.1 to 0.043 at weight 1.0.
  - The pre-registered rule selects **weight 0.15** for both core stages and **0.2** for expanded minibulk. At 0.15, core single-cell gives malignant 0.086 and pooled normal 0.051 (printed 0.096 and 0.047). Core minibulk gives 0.093 and 0.062.
  - So a single setting near 0.15 brings both printed values within about 10–30%. That is consistent with the slides having used a weight somewhat above our default. It is chosen to match, so it is not evidence for the biological claim.
  - **R is not reproduced at any weight.** At the calibrated weight, malignant R is 0.09–0.14 against 0.0086 printed. R only reaches about 0.01 at weight 1.0, where V is too low (0.04–0.07). Some other unreported setting (temperature, scaling, cohort) must also differ.
  - **The cancer–normal gap is a tuning outcome.** The malignant-minus-normal V gap is 0.075 at weight 0.1, 0.03–0.035 at the calibrated weight and 0.02 at weight 1.0 (core stages). The printed gap is 0.049. Malignant stays above pooled normal at every weight and stage, but the HPC gene-permutation null shows that this ordering survives destroying gene–gene co-expression.
  - **The loss imposes uniformity.** R falls towards zero in both populations as the weight rises. The distribution that slides 10 and 22–23 read as a functional clock is therefore partly set by the regulariser.
  - Expanded minibulk is unstable across seeds near the calibrated range: malignant V is 0.20–0.33 at weight 0.15.
  - Maximum histogram density barely tracks the weight. Malignant core-minibulk density stays at 0.48–0.55 from weight 0.1 to 1.0, while V halves. Slide 22's metric and slide 23's metric therefore do not measure the same thing.
  - Engine note: the sweep ran on the HPC GPU backend (`gpu_gate.json` passed; `model.py`, `aggregation.py` and `pipeline.py` hashes differ from `main` because of the backend wrapper). Weight-0.1 seed-20261203 values equal the earlier HPC observed values (malignant core-minibulk V 0.1668).

**Wrong in slides (executed, `reproduction_specification/SLIDE23_FORMULA_CHECK.md`):**
1. **P-values use the wrong tail formula.**
   - All 10 printed p-values equal `2·exp(−2λ²)` with `λ = (√n + 0.155 + 0.24/√n)·V`. That is the leading term of the Kolmogorov–Smirnov tail, not the Kuiper tail.
   - The correct finite-n Kuiper probability for lactocytes is **0.218** (100,000-draw Monte Carlo 0.218), against 0.0298 printed. The significance claim fails.
   - Luminal progenitor: 0.678 against 0.178 printed.
2. **n counts overlapping minibulks or cells, not donors.** All rows except three are n = 10,000 (the minibulk cap). The p-values assume independent, fixed angles. Here the angles are fitted, regularised, smoothed across neighbours and clustered within donors, so even corrected p-values are not valid inference.
3. **Concentration is not a single phase.** The printed mean resultant length R is 0.0086 for malignant cells (luminal epithelial 0.0131 is the largest). A high V with R near zero means a multimodal or broad distribution, not "accumulation at a common phase".
   - The arrows are scaled to V, not R, so they visually overstate coherence.
   - R is not defined in the slides.
4. **No test of the malignant-versus-normal difference.** Each row is tested against uniform separately.

**Recorded donor and fitting controls** (`donor_refit_summary.tsv`, `fitting_scope.tsv`), expanded minibulk:
- Fitting malignant and normal in one common model: V contrast 0.43 − 0.06 = 0.37 falls to 0.32 − 0.26 = 0.07.
- Equal donor weighting: contrast 0.045, with exploratory 20-refit donor interval −0.023 to 0.169, which **includes zero**.
- The max-density contrast reverses sign (−0.02).

## Slides 22–23 at the calibrated weight (executed on HPC 2026-12-09)

**3A. Reproduction** (`validation_summary/outputs/calibrated_slides22_23_*.tsv`). This is the repo pipeline on all 10 populations at weight 0.15 for the core stages and 0.2 for expanded minibulk. The weight was chosen to match slide 23, so agreement here is a method-reproduction result only.

| Stage | Malignant V (printed 0.0964) | Pooled normal V (0.0474) | Malignant V rank of 10 | Rank agreement with printed V (ρ) | Rank agreement with printed R (ρ) | Slide 22 density rank agreement (ρ, 6 types) |
|---|---|---|---|---|---|---|
| Core single-cell | 0.087 | 0.052 | 1 | 0.61 | 0.95 | 0.67 |
| Core minibulk | **0.096** | 0.058 | 2 (basal-myoepithelial 0.104) | 0.52 | 0.85 | **0.84** |
| Expanded minibulk | 0.116 | 0.037 | 1 | 0.65 | 0.49 | 0.12 |

- **Closest match: core minibulk.** Malignant V is 0.0960 against 0.0964 printed. Max density is malignant 0.54, basal 0.37 and basal-myoepithelial 0.46, against printed 0.58, 0.36 and 0.35.
- **What still differs:**
  - Luminal epithelial V is 0.08 against 0.061, and basal-myoepithelial V is 0.104 against 0.048. In core minibulk, malignant is not the most non-uniform population.
  - The density ranking is not monotone in the slide's "arrested > partial > functional" order: luminal epithelial (0.34) ties hormone-sensing.
  - R ranks agree well (ρ 0.85–0.95 in the core stages), but our R values are 3–13 times the printed ones. So the slides' R is probably a rescaled or differently computed quantity.
- **Conclusion for reproduction:** with one undocumented setting tuned, the slide 22–23 pattern is approximately reproduced, closest in core minibulk. It is not reproduced exactly, and different slides match different stages best.

**3B. Control: 20-replicate gene-permutation null at the same weights** (`calibrated_null_20.tsv`). Each gene is permuted within dataset × donor × cell type × depth quartile, which destroys gene–gene co-expression and keeps composition. The graph and model are then refitted.

| Stage | Observed malignant − normal V gap | Null gap: mean (range) | Empirical p (gap ≥ observed) |
|---|---|---|---|
| Core single-cell | 0.035 | 0.045 (0.032–0.053) | 0.95 |
| Core minibulk | 0.038 | 0.043 (0.006–0.070) | 0.76 |
| Expanded minibulk | 0.080 | 0.068 (0.054–0.077) | 0.048 |

- In both core stages, including the one that best reproduces the slides, **shuffled data give the same or a larger malignant–normal gap.** Malignant V alone is also inside its null range (p = 0.14 and 0.62). The same holds for max density (p = 0.43–0.90).
- In expanded minibulk the observed gap exceeds all 20 shuffles, but only by 0.012. About 85% of the gap is reproduced by composition alone. Nine stage × metric tests were run, so a single p = 0.048 (the smallest attainable with 20 draws) is weak evidence.
- **Conclusion:** at the slide-calibrated setting, the cancer–normal difference on slides 22–23 is what dataset, donor, cell-type and depth composition produce without any coordinated clock-gene expression. It cannot be read as clock disruption.

## Slide 24: expression along inferred phase

- **Reproduction:** row-normalised trajectories and heatmaps exist for every calibrated fit (`reproduction_results/calibrated_20261209/*/pipeline/*/*/all_gene_row_normalized_heatmap.png`). The slide heatmaps have no numeric scale beyond 0–1 per row, so only the slide 25 windows were compared numerically.
- **Wrong in slides:**
  - Row min-max normalisation removes absolute level and amplitude, so between-population amplitude cannot be read from the colours.
  - The genes shown are the genes used to infer the phase, so smooth "waves" along that phase are expected by construction.
- **Biology:**
  - The expected-order schematic is ARNTL/NPAS2 opposite PER/CRY/NR1D/DBP.
  - It could be an internal check, *if* the order is recovered for genes **not used to fit the phase**.
  - Without registration to real time, a mirror-image ordering (the circle's orientation is arbitrary) must also be counted as a match.

## Slide 25: single-gene peak analysis

- **Reproduction:** printed windows are transcribed for all 21 genes in both populations (`reproduction_specification/slide25_window_targets_approx.tsv`). Generated windows exist for each fit.
- **Wrong in slides:** threshold, smoothing and phase origin are unstated. Phases from separately fitted populations share no common origin, so peak shifts between malignant and normal are not interpretable.
- **Calibrated-weight comparison (executed, `validation_summary/slide25_window_comparison.py`):**
  - Each population's 21 fitted peaks were aligned to the slide's window midpoints by the best rotation and reflection. A gene-label permutation null applies the same alignment, so its flexibility is accounted for.

    | Stage | Population | Mean peak error (h) | Shuffled-label null (h) | p | Peak spread R, fitted vs slide |
    |---|---|---|---|---|---|
    | Core single-cell | malignant | 4.0 | 4.7 | 0.016 | 0.22 vs 0.84 |
    | Core single-cell | pooled normal | 3.7 | 4.2 | 0.14 | 0.44 vs 0.58 |
    | Core minibulk | malignant | 4.9 | 5.0 | 0.35 | 0.13 vs 0.84 |
    | Core minibulk | pooled normal | 4.3 | 4.6 | 0.27 | 0.28 vs 0.58 |
    | Expanded minibulk | malignant | **2.4** | 3.3 | **0.001** | 0.59 vs 0.84 |
    | Expanded minibulk | pooled normal | 3.2 | 4.0 | 0.022 | 0.53 vs 0.58 |

  - **Gene order:** partly reproduced in expanded minibulk, which is the stage the window genes (TEF, HLF, BHLHE40/41) were trained in. It is not reproduced in the core stages. Typical errors are 2–5 hours on a 24-hour axis.
  - **The slide's key pattern is not reproduced.** Slide 25 shows malignant peaks bunched together (R = 0.84 across 21 genes) and normal peaks spread (0.58). In the core stages our malignant peaks are *more* spread than normal (0.22 vs 0.44, 0.13 vs 0.28). Only expanded minibulk has the slide's direction, and much more weakly (0.59 vs 0.53).
  - **The slide's own normal panel lacks the expected clock order.** In a working clock the CLOCK/NPAS2/NFIL3/CRY1 (RORE) arm peaks roughly opposite the PER/NR1D/DBP/TEF (E-box) arm, about 8–12 h apart.
    - On slide 25 the two arms are 2.1 h apart in normal cells and 0.2 h apart in malignant cells. Our fits give 1.3–6.1 h.
    - The "functional" normal clock on slide 25 therefore does not show the antiphase that defines a functional clock.
  - These genes were also used to infer the phase, so agreement would still not be independent evidence.
- **Recorded held-out test** (genes withheld from both graph and model; donors held out): 56/63 folds have positive R² for predicting expression from phase (mean 0.12, median 0.09). Phase carries generalisable co-expression information. That is not the same as circadian timing.

## Slide 26: conclusions and future work

| Conclusion | Assessment |
|---|---|
| "KNN minibulk + CYCLOPS enables phase inference at atlas scale" | The pipeline runs at atlas scale. Whether it infers *circadian* phase is untested: no timed data, phase unstable across seeds, contrast insensitive to co-expression |
| "Malignant cells show the strongest disruption" | Malignant has the largest V under the slide's metric. Not robust to common fitting or donor weighting, confounded with study, and V is not a disruption measure |
| "Normal cells maintain functional clocks consistent with differentiation hierarchy" | Not supported. The subtype order reverses between the two metrics the deck uses, and "uniform phase" does not indicate function |

Future work listed on the slide (timed datasets, Tempo/scRitmo, other cancers) is **not** part of this reproduction.

---

## Our own departures and known weaknesses

- **Bulk:** full GDC cohorts were run on 2026-12-10 (slides 4, 7–9 sections). The CRC tumor matrix and the slide 9 tumor PCA remain unreproduced. The aliquot choice for four patients is inferred.
- **Single cell:**
  - Our cohort differs from the authors' (bigger, different filters).
  - Hyperparameters, the 38-gene panel and the Nk interpretation are our choices.
  - Our autoencoder is CYCLOPS-like, not the original code.
  - Only six permutations, 20 donor refits and one seed for the factorial were run.
- **Slide transcription:** matrices and bars were read from images with up to ±0.01 reading error.

**Remaining differences from the slides' method after calibration** (none can be pinned from the slides):
- **Cohort:** unrecoverable (step 1). Ours has about 3× the printed malignant cells, from different source datasets.
- **Genes:** ARNTL (BMAL1), CIART and NOCT are absent from Census for some contributing datasets. The core panel is 17 without ARNTL; the expanded panel is 38, not 50.
- **Model settings still unstated:** uniformity temperature t (we use 2), optimiser, learning rate, epochs, restarts, batch size and input scaling. Only the weight has been calibrated, and only to one number per population.
- **R does not match at any weight.** Two candidate explanations were checked against the sweep phases, and neither works:
  - A different temperature would change V and R together; no weight in the sweep gives V ≈ 0.096 with R ≈ 0.009.
  - Computing R on hours mistaken for radians gives 0.02–0.12, not 0.002–0.013.
  - The slides' R is undefined, so its computation cannot be identified.
- **Slide 23 does not match slide 18's own histogram.** Slide 18 (core minibulk, malignant) shows one bin at density ≈ 2 near π/4 and almost no mass from 0 to π/2 elsewhere. Read from the image, that alone implies Kuiper V of roughly 0.2 or more, against 0.096 on slide 23. Slide 23 was probably produced by a different fit or subsample, so no single stage can match both slides.
- **Phase units:** slide 23's polar plot is in hours. Without timed samples, hours are a relabelling of radians, not clock time.

## Remaining work (plan agreed 2026-12-09)

The HPC controls in `2ae5050` (fitting scope, matched panel, permutation null, donor, held-out) already answer the
validation questions for the current cohort, and the conclusions above do not depend on more controls of that
cohort. What remains is **reproducing the slide numbers themselves**: matching the cohort and calibrating the
undocumented uniformity weight. After that, the controls are rerun once on the matched cohort. Nothing in this
section has been executed yet.

Order: step 1 is finished (the cohort cannot be recovered). Step 2's sweep is done. Step 3 (calibrated rerun) and step 4 (GDC) are independent. Step 3 runs on the current 2025-11-08 cohort.

### 1. Match the slide cohort (slides 14–16). **Done 2026-12-09: not recoverable**

`audit_census.py` was run on all five long-term Census releases (2023-07-25 to 2025-11-08), plus a non-primary variant for
2024-07-01 and 2025-01-30 (`results/census_audit_releases*/`). `validation_summary/census_strata_search.py` then searched every
subset of dataset × disease × assay × suspension × primary strata for each cell type
(`validation_summary/outputs/census_strata_search.tsv`).

- **Release.** 2023-07-25 and 2023-12-15 contain none of the six labels; 2023-12-15 has only the progenitor label.
  2024-07-01 has no malignant or basal-myoepithelial breast cells. The slides therefore used **2025-01-30 or later**.
- **Malignant count.** 2025-01-30 has 91,504 primary malignant cells, fewer than the printed 134,563. 2025-11-08 has 401,872.
  A weekly build between the two cannot be excluded, but it cannot be retrieved either.
- **No whole-strata selection fits.** Lactocytes (763) and luminal progenitors (678) each come from a single stratum in every
  release: dataset `9a64bf99`, 16 donors, 15,973 and 13,702 cells. The slides show **4.8% and 4.9%** of that dataset, nearly the
  same fraction for both. That fraction points to **within-dataset subsampling or cell-level QC** that the slides do not describe.
  No dataset, disease or assay choice can produce those counts.
- **Close sums for malignant and basal-myoepithelial in 2025-11-08 are coincidence.** Malignant 134,562 vs 134,563 is the best
  of 32,767 subsets, and basal-myoepithelial 14,496 vs 14,493 the best of 8,191. With that many subsets a near-exact total is
  expected by chance, so it identifies nothing.
- **Consequence.** The slides' cell-level cohort cannot be reconstructed from Census metadata. 2025-11-08 (primary, 10x UMI)
  remains the declared approximation. Its malignant count, 401,487, equals the audit's 401,872 minus 385 Smart-seq2 cells
  removed by the UMI filter, which confirms the freeze. Numerical agreement with slides 13–23 is therefore limited to rankings
  and qualitative patterns, unless the authors provide their cell list.

### 2. Calibrate the uniformity weight (slides 12, 22–23). **Sweep done 2026-12-09**

**Result:** the rule selects weight **0.15** (core single-cell and core minibulk) and **0.2** (expanded minibulk).
Results are in the slide 23 section and `validation_summary/outputs/uniformity_weight_calibration.tsv`
(`python validation_summary/uniformity_weight_calibration.py`). Outputs: `reproduction_results/sweep_20261209/`.
**Still to run:** the 10-population pipeline at the calibrated weights (the "Then" item below). The original commands follow for the record.


From `~/buffa_hpc` after `git pull` of this branch into the package directory (copy `buffa_gpu_hpc/run_sweep.slurm`):

```bash
sbatch --account="$(whoami)" --partition=stud --qos=stud --job-name=buffa_sweep \
  --cpus-per-task=6 --mem=48G --time=24:00:00 --gres=gpu:4g.40gb:1 \
  --output=logs/%x_%j.out --error=logs/%x_%j.err buffa_gpu_hpc/run_sweep.slurm
```

- **What it runs:** 144 fits (weights 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0 × 3 seeds × 3 stages × malignant/epithelial-all). It writes to a new root, `results/sweep_uniformity_weight_v1/`, with its own GPU gate. The completed results are untouched.
- **Selection rule (fixed now):** for each stage, choose the weight that minimises |V_malignant − 0.0964| + |V_epithelial_all − 0.0474|, averaged over seeds. Report the whole grid, and label the result "weight calibrated to the slide".
- **Then:** step 3A below.
- **Caveat:** this is method reproduction. It cannot be used as evidence for the biological claim, because the weight is chosen to match.

### 3. Calibrated rerun: reproduction (3A) and control (3B), kept separate. **Done 2026-12-09**, results in the slides 22–25 sections

Script: `hpc/buffa_gpu_hpc/run_calibrated.slurm`. Each weight gets its own root, config and GPU gate under
`results/calibrated_weight_<w>_v1/`. Nothing already completed is touched.

**3A. Slides-faithful reproduction (`main`).** The repo pipeline for all 10 populations at the calibrated weight:
0.15 for core single-cell and core minibulk, 0.2 for expanded minibulk. Seed 20261203, 3 restarts.
- **Produces:** slide 13–21 histograms, slide 22 densities, slide 23 V and R, and the slide 24–25 trajectories and 21-gene windows.
- **Compared with:** printed slide values only (`summarise_census_results.py`, and `slide25_window_targets_approx.tsv` for windows).
- **Label in results:** "reproduction, uniformity weight calibrated to slide 23".

**3B. Control, not reproduction (`null`).** A 20-replicate gene-permutation null at each calibrated weight
(observed plus 20 permutations × 3 stages × malignant / pooled normal, 126 fits per weight). It answers whether the
calibrated malignant–normal contrast exceeds what dataset/donor/depth composition alone produces. The other-stage fits
in each null run are a neighbouring-weight sensitivity.

Estimated GPU time, from the earlier runs (24 null fits in 75 min; 144 sweep fits in 7.2 h): 3A about 2–4 h per weight,
3B about 6–7 h per weight. Resubmitting after a timeout resumes.

On the Mac:

```bash
cd ~/circadian_cancer_inference_publish
git fetch origin && git checkout claude/project-thread-ynb1g4 && git pull
scp slides_reproduction/hpc/buffa_gpu_hpc/run_calibrated.slurm bocconi-hpc:~/buffa_hpc/buffa_gpu_hpc/
```

On the cluster (`ssh bocconi-hpc`). The reproduction jobs go first, and each null waits for its reproduction job:

```bash
cd ~/buffa_hpc
S=(--account="$(whoami)" --partition=stud --qos=stud --cpus-per-task=6 --mem=48G --time=24:00:00 \
   --gres=gpu:4g.40gb:1 --output=logs/%x_%j.out --error=logs/%x_%j.err)
M15=$(sbatch --parsable "${S[@]}" --job-name=buffa_cal_main_0.15 buffa_gpu_hpc/run_calibrated.slurm main 0.15)
M20=$(sbatch --parsable "${S[@]}" --job-name=buffa_cal_main_0.2 --dependency=afterok:$M15 buffa_gpu_hpc/run_calibrated.slurm main 0.2)
N15=$(sbatch --parsable "${S[@]}" --job-name=buffa_cal_null_0.15 --dependency=afterok:$M20 buffa_gpu_hpc/run_calibrated.slurm null 0.15)
sbatch --parsable "${S[@]}" --job-name=buffa_cal_null_0.2 --dependency=afterok:$N15 buffa_gpu_hpc/run_calibrated.slurm null 0.2
squeue -u "$(whoami)"
```

If a job times out, resubmit the same `sbatch` line without `--dependency`.

Bring back aggregate outputs only. Per-cell tables and donor labels stay on the cluster:

```bash
cd ~/circadian_cancer_inference_publish/slides_reproduction
for W in 0.15 0.2; do
  rsync -a --include 'expression_trajectories.tsv.gz' --exclude 'inputs/' --exclude '*.tsv.gz' --exclude 'null_strata_*' \
    --exclude 'population_dataset_donor_counts.tsv' --exclude 'donor_descriptive_metrics.tsv' \
    bocconi-hpc:~/buffa_hpc/results/calibrated_weight_${W}_v1/ \
    reproduction_results/calibrated_20261209/weight_${W}/
done
git add -f reproduction_results/calibrated_20261209 && git commit -m "Add calibrated-weight reproduction and null outputs" && git push
```

### 4. Full TCGA cohorts (slides 4, 7–9)

**4A. Reproduction: done 2026-12-10.** `bulk_raw_counts/full_cohort_check.py` runs the slide recipes on the full GDC clock-gene counts (`data/full/`, downloaded 2026-12-09). Results are in the slides 4, 7–8 and 9 sections.

**4B. Validation, depth-normalised: done 2026-12-10** (results in the slides 7–8 and 9 sections). `bulk_raw_counts/full_cohort_depth.py` is kept separate from 4A because it changes the slides' recipe on purpose. It asks whether the co-expression and PCA picture survives removal of sequencing depth on the full cohorts.
- **Why library sizes are needed:** the clock-gene files cannot be depth-normalised on their own, because size factors need every gene. GDC is blocked from the cloud session, so the library sizes come from the Mac's GDC cache via `fetch_tcga_libsizes.R`.
  - It writes `data/full/brca_libsizes.tsv` and `crc_libsizes.tsv`.
  - CRC is COAD + READ pooled, so it shares one size-factor reference.
  - It uses the same size-factor rule as the 113-pair analysis.
- **Recipes:** slide raw counts (for contrast), DESeq2-style size factors (primary), and CPM on the protein-coding library (sensitivity).
- **Analyses,** for BRCA and CRC, normals and tumors with one sample per patient:
  1. Depth dependence: gene–depth correlation, mean off-diagonal Spearman, PC1/PC2 % and |r(PC1, depth)|.
  2. Antiphase score: mean Spearman of ARNTL with NR1D1, NR1D2, DBP and PER3, with a patient bootstrap 95% interval.
  3. Paired test on patients with both samples (113 BRCA, 50 CRC):
     - Tumor-minus-normal change in the antiphase score, and the whole-matrix distance.
     - The null swaps tumor and normal labels within patients, with 5,000 draws, so the patient is the unit.
     - This is the statistical test the slides lack for "co-expression lost in cancer".
  4. Slide 7 tumor-minus-normal delta under each recipe: correlation with the printed delta and how many of the 10 highlighted pairs keep their sign.
  5. Check: the downloaded library sizes must equal the 232 locally recomputed BRCA samples exactly.
- **Library-size check passed:** the 232 locally recomputed BRCA samples have identical library sizes, and their size factors agree in order (ρ = 0.997).
- **What it can establish:** whether the depth-normalised antiphase loss in tumors, so far shown on 113 BRCA pairs, holds on the full BRCA and CRC cohorts with patient-level inference.
- **What it cannot establish:** bulk data still cannot separate a disrupted clock in tumor cells from a different cell mixture or a different time-of-day sampling distribution.

Library sizes: `data/full/{brca,crc}_libsizes.tsv`, produced on the Mac by `Rscript fetch_tcga_libsizes.R data/full` (commit `b21c5d0`).

### Out of scope for the reproduction

| Item | Why |
|---|---|
| A breast cohort with malignant and normal cells from the same study | Independent validation; it would remove the study confound |
| Timed validation of the autoencoder, Tempo/scRitmo, other cancers | Slide 26 future work |

## Side analyses not part of the reproduction

See [SIDE_ANALYSES.md](SIDE_ANALYSES.md). They use different methods or data from the slides and are not cited as evidence above.

## References

- Anafi RC et al. CYCLOPS reveals human transcriptional rhythms in health and disease. *PNAS* 2017;114:5312. https://doi.org/10.1073/pnas.1619320114
- Wang T, Isola P. Understanding contrastive representation learning through alignment and uniformity on the hypersphere. *ICML* 2020. https://proceedings.mlr.press/v119/wang20k.html
- Shilts J, Chen G, Hughey JJ. Evidence for widespread dysregulation of circadian clock progression in human cancer. *PeerJ* 2018;6:e4327. https://peerj.com/articles/4327
- Kuiper tail and finite-n correction: Stephens 1970, as implemented in Astropy `kuiper_false_positive_probability`. https://docs.astropy.org/en/stable/_modules/astropy/stats/funcs.html
- CZ CELLxGENE Census release 2025-11-08 documentation. https://chanzuckerberg.github.io/cellxgene-census/
