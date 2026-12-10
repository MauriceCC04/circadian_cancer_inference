# What the slides got right and wrong: final validation report

**Presentation:** Francesca Buffa, *AI, single-cell data and circadian rhythmicity* (CronoConf Milano; `CronoConfMilanoBuffa.pdf`).
**Repository state:** `main` after PRs #6 and #7 (commit `59173eb`), 2026-12-10.
**Detailed evidence:** [SLIDE_VALIDATION_REPORT.md](SLIDE_VALIDATION_REPORT.md) is the working report with every table. This file is the summary verdict. Where the two differ, the numbers here were re-checked against the output files listed in each section.

## How to read this report

Each slide section answers seven questions:

| Heading | Meaning |
|---|---|
| **Claimed** | What the slide says or shows. Read from the slide; nothing is added. |
| **Reproduced** | Whether our run gives the printed result. *Exactly* means within the printing precision. *Approximately* means close in value. *Rank/pattern only* means the ordering agrees but the values do not. |
| **Wrong or unsupported in the original** | Errors in the numbers, invalid statistics, internal inconsistencies, and conclusions the evidence does not support. |
| **Holds up** | What survives our checks. |
| **Assumed or approximated** | Choices we had to make because the slides do not say. None of them is attributed to the authors. |
| **Possible problems in our implementation** | Where our own work could be wrong or could bias the comparison. |
| **Unresolved, and what would settle it** | Open questions, and the author data or experiment that would close each one. |

Evidence types used below:
- **Executed:** run from committed inputs; output files are named.
- **Recorded:** aggregate outputs of Mac and HPC runs committed under `reproduction_results/`, summarised by scripts in `validation_summary/`.
- **Image-read:** values transcribed from the slide images, with up to ±0.01 reading error.
- **Not done:** stated as such.

Nothing in this report comes from an analysis that was not run. Slide 26 future work (timed datasets, Tempo, scRitmo, other cancers) was not attempted and is kept separate at the end.

---

## Executive summary

**Bulk TCGA (slides 4–9).**
- The slides were computed on **raw, unnormalised STAR counts**. With that recipe we reproduce slide 6 exactly (12/17 differentially expressed genes, all 15 visible effects, every printed q), the slide 7 and 8 normal matrices exactly, the slide 7 BRCA tumour matrix (all 1,111 tumours, mean absolute error 0.005) and the slide 9 normal PCA (34.5/21.9).
- We do **not** reproduce the slide 8 CRC tumour matrix (no sample set or recipe comes close) or the slide 9 tumour PCA (36.4/11.9 against 34.9/14.8).
- **What was wrong:** the raw-count recipe lets sequencing depth drive the correlations and the PCA. The general positive co-expression (mean ρ ≈ 0.28) and PC1 (|r| with depth 0.76–0.95) are mostly library size.
- **What holds up, more strongly than the slides show:** after depth normalisation on the full cohorts, normal breast and colon show the expected negative correlation between ARNTL and the PER/NR1D/DBP limb (−0.56 and −0.39). Tumours lose it (+0.08 and +0.10). A within-patient label-swap test gives p < 0.001 in both cancers. The tumour-minus-normal pattern of slide 7 survives normalisation (r = 0.90 with the printed delta, all 10 highlighted pairs keep their sign).
- **What bulk cannot show:** that this is clock disruption *in tumour cells*. Purity, cell mix and the unknown time of surgery can all change co-expression.

**Single cell (slides 10–25).**
- **The cohort cannot be recovered.** No Census release or dataset/disease/assay selection gives the printed cell counts; lactocytes and luminal progenitors are about 5% of their only source dataset. We use Census 2025-11-08 as a declared approximation, with about 3× the printed malignant cells.
- **One undocumented setting reproduces the headline number.** With the uniformity-loss weight calibrated to 0.15, malignant Kuiper V in core minibulk is 0.0960 against 0.0964 printed. Other populations agree only in rank, and our mean resultant length R is 3–17× the printed value in the core stages. Because the weight was chosen to match, this is method reproduction, not evidence for the biology.
- **The malignant–normal difference is not a clock signal.** In a 20-replicate gene-shuffle null that keeps dataset, donor, cell-type and depth composition but destroys gene–gene co-expression, the core-stage gap is not distinguishable from the null (p = 0.95 and 0.76). In expanded minibulk p = 0.048, but the null alone reproduces about 85% of the gap. Malignant and normal cells also come from disjoint studies.
- **The method partly creates what it measures.** The uniformity loss sets how uniform the phases are; the malignant–normal V contrast is ≈ 0 at weight 0, peaks near 0.1 and nearly vanishes at 1.
- **The statistics are wrong.** The printed Kuiper p-values use a Kolmogorov–Smirnov tail formula (lactocyte p = 0.218, not 0.030), n counts overlapping minibulks, and no malignant-versus-normal test is reported.
- **Internal inconsistencies.** Slide 22's density ranking reverses under slide 23's metric. Slide 18's histogram implies a much larger V than slide 23 reports, so the two probably come from different fits. Maximum density changes between machines with identical code (0.48 vs 0.56).
- **Slides 24–25 are circular and mostly not reproduced.** The genes plotted along phase are the genes that defined phase. The "bunched malignant peaks" pattern is not reproduced in the core stages, and the slide's own "functional" normal panel lacks the CLOCK–PER antiphase a working clock should show.

**Bottom line.** The bulk observation that tumours lose normal clock-gene co-expression is real and survives correction, with the stated bulk caveats. The single-cell conclusions on slide 26 (malignant cells show the strongest disruption; normal cells keep functional clocks in line with differentiation) are not supported: their key contrast is reproduced by composition alone, depends on an undocumented hyperparameter, rests on a hypothesis (uniform phase = functional clock) that is not validated, and is tested with incorrect statistics.

---

## Slides 4–5: cohorts and the 17-gene panel

**Claimed.** TCGA-BRCA 113 normal / 1,111 tumour; COAD 41/473; READ 10/166. A panel of "17 core circadian genes" (Anafi et al. 2017).

**Reproduced (executed, `bulk_raw_counts/outputs/full_cohort/summary.json`).**
- BRCA 1,111 primary tumours (1,095 patients) and 113 normals: **exact**.
- READ 166/10: **exact** (only 9 normals have a matching tumour).
- COAD 41 normals: exact. Tumours: **481**, not 473. The 8-sample gap is unexplained.

**Wrong or unsupported in the original.**
- Slide 5 says 17 genes but lists **18** (ARNTL, CLOCK, NPAS2, PER1–3, CRY1–2, NR1D1–2, RORA, RORB, CSNK1D, CSNK1E, TIMELESS, TIPIN, DBP, NFIL3).
- The bulk figures plot 17 without TIPIN. The single-cell legends plot 17 without ARNTL and with TIPIN. So "the 17 genes" is not one fixed set.
- BRCA tumours are 1,111 on slide 4 and 1,113 on slides 7–8. GDC returns 1,111.
- TIPIN is a TIMELESS replication partner, and CSNK1D/E are kinases whose mRNA is not expected to oscillate. They are fair "clock-associated" genes but should not be read as rhythmic outputs.

**Holds up.** The BRCA and READ cohort sizes, and the core of the panel.

**Assumed.** Every bulk test was run on both the 17-gene (no TIPIN) and 18-gene panels.

**Possible problems in ours.** GDC was queried on 2026-12-09; a later or earlier data release could explain the COAD count.

**Unresolved.** The 473 COAD tumours. *Settled by:* the authors' TCGA sample barcode list and GDC data release.

## Slide 6: differential expression (12/17)

**Claimed.** 12 of 17 clock genes are differentially expressed between paired BRCA tumour and normal tissue.

**Reproduced: exactly** (executed, `bulk_raw_counts/outputs/slide6_*.tsv`).
- Recipe: paired tumour − normal on log2(raw STAR count + 1), BH over the panel.
- All 15 visible mean differences within ±0.005; every printed q and significance category; 12/17 by both Wilcoxon and paired t.
- This needs one particular tumour aliquot for each of four patients with several aliquots (1 of 36 combinations).

**Wrong or unsupported in the original.**
- The expression unit, test and aliquot rule are not stated.
- Raw counts are not depth-normalised. In a paired design this only adds a per-pair offset, so the error is small here.
- Two of the 12 significant genes (CRY2, NFIL3) have no panel in the figure: 15 plots are shown for 12/17.
- The title implies circadian change. TCGA has no time of collection, so a lower mean can come from a different sampling time, a damped rhythm or a different cell mix (normal breast is adipose- and stroma-rich).

**Holds up.** Differential expression is robust: 12–14 genes are significant after size-factor normalisation and 10–12 with TPM. The large effects keep their direction under every recipe (PER1/2/3, NR1D1/2, RORA, NFIL3, CRY2 down; TIMELESS up).

**Assumed.** Raw counts and the aliquot combination were *inferred* because they are the only ones that match. No simple rule (first or last barcode) selects that aliquot set.

**Possible problems in ours.** Choosing aliquots by matching the slide is fitting to the target. It is fine for method identification but it is not evidence that the authors used that rule.

**Unresolved.** *Settled by:* the authors' aliquot list.

## Slides 7–8: co-expression lost in cancer

**Claimed.** Clock-gene co-expression in tumours differs from normal tissue (BRCA slide 7; BRCA and CRC slide 8), indicating circadian disruption.

**Reproduced** (executed, `bulk_raw_counts/outputs/` and `full_cohort/`).
- Slide 7 normal matrix: **exactly** (Pearson on log2(count + 1), 136/136 pairs, MAE 0.002).
- Slide 8 BRCA normal matrix: **exactly** (Spearman on raw counts, MAE 0.003).
- Slide 7 BRCA tumour matrix: **reproduced** on all 1,111 tumour samples (MAE 0.0047, max error 0.02, r = 1.000). One tumour per patient fits worse (MAE 0.018), so the slide used every aliquot.
- Slide 8 CRC tumour matrix: **not reproduced.** Paired tumours (n = 50), all 647 tumours, COAD or READ alone, and the 51 normals all fail: MAE 0.18–0.37 and r 0.34–0.60 under Spearman, Pearson and Kendall (`crc_slide8.tsv`; COAD/READ-alone results in the working report). The printed mean off-diagonal is 0.26, against about 0.6 for TCGA CRC tumours under the same recipe.

**Wrong or unsupported in the original.**
- Slides 7 and 8 use **different correlation methods** for the same normals, and slide 7 does not say which.
- **The level of correlation is a depth artefact.** Under the slide recipe every gene correlates with library size (r ≈ 0.44–0.75), so all genes look co-expressed. After size-factor normalisation the mean off-diagonal ρ falls from 0.28 to 0.01 (BRCA normal) and 0.06 (BRCA tumour), and from 0.61 to 0.05 in CRC tumours (`full_cohort_depth/depth_and_antiphase.tsv`).
- No statistical test of "co-expression changes" is given.
- The CRC "51 per group" cannot be fully paired: only 50 CRC patients have both samples.

**Holds up, better than the slides show** (executed, validation not reproduction, `full_cohort_depth/`).
- In a working clock the ARNTL limb peaks opposite the PER/NR1D/DBP limb, so across people sampled at different times the two should be **negatively** correlated (the basis of Shilts et al. 2018).
- Mean Spearman of ARNTL with NR1D1, NR1D2, DBP and PER3 after size-factor normalisation (95% patient bootstrap):

  | Cohort | Normal | Tumour (one per patient) |
  |---|---|---|
  | BRCA | −0.56 (−0.67 to −0.46), n = 113 | +0.08 (0.04 to 0.13), n = 1,095 |
  | CRC | −0.39 (−0.56 to −0.19), n = 51 | +0.10 (0.06 to 0.16), n = 624 |

- Within-patient label-swap test (5,000 swaps; 113 BRCA and 50 CRC patients): antiphase change +0.66 (BRCA) and +0.49 (CRC), whole-matrix distance 3.40 vs null 1.50 and 3.86 vs 2.32, all p ≤ 0.0004 under all three recipes (`paired_label_swap_test.tsv`).
- The slide 7 tumour-minus-normal pattern survives normalisation: r = 0.90 (size factor) and 0.95 (CPM) with the printed delta, and all 10 highlighted pairs keep their sign (`slide7_delta_by_recipe.tsv`).

**Assumed.** DESeq2-style size factors on all protein-coding genes; CRC = COAD + READ pooled; the four negative-limb genes for the antiphase score.

**Possible problems in ours.**
- Slide matrices were transcribed from images (±0.01).
- The antiphase score uses four genes we chose from the known clock architecture; it was not pre-registered before seeing the data, although CPM and the whole-matrix distance agree.
- The library sizes for normalisation came from the Mac's GDC cache; they were checked against 232 locally recomputed samples (identical).

**Unresolved.**
- Whether the loss of antiphase reflects tumour-cell clocks or tumour purity, stromal and immune mix, or a different time-of-day distribution of surgery. *Settled by:* purity-adjusted or deconvolved analysis (independent validation), and timed tumour biopsies.
- The CRC tumour matrix. *Settled by:* the authors' CRC sample list and recipe.

## Slide 9: PCA "agrees with possible circadian disruption"

**Claimed.** PCA of the clock genes differs between normal (PC1/PC2 34.5/21.9) and tumour (34.9/14.8).

**Reproduced.**
- Normal: **exactly** (standardised PCA on log2 counts, 34.46/21.91).
- Tumour: **not reproduced**, even on all 1,111 tumours (36.4/11.9). Centred unscaled PCA gives 34.2/15.1, but that recipe does not reproduce the normal panel, so no single recipe fits both.

**Wrong or unsupported in the original.**
- PC1 is mostly sequencing depth: |r(PC1, depth)| = 0.76 in BRCA normals and tumours and 0.95 in CRC tumours under the slide recipe.
- PCA shape cannot identify a clock state, and no test is given.

**Holds up.** After depth normalisation, tumour PC1 explains less variance than normal PC1 (BRCA 21.4% vs 30.3%; CRC 22.6% vs 32.7%). This agrees with weaker shared clock-gene structure in tumours, but it is descriptive.

**Unresolved.** The tumour PCA recipe. *Settled by:* the authors' tumour PCA code or sample list.

---

## Slide 10: the single-cell hypothesis

**Claimed.** Pooling cells from many donors sampled at different times spreads phases over the cycle. A uniform phase distribution means a functional clock; phase clustering means a disrupted clock. Linear methods such as PCA are unsuitable.

**Wrong or unsupported in the original** (reasoning, not a computation).
- With synchronised clocks, the pooled phase distribution equals the distribution of **collection times**. Surgical and biopsy samples are taken mostly in working hours, so even perfectly functional clocks would give clustered phases.
- Disruption does not predict clustering. Desynchronised cells spread their phases (more uniform). A damped, low-amplitude clock has no well-defined phase.
- "Uniform vs clustered" therefore mixes up synchronisation, sampling schedule, amplitude and phase coverage.
- "Linear approaches not suitable" is overstated: the CYCLOPS encoder is itself linear before the projection onto the circle.

**Holds up.** Single cells avoid the bulk cell-mixture problem in principle.

**Unresolved.** The hypothesis has not been validated by anyone. *Settled by:* datasets with known collection times (slide 26 future work) and donors with known clock state.

## Slide 11: candidate datasets

**Claimed.** A survey of public breast and colorectal single-cell datasets (GEO).

**Reproduced / assessed.** Not analysed. The later slides use CELLxGENE Census, and the slides do not say whether or how these GEO datasets map onto the Census cohort.

## Slides 12–16: CYCLOPS, the uniformity loss and dataset selection

**Claimed.** A CYCLOPS-style circular autoencoder collapses on sparse single-cell data; a Wang & Isola uniformity loss prevents the collapse. Slides 13–16 show phase distributions for six Census populations with N = 34,284 (luminal secretory), 24,923 (hormone-sensing), 763 (lactocyte), 678 (progenitor), 14,493 (basal-myoepithelial) and 134,563 (malignant).

**Reproduced.**
- Model: a CYCLOPS-like autoencoder with the uniformity loss is implemented (`census_cyclops/model.py`). It is not the original Julia CYCLOPS code.
- **Collapse without the loss: confirmed** (recorded). At weight 0, malignant core single-cell V is 0.56; the loss removes the collapse.
- **Cohort: not reproduced and not recoverable** (executed audit, `validation_summary/outputs/cohort_vs_slides_13_16.tsv`, `census_strata_search.tsv`). Our 2025-11-08 counts are 3–23× the printed ones (malignant 401,487 vs 134,563). Earlier releases lack the needed labels; 2025-01-30 has only 91,504 malignant cells. No whole dataset × disease × assay selection gives all six counts. Lactocytes and progenitors are 4.8% and 4.9% of their single source dataset, which points to undisclosed subsampling or cell-level QC.

**Wrong or unsupported in the original.**
- **The loss imposes the quantity later interpreted** (recorded, `uniformity_weight_contrast.tsv`). In the core stages the malignant-minus-normal V contrast is about −0.02 at weight 0, +0.07 at 0.1 and +0.02–0.03 at 1. The headline contrast is therefore a function of an undocumented hyperparameter.
- Weight, temperature, optimiser, epochs, restarts, scaling, Census release and filters are all unstated.
- **Cancer status is confounded with study** (recorded, `cohort_audit.json`): normal cells come from 8 datasets and malignant cells from 6 other datasets, with no dataset in common. No within-study comparison is possible.
- Lactocyte and progenitor counts change between slide 15 (763/678) and slide 23 (734/670) without explanation.

**Holds up.** The engineering point: the uniformity loss does prevent single-angle collapse.

**Assumed.** Census 2025-11-08, primary data, 10x UMI assays, healthy-normal vs malignant labels; weight 0.1 and temperature 2 by default (0.15/0.2 after calibration); Adam, 200 epochs, 3 restarts.

**Possible problems in ours.**
- Our cohort is larger and from different filters, so every single-cell number compares different cells.
- Phases are not stable across seeds at weight 0.1 (agreement 0.36–0.59 after the best rotation/reflection).

**Unresolved.** *Settled by:* the authors' Census release and cell ID list (or filters), and their model code and hyperparameters.

## Slides 17–19: KNN minibulk aggregation (k = 50, Nk = 10,000)

**Claimed.** Replacing each cell by the mean of its 50 cosine nearest neighbours in clock-gene space reduces sparsity and enables phase inference.

**Reproduced.** Implemented and run as cosine KNN on the clock genes, k = 50, self included, Nk read as 10,000 anchor cells per population.

**Wrong or unsupported in the original.**
- The 10,000 minibulks overlap heavily, so they are not 10,000 independent observations. Slide 23's n = 10,000 inherits this.
- Neighbours are chosen in the same gene space that defines phase, so smoothing reinforces whatever structure drove the selection.
- Neighbours are pooled across donors and datasets, so a minibulk can mix donors sampled at different times.
- Whether minibulk preserves real circadian order is untested; the slides list this as future work (slide 26).

**Gene-shuffle diagnostic** (recorded, `null_gene_permutation.tsv`, plus three CPU replicates in project files `single_cell_partial/null_replicates/`). Permuting each gene within dataset × donor × cell type × depth quartile leaves malignant V nearly unchanged (core minibulk observed 0.167, shuffles 0.13–0.17). The calibrated 20-replicate version is under slides 22–23.

**Holds up.** The pipeline runs at atlas scale.

**Assumed.** Nk = anchors; population-wide neighbour scope; mean of log-normalised expression.

**Possible problems in ours.** Our reading of Nk and of the neighbour scope may differ from the authors'. Phase tracks the number of detected genes (R² up to 0.34 in expanded minibulk, `phase_vs_technical_R2.tsv`), so part of the circle is technical in our fits; we cannot tell whether this also holds in theirs.

**Unresolved.** *Settled by:* the authors' aggregation code; a timed dataset to test whether minibulk keeps true order.

## Slides 20–21: expansion to 50 genes

**Claimed.** 50 genes ("core plus some optimised on mammalian normal function") improve resolution.

**Reproduced: not possible as specified.** Only 40 names are visible in the slide 21 legends and no list or criterion is given. We used the 38 visible genes present in every Census source (ARNTL, CIART and NOCT are missing from some).

**Wrong or unsupported in the original.**
- The 50-gene list is unpublished.
- Choosing genes by optimisation and then evaluating on the same data risks circularity.
- ARNTL is absent from the expanded legends.
- **What the improvement means is unclear** (recorded, `population_contrasts.tsv`, one seed). Malignant-minus-normal V is 0.10 with core genes for both graph and model, 0.38 with core graph and expanded model, 0.23 with expanded graph and core model, and 0.33 with both expanded. The effect depends on which step gets the extra genes; that does not show the extra genes carry circadian information.

**Possible problems in ours.** 38 genes, not 50; one seed for the factorial.

**Unresolved.** *Settled by:* the 50-gene list and its selection rule.

## Slide 22: maximum-density gradient

**Claimed.** Max phase density gives a gradient: malignant 0.58 ("arrested"), basal 0.36 and basal-myoepithelial 0.35 ("partial"), hormone-sensing 0.28, luminal epithelial 0.23 and secretory 0.28 ("functional").

**Reproduced.**
- At our default weight 0.1: **no** (rank agreement ρ = 0.32–0.52; basal-myoepithelial, not malignant, has the highest density in both core stages).
- At the calibrated weight: **approximately in core minibulk only** (ρ = 0.84; malignant 0.54 vs 0.58, basal 0.37 vs 0.36, basal-myoepithelial 0.46 vs 0.35). Core single-cell ρ = 0.67; expanded minibulk ρ = 0.12 (`calibrated_slides22_23_agreement.tsv`).

**Wrong or unsupported in the original.**
- The estimator (bins, origin, bandwidth) is unstated, and max density depends on bin width and sample size.
- The table disagrees with the slide's own histograms by a few hundredths (image-read slide 21: malignant 0.572 and luminal 0.249 vs 0.58 and 0.23 in the table).
- The "gradient" reverses under slide 23's metric: luminal epithelial is last by density but second by V; basal is second by density but last by V.
- Clock-status labels come from one number with no uncertainty and no timing data.
- **Max density is not reproducible across machines.** The same code, configuration, cohort and seed gave malignant core-minibulk density 0.478 on the Mac and 0.559 on a Linux rerun, while V moved only 0.167 → 0.166 (project files `single_cell_partial/README.md`). Two-decimal rankings cannot rest on this metric.
- Max density barely tracks the uniformity weight (0.48–0.55 from 0.1 to 1.0 while V halves), so slides 22 and 23 measure different things.

**Holds up.** Malignant cells have high max density in most of our fits.

**Assumed.** 36 bins plus a von Mises KDE (κ = 8) as a sensitivity.

**Unresolved.** *Settled by:* the authors' phase vectors and density code.

## Slide 23: Kuiper deviation from uniformity

**Claimed.** Malignant cells deviate most from a uniform phase distribution (V = 0.0964, R = 0.0086, n = 10,000), more than every normal population (pooled normal V = 0.0474); all are significant.

**Reproduced** (recorded HPC runs; `calibrated_slides22_23_by_population.tsv`).

| Stage (weight) | Malignant V (printed 0.0964) | Pooled normal V (0.0474) | Malignant rank of 10 | V rank ρ | R rank ρ |
|---|---|---|---|---|---|
| Core single-cell (0.15) | 0.087 | 0.052 | 1 | 0.61 | 0.95 |
| Core minibulk (0.15) | **0.096** | 0.058 | 2 (basal-myoepithelial 0.104) | 0.52 | 0.85 |
| Expanded minibulk (0.2) | 0.116 | 0.037 | 1 | 0.65 | 0.49 |

- Malignant V matches **approximately in value** only after tuning the weight to the slide (pre-registered rule over 144 fits). Other populations match in **rank only**.
- **R is not reproduced at any weight.** Our R is 3–13× the printed values in core single-cell and 4–17× in core minibulk. Two candidate explanations (another temperature; hours read as radians) were checked and do not fit.

**Wrong or unsupported in the original.**
1. **Wrong p-value formula** (executed, `reproduction_specification/SLIDE23_FORMULA_CHECK.md`). All ten printed p-values equal `2·exp(−2λ²)`, the leading Kolmogorov–Smirnov term, not the Kuiper tail. Correct finite-n values: lactocyte 0.218 (Monte Carlo 0.218) instead of 0.030; luminal progenitor 0.678 instead of 0.178. Those two lose significance.
2. **n is not a sample size.** It counts overlapping minibulks (capped at 10,000), and the angles are fitted, regularised, smoothed and clustered within donors. Even correct p-values are not valid inference. The relevant unit is the donor.
3. **No malignant-vs-normal test.** Each population is only tested against uniform.
4. **High V with R near zero** means a broad or multimodal distribution, not "accumulation at one phase". The arrows are scaled to V, which overstates coherence. R is not defined.
5. **Internal inconsistency** (image-read). Slide 18's malignant core-minibulk histogram has one bin at density ≈ 2 and little mass elsewhere in the first quadrant, which by itself implies V of roughly 0.2 or more, against 0.096 on slide 23. Slides 18 and 23 probably come from different fits or subsamples. This is an inference from the image.

**The decisive control** (recorded, `calibrated_null_20.tsv`; 20 gene-shuffle replicates at the calibrated weights, graph and model refitted each time):

| Stage | Observed malignant − normal V gap | Null gap mean (range) | p |
|---|---|---|---|
| Core single-cell | 0.035 | 0.045 (0.032–0.053) | 0.95 |
| Core minibulk | 0.038 | 0.043 (0.006–0.070) | 0.76 |
| Expanded minibulk | 0.080 | 0.068 (0.054–0.077) | 0.048 |

- In both core stages shuffled data give the same or a larger gap. Malignant V alone is also inside its null (p = 0.14 and 0.62). Max density behaves the same (p = 0.43–0.90).
- In expanded minibulk the observed gap exceeds all 20 shuffles, but by only 0.012; the null reproduces about 85% of it. With 9 stage × metric tests, one p = 0.048 (the smallest possible with 20 replicates) is weak evidence.
- Other recorded controls (expanded minibulk, weight 0.1): fitting malignant and normal in one common model shrinks the V contrast from 0.37 to 0.07; equal donor weighting gives 0.045 with an exploratory 20-refit interval of −0.023 to 0.169, which includes zero; the max-density contrast reverses sign (`fitting_scope.tsv`, `donor_refit_summary.tsv`).

**Holds up.** Malignant cells have the largest or second-largest V in every stage, and malignant V stays above pooled normal at every weight. But that ordering survives destroying gene–gene co-expression, so it is not evidence of clock disruption.

**Possible problems in ours.**
- The weight was tuned to the slide; agreement is method reproduction only.
- The sweep and calibrated runs used an HPC GPU backend; code hashes differ from `main` only by the backend wrapper, and weight-0.1 values match earlier CPU-era HPC values.
- **What the null does and does not remove.** It keeps each gene's distribution within dataset × donor × cell type × depth. Donor-level differences in clock-gene levels, which could include real time-of-day differences between donors, are therefore preserved alongside batch and study effects. The null shows the gap does not need coordinated cell-to-cell clock-gene expression; on its own it cannot say whether the remaining donor-level signal is batch or biology. Combined with the complete study confound, the gap cannot be attributed to a clock.
- 20 replicates give a minimum p of 0.048.

**Unresolved.** *Settled by:* the authors' phase vectors, R definition and model settings; a breast cohort with malignant and normal cells from the same study and donors (independent validation).

## Slide 24: expression along inferred phase

**Claimed.** Row-normalised heatmaps of clock genes along phase differ between malignant, basal and luminal cells; an expected-order schematic shows ARNTL/NPAS2 opposite PER/CRY/NR1D/DBP.

**Reproduced.** Heatmaps and trajectories exist for every calibrated fit (`reproduction_results/calibrated_20261209/`). The slide heatmaps have no numeric scale beyond 0–1 per row, so they were compared only visually, not numerically.

**Wrong or unsupported in the original.**
- **Circular:** the genes shown are the genes that defined the phase, so smooth waves along that phase are expected by construction.
- Row min–max normalisation removes amplitude and level, so between-population differences in rhythm strength cannot be read from the colours.
- The phase origin and direction are arbitrary, so a mirror-image order must count as a match.

**Holds up** (recorded held-out test). Genes withheld from both graph and model, with donors held out, are predicted from phase with positive R² in 56/63 folds (mean 0.12). Phase carries generalisable co-expression information. That is not the same as circadian time.

**Unresolved.** *Settled by:* the same heatmaps for genes not used in fitting, on timed data.

## Slide 25: single-gene peak analysis

**Claimed.** Peak windows for 21 genes: malignant peaks bunched together, normal peaks spread in a clock-like order.

**Reproduced: mostly not** (executed, `slide25_window_comparison.tsv`; fitted peaks aligned to the image-read slide windows by the best rotation and reflection, against a gene-label permutation null with the same alignment).

| Stage | Population | Mean peak error (h) | Null (h) | p | Peak spread R, ours vs slide |
|---|---|---|---|---|---|
| Core single-cell | malignant | 4.0 | 4.7 | 0.016 | 0.22 vs 0.84 |
| Core single-cell | pooled normal | 3.7 | 4.2 | 0.14 | 0.44 vs 0.58 |
| Core minibulk | malignant | 4.9 | 5.0 | 0.35 | 0.13 vs 0.84 |
| Core minibulk | pooled normal | 4.3 | 4.6 | 0.27 | 0.28 vs 0.58 |
| Expanded minibulk | malignant | 2.4 | 3.3 | 0.001 | 0.59 vs 0.84 |
| Expanded minibulk | pooled normal | 3.2 | 4.0 | 0.022 | 0.53 vs 0.58 |

- Gene order is partly reproduced in expanded minibulk only.
- The bunched-malignant / spread-normal pattern is reversed in both core stages and much weaker in expanded minibulk.

**Wrong or unsupported in the original.**
- **The "functional" normal panel lacks the defining antiphase.** In a working clock the CLOCK/NPAS2/NFIL3/CRY1 (RORE) arm peaks about 8–12 h from the PER/NR1D/DBP/TEF (E-box) arm. On slide 25 the arms are 2.1 h apart in normal cells (0.2 h in malignant). Our fits give 1.3–6.1 h. Neither shows a clear functional clock.
- Threshold, smoothing and phase origin are unstated. Phases from separately fitted populations share no origin, so peak shifts between malignant and normal are not interpretable.
- Same circularity as slide 24.

**Possible problems in ours.** Slide windows were image-read; we used a 0.75 row-normalised threshold; six comparisons were made.

**Unresolved.** *Settled by:* the authors' window definition and phase vectors; timed data with known peak times.

---

## Slide 26 conclusions, assessed

| Conclusion on slide 26 | Verdict |
|---|---|
| "Census data and KNN minibulk aggregation before CYCLOPS enables circadian phase inference at Atlas scale" | **Partly.** The pipeline runs at atlas scale. Whether the angle is *circadian* phase is untested: no timed data, unstable across seeds, part technical, and the key contrast survives destroying co-expression. |
| "Malignant breast cells show the strongest circadian clock disruption across all cell types" | **Not supported.** Malignant cells have the largest V, but the gap matches a composition-only null in the core stages, is set by an undocumented weight, and is confounded with study. V is not a disruption measure. |
| "Normal mammary epithelial cells suggest maintenance of functional clocks, in consistency with differentiation hierarchy" | **Not supported.** The subtype order reverses between slides 22 and 23, "uniform phase = functional clock" is unvalidated, and the slide's own normal peaks lack clock antiphase. |

**Slide 26 future work** (validation on timed datasets such as GTEx and time-stamped biopsies; benchmarking against Tempo and scRitmo; other cancers and cell types) was **not done** here. These are exactly the experiments needed to test the single-cell claims, and they are outside this reproduction.

---

## What we did differently, and what we assumed

| Area | Slides | Ours | Why |
|---|---|---|---|
| Bulk unit | unstated | log2(raw count + 1), identified by exact match; size factors and CPM for validation | Only raw counts reproduce the numbers |
| Bulk aliquots | unstated | one of 36 combinations, chosen because it matches | No documented rule |
| CRC | "51 per group" | COAD + READ pooled; several sample definitions tested | Sample list absent |
| Census cohort | unstated | 2025-11-08, primary, 10x UMI | Original unrecoverable |
| Core gene panel | 17 (18 listed) | 17 plotted names, no ARNTL | ARNTL absent from some Census sources |
| Expanded panel | 50 | 38 | Only 40 names visible |
| Model | CYCLOPS + uniformity loss | CYCLOPS-like linear-circular autoencoder; weight 0.1 default, 0.15/0.2 calibrated; t = 2; Adam; 200 epochs; 3 restarts | Settings unstated |
| Minibulk | k = 50, Nk = 10,000 | cosine KNN, self included, Nk = anchors, population-wide | Nk and scope undefined |
| Density | unstated | 36 bins; von Mises κ = 8 sensitivity | Estimator unstated |
| Kuiper p | KS formula | finite-n Kuiper (Stephens) plus Monte Carlo | Printed formula is wrong |
| R | undefined | mean resultant length | Standard definition |

## Known weaknesses of our own work

- The single-cell cohort is not the authors'. Every single-cell number compares different cells; only patterns and ranks are comparable, plus one calibrated value.
- The uniformity weight was tuned to match slide 23. That supports method identification only.
- Our model is CYCLOPS-like, not the original code, and is unstable across seeds at weight 0.1.
- Max density differs between platforms for identical inputs; we treat it as unreliable, which applies to our numbers too.
- Nulls are modest: 20 replicates (minimum p 0.048); six earlier shuffles; one seed for the gene-panel factorial; exploratory donor intervals from 20 refits.
- The gene-shuffle null preserves donor-level means, so it cannot separate batch from real between-donor clock differences.
- Slide values (matrices, bars, windows, slide 18 histogram) were read from images with up to ±0.01 error.
- The antiphase score genes were chosen from clock biology, not pre-registered.
- No timed single-cell data were analysed, so nothing here shows that any inferred phase is circadian time.

## What would settle the open questions

| Open question | Data or experiment needed | Who |
|---|---|---|
| Exact single-cell cohort (slides 13–23) | Census release and the list of cell IDs, or the full filter and QC code | Authors |
| Model behaviour (slides 12, 22–23) | Code and hyperparameters: uniformity weight and temperature, optimiser, epochs, restarts, input scaling | Authors |
| R and density on slides 22–23 | Per-cell or per-minibulk phase vectors, and the R and density code | Authors |
| Slide 18 vs 23 mismatch | Which fit and subsample each slide came from | Authors |
| 50-gene panel (slides 20–21) | Gene list and selection rule | Authors |
| Slide 25 windows | Threshold, smoothing and phase-origin definitions | Authors |
| CRC matrix (slide 8), tumour PCA (slide 9), COAD 473 | TCGA barcode lists and code | Authors |
| Is the inferred phase circadian? | Fit on datasets with known collection time; test whether order is recovered on held-out genes | Slide 26 future work |
| Is malignant–normal a clock difference or study? | Breast dataset with malignant and normal cells from the same study and donors; donor-level inference | Independent validation |
| Bulk antiphase loss: tumour clocks or cell mix? | Purity-adjusted or deconvolved co-expression; timed biopsies | Independent validation |

## References

- Anafi RC et al. CYCLOPS reveals human transcriptional rhythms in health and disease. *PNAS* 2017;114:5312. https://doi.org/10.1073/pnas.1619320114
- Wang T, Isola P. Understanding contrastive representation learning through alignment and uniformity on the hypersphere. *ICML* 2020.
- Shilts J, Chen G, Hughey JJ. Evidence for widespread dysregulation of circadian clock progression in human cancer. *PeerJ* 2018;6:e4327.
- Stephens MA. Use of the Kolmogorov–Smirnov, Cramér–von Mises and related statistics without extensive tables. *JRSS B* 1970;32:115–122 (Kuiper finite-n correction, as in Astropy `kuiper_false_positive_probability`).
- CZ CELLxGENE Census, release 2025-11-08. https://chanzuckerberg.github.io/cellxgene-census/
