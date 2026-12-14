# Final experiment: does the breast tumour clock follow the patient's time? (TCGA-BRCA pairs)

**Status (2026-12-14): design, stop rule and code written and committed before any expression value of these
pairs was read for this test.** This is the one final experiment allowed by the project stop rule agreed on
2026-12-14 (thread "Decide whether to continue or stop"): method development is closed, this test runs once,
and the write-up follows whatever it shows. Do not edit the rule after the first run. Only crash fixes are
allowed; no second reference, rerun or new dataset because a result disappoints.

## Question

The slides claim that malignant breast cells have a disrupted clock. Their single-cell contrast turned out to
be composition (gene permutation p = 0.76–0.95), and their bulk evidence is co-expression (slides 7–8). The
project's best phase readout, rhythms fixed from an independent timed reference, beat the slides model on timed
liver and blood and dropped to 5–10% of wild type in clock knockouts. It has never been applied to human cancer.

TCGA records no collection time. But each patient's tumour and adjacent-normal samples were removed in the same
operation, so both tissues share one clock time. **If the tumour clock is intact and still coupled to the body,
its phase should move with the adjacent normal's phase across patients. If it is disrupted, it should not.**
That pairing is the only timing information TCGA offers, and this test uses it.

## Data

* **Pairs.** TCGA-BRCA, 113 patients with a primary tumour and a solid-tissue-normal sample, the default pairing
  in `slides_reproduction/reproduction_results/bulk/panel17_without_TIPIN/paired_samples.tsv` (columns
  `tumor_barcode`, `normal_barcode`). Not the slide-fitted aliquot scenario 29.
* **Counts.** The 232 committed GDC STAR files (`slides_reproduction/data/GDCdata/`, GENCODE v36, `unstranded`),
  matched to barcodes by TPM as in `slides_reproduction/bulk_raw_counts/raw_count_check.py`.
* **Expression.** ln(count / size factor + 1). Size factors: DESeq-style median of ratios on protein-coding genes
  detected in all 226 analysed samples.
* **Prior exposure.** The clock genes of these same pairs were analysed in the reproduction (slide 6 DE, slide
  7–8 co-expression, slide 9 PCA). Known before this run: in tumours, ARNTL loses its negative correlation with
  NR1D1/NR1D2/DBP/PER3 (−0.56 in normals, +0.08 in tumours after depth normalisation). The coupling, reference
  fit and slides-model phases below have not been computed on these data.

## Reference (fixed before the run)

* **Primary:** human epidermis clock rhythms, `extensions/human_transfer/results/human_timed_v2/clock_reference_by_tissue.tsv`
  (`tissue == epidermis`): per-gene cosinor `a_ln`, `b_ln` from GSE112660, 20 men biopsied at 4 clock times.
  16 genes: ARNTL, NPAS2, CLOCK, CRY1, CRY2, PER1, PER2, PER3, NR1D2, DBP, TEF, HLF, NFIL3, BHLHE40, BHLHE41, RORA.
  It is independent of TCGA, timed, human, epithelial, and the strongest human rhythms in this project
  (partial R² 0.28–0.71). No timed human breast reference exists.
* **Sensitivity (reported, not gating):** the dermis rows of the same table (weaker rhythms).
* A constant phase offset between skin and breast does not matter: every statistic below is relative between
  the two tissues of the same patient, or invariant to a rotation.
* A gene is dropped if its mean raw count is below 10 in either tissue (recorded).

## Readout: reference projection per sample

For tissue k (tumour or normal) and gene g, centre each gene on the tissue's 113-sample mean, x_gs = y_gs − ȳ_gk.
For each sample, fit by least squares across genes

    x_gs = c_s + u_s a_g + v_s b_g

and set z_s = u_s + i v_s, then subtract the tissue mean of z. Under the reference model
y_gs = m_gk + κ_k A_g cos(θ_s − φ_g − d_k), z_s = κ_k e^{−i d_k}(e^{iθ_s} − mean), so z is linear in the sample's
clock phase. It needs no collection time and no absolute phase, so it does not break when surgery times bunch in
the daytime (mechanism 4 of the extensions report breaks absolute phase under bunched times, not this). The
per-sample intercept c_s absorbs shifts common to all clock genes (depth, composition).

**Coupling.** Across patients i,

    r = Σ_i z_Ti conj(z_Ni) / sqrt(Σ_i |z_Ti|² Σ_i |z_Ni|²),

the complex correlation of tumour and normal projections. |r| (0 to 1) measures how strongly the tumour's clock
phase moves with the adjacent normal's. arg(r) in hours (× 12/π) is the tumour-minus-normal phase shift. If the
tumour clock is disrupted or flat, |r| is at the noise level.

Because absolute phase is not identifiable here, per-patient phase differences are not read, and the 2.6 h
tissue-to-tissue scatter from skin (named in the stop-rule doc) is not used as a threshold. The shift is reported
as arg(r) with its bootstrap CI.

**Reference fit per tissue.** F_k = (variance of the fitted u a_g + v b_g part) / (variance of x after removing
c_s), pooled over samples of tissue k. It is the share of clock-gene co-variation that follows the reference's
phase pattern.

**Reference-specific variance (secondary).** E_k = mean_s |z_s|² minus its median over shuffled references.
Ratio E_T / E_N is the tumour-to-normal amplitude of reference-shaped variation.

## Adjustment

The main coupling and fit statistics are computed twice: on the expression above (**unadjusted**), and after
regressing each clock gene, within tissue, on these covariates (**adjusted**):

* log protein-coding library size;
* composition scores, each the mean within-tissue z-score of ln expression of a fixed marker list:
  * stromal: COL1A1, COL1A2, COL3A1, DCN, LUM, PDGFRB, FAP, SPARC;
  * adipose: ADIPOQ, PLIN1, LEP, FABP4, CIDEA, LPL;
  * immune: PTPRC, CD3E, CD2, MS4A1, CD14, CD68, LYZ;
  * endothelial: PECAM1, VWF, CDH5;
  * epithelial: EPCAM, KRT8, KRT18, KRT19, CDH1;
* cell cycle: MKI67, TOP2A, CCNB1, CDK1, BUB1, AURKA, CENPF, TPX2.

No public purity table is used (no network step). The **non-malignant score** of a tumour is the mean of its
stromal, adipose, immune and endothelial scores: a proxy for low purity, not a purity estimate.

## Nulls and uncertainty (seed 20261214)

* **Pairing permutation** (9,999): tumour z's are reassigned to random patients; |r| recomputed. p_pair.
* **Shuffled reference** (1,000): each reference gene keeps its amplitude and gets a uniform random phase. The
  whole readout (projection, centring, adjustment, coupling, fit) is recomputed. p_ref = (1 + #null ≥ obs)/1001.
  This asks whether a result needs the clock's phase pattern or would come from any 16 genes that co-vary.
* **Patient bootstrap** (9,999): 95% CIs for |r|, arg(r), F_T/F_N and E_T/E_N.
* **Within-patient label swap** (999): tumour and normal labels are swapped in a random subset of patients; used
  for tumour–normal contrasts (F_T − F_N, log E_T/E_N, and the slides arm's concentration contrast).

## Slides arm

The frozen slides model (`cyclops_uniformity`, slides clock panel `blood_benchmark/methods.SLIDES_PANEL`,
features standardised over the 226 samples, `timed_objectives/objectives.FitConfig` defaults, seed 20261203),
fitted once on all 226 samples jointly, as the slides fitted all populations together. From its phases θ:

* the slides-style contrast: phase concentration R_T − R_N and the Kuiper V between tumour and normal phases,
  each against the within-patient label-swap null;
* its coupling: |Σ e^{iθ_Ti} e^{−iθ_Ni}| / n against the pairing permutation, the same question asked of the
  slides model.

## Stop rule (fixed before the run)

Primary analysis: epidermis reference, **adjusted**.

* **G, readable.** Normal breast follows the reference: F_N above the shuffled-reference null, p_ref ≤ 0.01.
  If G fails, the verdict is **UNREADABLE**: no clock can be read in normal breast with the available human
  reference. Stop and write up.
* **C, coupled.** |r| beats the pairing permutation (p_pair ≤ 0.01) and the shuffled reference (p_ref ≤ 0.05),
  in both the adjusted and unadjusted analyses.
  * C holds → **COUPLED**: the tumour clock moves with the patient's time as read in adjacent normal tissue,
    so it is not disrupted at the level bulk RNA can see. The purity split below says whether the coupling could
    come from non-malignant cells alone.
  * C fails with adjusted p_pair > 0.05 → **NOT COUPLED**: no detectable coupling. This cannot by itself
    separate a disrupted tumour clock from too little time spread between operations; the write-up says so.
  * Anything else → **UNRESOLVED**.
* **B, better than the slides model.** The readout is COUPLED and the slides model's coupling is not
  (slides p_pair > 0.01). If both are coupled, the two methods agree. If the readout is not COUPLED, it is not
  better on this question.

Reported, not gating:

* **Purity split.** |r| among tumours above and below the median non-malignant score, each with its own pairing
  permutation; difference with bootstrap CI. Coupling present only in the low-purity half would point to
  non-malignant cells as its source.
* F_T, F_T/F_N, E_T/E_N with CIs and label-swap p values; arg(r) in hours.
* The dermis-reference sensitivity run.
* The slides arm's concentration contrast and Kuiper V.

Whatever the verdict, the project stops after this run and the write-up begins.

## Synthetic check (before the real run)

`--source synthetic` simulates 113 pairs with surgery times uniform on 08:00–17:00 and the epidermis reference
rhythms, under three truths: coupled (κ_T = κ_N), damped (κ_T = 0.3 κ_N) and disrupted (tumour phase random).
It must run end to end; the coupled case should pass C and the disrupted case should not. The numbers say nothing
about breast.

## Running

```bash
python3 extensions/tcga_paired/tcga_paired.py --source synthetic --out /tmp/tcga_syn
python3 -m pytest -q extensions/tcga_paired/tests
python3 extensions/tcga_paired/tcga_paired.py --source tcga --out extensions/tcga_paired/results/tcga_v1
```

Outputs in `results/tcga_v1/`: `samples.tsv` (barcodes, size factors, scores), `projections.tsv` (z per sample),
`summary.tsv`, `null_*.tsv`, `decision.tsv`, `run_config.json` (command, git commit, SHA-256 of code, reference
and every input file, seed, package versions, verdict).
