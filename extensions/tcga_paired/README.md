# Final experiment: does the breast tumour clock follow the patient's time? (TCGA-BRCA pairs)

**Result (run `tcga_v1`, 2026-12-14): UNRESOLVED under the pre-set rule; criterion B (better than the slides) not
met.** The adjusted coupling passed and the unadjusted one missed the 0.01 bar (p 0.019). See
[results/RESULTS.md](results/RESULTS.md). The rule below is unchanged since the run.

**Status (2026-12-14): design, stop rule and code written and committed before any expression value of these
pairs was read for this test. The coupling test and the slides comparison were amended after the synthetic
check and before the real run; see [Amendments](#amendments-after-the-synthetic-check-before-the-real-run).** This is the one final experiment allowed by the project stop rule agreed on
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

**Coupling (amended).** For two readouts z_T and z_N across patients i, the complex correlation is

    r = Σ_i z_Ti conj(z_Ni) / sqrt(Σ_i |z_Ti|² Σ_i |z_Ni|²).

The primary statistic is the **split-gene coupling** r_split: the genes are halved at random (50 fixed splits,
seed 20261214); the tumour is read from one half and the normal from the other, in both directions; r_split is
the mean of the 100 complex correlations and |r_split| (0 to 1) measures how strongly the tumour's clock phase
moves with the adjacent normal's. No gene enters both readouts, so a per-gene offset shared by a patient's two
samples (germline eQTL, field effect) cannot create it; a shared clock time can. The shift
−arg(r_split) × 12/π is the tumour-minus-normal shift in hours (positive: tumour clock genes peak later). The
same-gene |r| (both tissues read from all genes) is reported as information only.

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

* **Pairing permutation** (9,999): tumour readouts are reassigned to random patients and |r_split| is
  recomputed with the same splits. p_pair.
* **Random gene sets (amended; specificity of the coupling)** (1,000): sets of 16 non-clock protein-coding
  genes expressed like the clock genes (mean count ≥ 10 in both tissues, mean ln expression inside the clock
  genes' range) are given the reference (a, b) in a random gene order and put through the same readout,
  adjustment and splits. p_genes = (1 + #sets with |r_split| ≥ observed)/1001. This asks whether the clock
  genes are coupled between a patient's two samples more than arbitrary genes are (shared patient factors).
* **Shuffled reference** (1,000; gate and fit only): each reference gene keeps its amplitude and gets a uniform
  random phase; projection, centring, adjustment and fit are recomputed. p_ref = (1 + #null ≥ obs)/1001.
* **Patient bootstrap** (9,999): 95% CIs for |r|, arg(r), F_T/F_N and E_T/E_N.
* **Within-patient label swap** (999): tumour and normal labels are swapped in a random subset of patients; used
  for tumour–normal contrasts (F_T − F_N, log E_T/E_N, and the slides arm's concentration contrast).

## Slides arm

The frozen slides model (`cyclops_uniformity`, slides clock panel `blood_benchmark/methods.SLIDES_PANEL`,
features standardised over the 226 samples, `timed_objectives/objectives.FitConfig` defaults, seed 20261203),
fitted once on all 226 samples jointly, as the slides fitted all populations together. From its phases θ:

* the slides-style contrast: phase concentration R_T − R_N and the Kuiper V between tumour and normal phases,
  each against the within-patient label-swap null;
* its coupling (amended): the centred complex correlation of e^{iθ_T} and e^{iθ_N}, the larger of the direct
  and the reflected pairing, against the pairing permutation. The raw paired resultant first named here gave
  p = 1.0 in the coupled synthetic truth.

In the synthetic check, the slides arm reports a tumour–normal difference (Kuiper V, p = 0.001) and a coupling
(p = 0.0001) in every truth, including the disrupted one: its joint fit separates the two tissues, and its
same-gene readout picks up shared per-gene offsets. Its TCGA output is reported, but it cannot discriminate on
this question.

## Stop rule (fixed before the run)

Primary analysis: epidermis reference, **adjusted**.

* **G, readable.** Normal breast follows the reference: F_N above the shuffled-reference null, p_ref ≤ 0.01.
  If G fails, the verdict is **UNREADABLE**: no clock can be read in normal breast with the available human
  reference. Stop and write up.
* **C, coupled (amended).** |r_split| beats the pairing permutation (p_pair ≤ 0.01) and the random gene sets
  (p_genes ≤ 0.05), in both the adjusted and unadjusted analyses.
  * C holds → **COUPLED**: the tumour clock moves with the patient's time as read in adjacent normal tissue,
    so it is not disrupted at the level bulk RNA can see. The purity split below says whether the coupling could
    come from non-malignant cells alone.
  * C fails with adjusted p_pair > 0.05 → **NOT COUPLED**: no detectable coupling. This cannot by itself
    separate a disrupted or damped tumour clock (κ_T = 0.3 κ_N was NOT COUPLED in the synthetic check) from
    too little time spread between operations; the write-up says so.
  * Anything else → **UNRESOLVED**.
* **B, better than the slides model (amended).** The slides arm cannot discriminate on this question (synthetic
  check above), so the readout is better on it only if it gives a controlled positive answer: **COUPLED**.
  NOT COUPLED is a partial answer (controlled, but not separable from too little time spread). UNREADABLE and
  UNRESOLVED are no answer.

Reported, not gating:

* **Purity split.** |r_split| among tumours above and below the median non-malignant score, each with its own
  pairing permutation; difference with bootstrap CI. Coupling present only in the low-purity half would point to
  non-malignant cells as its source.
* F_T, F_T/F_N, E_T/E_N with CIs and label-swap p values; the shift in hours; same-gene |r|.
* The dermis-reference sensitivity run.
* The slides arm's concentration contrast and Kuiper V.

Whatever the verdict, the project stops after this run and the write-up begins.

## Synthetic check (before the real run)

`--source synthetic` simulates 113 pairs with surgery times uniform on 08:00–17:00 and the epidermis reference
rhythms, under three truths: coupled (κ_T = κ_N), damped (κ_T = 0.3 κ_N) and disrupted (tumour phase random).
Every gene also carries a per-patient offset shared by both tissues (SD 0.3, like a germline eQTL) and a shared
generic patient factor. It must run end to end; the coupled case should pass C and the disrupted case should not.
The numbers say nothing about breast.

Result (`--quick`, 2026-12-14): coupled → COUPLED (|r_split| 0.22, p_pair 0.001, p_genes 0.010; random sets
median 0.04); damped → NOT COUPLED (0.06, p_pair 0.16); disrupted → NOT COUPLED (0.04, p_pair 0.59). Same-gene
|r| was 0.70 / 0.56 / 0.26, so it would have called the disrupted truth coupled. The gate passed in all three
(p_ref 0.005, the minimum with 200 quick draws).

## Amendments after the synthetic check (before the real run)

The first synthetic run, on the rule as first committed (2081bb9), exposed two flaws. Both were fixed before any
TCGA expression was analysed:

1. **The shuffled-reference control cannot test the coupling.** |r| is scale-free, so a shared rhythmic signal
   gives nearly the same |r| in any 2-D projection: in the coupled truth, p_ref was 0.37. The specificity
   control for the coupling is now random non-clock gene sets; shuffled references stay for the gate and fit.
2. **Same-gene coupling is confounded by shared per-gene offsets.** After adding eQTL-like offsets to the
   simulation, same-gene |r| was 0.26 in the disrupted truth. The primary statistic is now the split-gene
   coupling.

A cross-covariance share tried in between (the share of tumour–normal cross-covariance in the reference plane)
also failed the disrupted truth (p_ref ≤ 0.01), because noise cross-covariance inherits each tissue's own
reference-shaped variance. It was dropped. The slides arm's coupling statistic and criterion B were changed for
the reasons given under [Slides arm](#slides-arm).

## Running

```bash
python3 extensions/tcga_paired/tcga_paired.py --source synthetic --out /tmp/tcga_syn
python3 -m pytest -q extensions/tcga_paired/tests
python3 extensions/tcga_paired/tcga_paired.py --source tcga --out extensions/tcga_paired/results/tcga_v1
```

Outputs in `results/tcga_v1/`: `samples.tsv` (barcodes, size factors, scores), `projections.tsv` (z per sample),
`summary.tsv`, `null_*.tsv`, `decision.tsv`, `run_config.json` (command, git commit, SHA-256 of code, reference
and every input file, seed, package versions, verdict).
