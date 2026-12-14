# Why the current methods underperform, and which new methods work against those causes

**Status date:** 2026-12-11. Branch `claude/faithful-dcpr-penn` at `3daf9b3`.
**Nothing here has been run.** Every pilot below is a proposal (label **P** in the
[extensions report](EXTENSIONS_REPORT.md)). Statements about other methods come from their papers,
code pages or an independent benchmark, and each one is tied to its dataset and comparator. Where I
could not read a source, I say so.

**Short version.** The slides pipeline fails for reasons that come from *what it is asked to infer
without help*: spacing on 4 times, a phase axis among stronger batch and zonation axes, and phase
concentration under a loss that forbids it. Every gain so far came from adding gene-level prior
knowledge. The newer methods that work best in independent tests do this on purpose: they fix gene
rhythms from an independent timed reference, model raw counts per cell, and return a posterior per
cell. The top recommendation is a **reference-anchored single-cell count model** (scRitmo-style, with
Tempo as an off-the-shelf comparator) on GSE145197. Because the 10-mouse floor hides gains in
collection-time error, "improvement" is redefined as per-cell accuracy, calibrated uncertainty,
correct bunched-time spacing, and robustness to depth and zonation.

---

## 1. From failure mechanisms to requirements

The mechanisms are those in section 3 of the extensions report and the audit. Each one becomes a
requirement that a better method must meet, with a test that can show it does.

| # | Why the current methods fail | Requirement for a better method | How to check it |
|---|---|---|---|
| a | With 4 collection times, the cosine decoder (CYCLOPS reconstruction, PENN Eq. 4) has a family of zero-loss spacings. Only 26% of noise-free starts land within 0.5 h (synthetic, L). | **Spacing must come from outside the data**: fixed gene acrophases and amplitudes from a timed reference, a prior on them, or dynamics (velocity). An unsupervised circle fit cannot provide it. | Run on the ZT0+ZT6 subset: the gap should be about 6 h, not 12 h or 0 h. |
| b | Training moves toward batch, zonation and quality axes. Reference-free screens pick RPL/RPS and GLUL/OAT/CYP1A2. | **Nuisance axes must sit in the likelihood**, not be left for the latent circle to absorb: depth offset, zonation coordinate, mouse or donor effect. Feature genes must be selected without looking at the phase axis being scored. | Per-cell phase residual vs depth and zonation coordinate: \|ρ\| < 0.1. Ribosomal share of the gene set. |
| c | KNN minibulks mix cells and add spread. The uniformity loss forces even spread and hides bunching (true R 0.72 read as 0.23–0.27). | **Score single cells directly with a count likelihood**, with no pooling before inference. **No penalty on the phase distribution**: a uniform prior is fine, a penalty that forces uniformity is not. | Per-cell error. R on the half-cycle subset. |
| d | DCPR's network input is an exact sinusoid of its PCA rank, so training cannot add timing. | The method must be able to **move a sample away from its initial order** when the data say so. | Start from a scrambled order on synthetic data; error should return to the same value. |
| e | Cohort centring sets the mesor to the cohort mean and makes bunched times 12 h apart. | **Mesor and amplitude must be fixed per gene** (from the reference or training units), not re-estimated on the scored cohort. | Same half-cycle check as (a). |
| f | 10 mice with about 1.5 h per-mouse scatter put the floor at 1.26 h. Gaps under 0.5 h cannot be resolved. | **Improvement must be judged on endpoints the design can resolve**: per-cell accuracy, calibration, spacing, robustness, and later a transfer test on a design with more units or more times (muscle, 6 times). | See section 2. |
| g | Every gain came from prior gene knowledge (clock panel or Atger reference). | **Use the prior openly and keep validation independent of it**: one gene set for inference, a disjoint set (for example the 10-gene clock panel) only for checking. A gene set selected without time labels (knockout-validated rhythmic genes) is preferred over one selected with them. | Held-out clock genes should peak in the canonical order under the inferred phase. |

## 2. What "improvement over the slides" can mean on these data

The slides model (KNN minibulks + CYCLOPS on clock genes + uniformity loss) scores 3.13 h. The
Atger-anchored pseudobulk already sits at the floor (1.28 h). A new method cannot show a collection-time
gain over that on 10 mice. These endpoints can still separate methods:

| Endpoint | Why it is resolvable | Slides model now |
|---|---|---|
| **Per-cell circular error vs the mouse's ZT** | About 2,000 cells per mouse (19,663 hepatocytes in Droin et al.). Single-cell noise, not mouse scatter, dominates, so differences of tenths of an hour are visible across cells. Still report with mouse-level bootstrap. | Not computed. The slides model runs on minibulks. Score its encoder on single cells as the baseline. |
| **Calibration of per-cell uncertainty** | Simulate cells at the observed depth with known phases from the fitted model, and check that 50% and 90% intervals cover 50% and 90%. | No uncertainty at all. |
| **Bunched-time spacing** | ZT0+ZT6 subset: truth gap 6 h, R 0.72. | Gap 10.5–11.9 h, R 0.23–0.27. |
| **Desynchrony split into biological and technical** | Phase spread minus the spread expected from counting noise at the same depth (the scRitmo decomposition). This is the readout the slides' "clock disruption" claim needs. | Kuiper V of uniformity-regularised phases, which the reproduction showed is composition. |
| **Robustness** | Correlation of phase residual with depth, zonation coordinate and mouse; error on the `dominant` (unequal depth) scenario. | Two-cluster warp under KNN. |
| **Transfer** | A dataset with more units or 6 times (human muscle GSE108539) where spacing is identifiable. | Not tested. |

A cheap side note from the code: `cells.read_droin` caps each mouse at 500 cells
(`extensions/timed_objectives/cells.py:51`), so every liver run used 4,918 of about 19,600
hepatocytes. Per-cell work should lift the cap.

## 3. What the literature says (2021–2026)

### The strongest external evidence

**Independent bulk benchmark** (Purohit, Grant & Brooks, bioRxiv
[10.64898/2026.10.08.757747](https://www.biorxiv.org/content/10.64898/2026.10.08.757747v1.full), Oct 2026).
Ten unsupervised methods on 25 timed datasets (16 real, 9 simulated; the Methods give a different
count) plus two Diversity Outbred mouse sets, scored by aligned circular MAE.
- CHIRAL 1.80 h mean (95% CI 1.21–2.97) was the only method ahead of two clock-gene baselines
  (PCA of 12 clock genes 2.15 h, ARNTL/NR1D1 angle 2.20 h).
- Tempo, CYCLOPS and CYCLOPS 2.0: 2.49–2.80 h mean. By median, Tempo 1.69 h and CYCLOPS 1.91 h.
- **DCPR, PENN, PROTECT, COFE, Cyclum and reCAT: 3.91–4.86 h, against chance 5.08–5.23 h.** This is
  independent confirmation of what we found on liver (section 3 of the report).
- Seed sensitivity was high (0.27–0.49 h) for DCPR, Tempo, PENN, PROTECT and Cyclum, low for CHIRAL and CYCLOPS.
- CYCLOPS 2.0 degraded from 0.4 h to 2.6–2.7 h when N fell from 100 to 48 or 24 (simulation, one run each).
- ComBat-seq halved CYCLOPS error (4.00 → 2.02 h), left CHIRAL unchanged and worsened Tempo.
- Limits: bulk only, no single cells; the confidence intervals of the top six overlap; the
  sampling-design simulations varied windows, not the number of distinct times.

**Noise limit for single-cell phase** (PRECISE, bioRxiv
[10.1101/2024.06.30.601408](https://www.biorxiv.org/content/10.1101/2024.06.30.601408.full.pdf)).
SABER-FISH counts of 3–6 clock genes in NIH3T3 and MLG cell lines. With 3–4 genes, single-cell
phase is close to random. Averaging about 20 cells gives a median error of about 1 h, and about 130
cells gives 0.5 h. Simulations suggest about 50 oscillating genes are needed for over 90% single-cell
accuracy. Cell lines and smFISH only, not scRNA-seq. **Implication:** a 10-gene clock panel cannot
phase single hepatocytes; a 50–300 gene reference can. This matches our result that the top 100–300
Atger genes reached 0.78–0.87 h (`droin_expand_v1`).

### Candidates

| Method | Paper | Code | Inputs and supervision | Evidence behind the reported gain | Mechanisms addressed | GSE145197 single cells | Human skin / muscle (bulk arrays, RNA-seq) |
|---|---|---|---|---|---|---|---|
| **scRitmo** | Salati, Paychère, Hahaut, Gobet, Naef, bioRxiv [10.64898/2026.03.30.715278](https://www.biorxiv.org/content/10.64898/2026.03.30.715278v1) (Mar 2026) | [AndreaSalati/scRITMO](https://github.com/AndreaSalati/scRITMO): Python ≥3.11, PyTorch, MIT badge; `Scritmo.fit(adata, params_g)`, `phases_`, `phases_std_`, `desynchrony()`. Read from the README only. | NB counts, single-harmonic log mean with library size. Gene phase, amplitude and mesor **fixed from bulk multi-organ fits** ("Clock-Reference"), or an "Extended-Set" selected with external ZT, or a **70-gene knockout-validated set (no ZT labels)**. Uniform phase prior, grid posterior, MAP and circular SD per cell. | Lower MAE than Tempo on the Extended-Set across cell types (figure only, no numbers extracted). On Droin hepatocytes (about 2,000 UMI/cell) Clock-Reference phases **clustered in the low-count region**; the Extended-Set removed this and the KO set was comparable. σ_bio about 1.1–1.6 h in hepatocytes, fibroblasts and SMCs under LD. Comparators: Tempo only. | a, b (partly; no zonation term), c, d, e, g | **Yes.** Already run on Droin by the authors. CPU, minutes to an hour. | No: needs counts. Its harmonic GLM could be used on bulk, but that is our anchored model. |
| **Tempo** | Auerbach, FitzGerald, Li, *Nat Commun* 2022, [PMC9630322](https://pmc.ncbi.nlm.nih.gov/articles/PMC9630322) | [bauerbach95/tempo](https://github.com/bauerbach95/tempo) (link from the paper; repo not opened) | NB counts. Core clock acrophases with von Mises priors (Zhang bulk liver, 2 h 95% intervals, ARNTL reference). Variational inference alternating phase and de novo cycler discovery. Per-cell credible intervals, Bayes factor vs random phases. | Aorta SMC median error 1.88 h vs CYCLOPS 5.73 h. Ran on Droin hepatocytes (18,378 cells, median 1,965 UMI); claims better point estimates and calibrated uncertainty (Supp. Figs 21–22, not read). In the bulk benchmark above: 2.49–2.80 h mean. Authors: de novo cyclers did not help on real data; no technical covariates. | a (via priors), c, d, e, g | **Yes.** Under 1 h on a 32 GB desktop (paper). | No (counts). |
| **CHIRAL** | Talamanca, Gobet, Naef, *Science* 2023 (GTEx 24 h rhythms) | [naef-lab/CHIRAL](https://github.com/naef-lab/CHIRAL) ("Phase inference from unlabeled OMICS data"; language not shown on the page). A Python port (`pychiral`) appears to exist; not verified. | Unsupervised ordering of a bulk cohort from a gene set (clock genes), with covariate regression. Joint, transductive. | **Best in the independent benchmark** (1.80 h mean). Caveat from the same benchmark: in post-mortem data its covariate regression removed time signal. | a only when ≥6 times or continuous sampling; b via covariates | Not designed for sparse single cells. Could run on mouse pseudobulk but 10 units is too few. | **Yes.** Human muscle (10 donors × 6 times) and skin (79 biopsies per tissue). Small data, modest compute. |
| **CYCLOPS 2.0** | Li, Hammarlund, …, Anafi, Meng, *PNAS* 2024, [PMC10873596](https://pmc.ncbi.nlm.nih.gov/articles/PMC10873596/); Hammarlund PhD thesis, Drexel 2025 | [ranafi/CYCLOPS-2.0](https://github.com/ranafi/CYCLOPS-2.0) (Julia 1.6; repo not opened) | CYCLOPS with explicit covariates (batch, tumour status) and about 70 seed genes. Unsupervised ordering; CMag (radius) as rhythm strength. | Ordered TCGA luminal A (n = 193) with GTEx breast (n = 167); high-CMag tumours had higher 5-year mortality (ANOVA p = 0.047); organoid BMAL1-Luc rhythms weakened. Authors ask for independent replication. Benchmark: 2.49–2.80 h, degrades at N ≤ 48. | b (covariates), cancer framing | No (single-cell sparse). | **Yes.** Skin with tissue as covariate (158 biopsies). Breast: TCGA + GTEx, the slides' cancer question. |
| **TimeTeller** | Vlachou, …, Rand, *PLoS Comput Biol* 2024, [PMC10931517](https://pmc.ncbi.nlm.nih.gov/articles/PMC10931517/) | Code link not reached in the text I could read. | **Supervised.** Per-time multivariate Gaussian of clock-gene vectors after local PCA; likelihood curve over time per sample. **Θ** (share of the day the likelihood stays near its peak) as a dysfunction score. | Training MAE about 0.8–1.5 h. Nr1d1 KO mice: lower max likelihood and different Θ. Smokers and oral cancer had higher Θ. Breast cohort used only for timing precision. | g (honest prior), cancer readout | Not for single cells. | **Yes**, trained on one skin compartment and tested on the other; a disruption score for tumour–normal. |
| **tauFisher** | Duan et al., *Nat Commun* 2024, [PMC11076472](https://pmc.ncbi.nlm.nih.gov/articles/PMC11076472) | Not read. | **Supervised.** 16–20 genes (MetaCycle top 10 + 9 clock genes), pairwise within-sample differences, PCA, multinomial regression. One test sample, no retraining. | Within-2 h accuracy 0.75 across skin platforms; SCN pseudobulk 0.83, dermis pseudobulk 0.78. Beats TimeSignatR on 6/10 mouse sets; worse on human blood. No confidence score, no single cells. | b (within-sample ratios cancel depth and some batch) | Pseudobulk only. | Yes, but adds little over our anchored model; no uncertainty. |
| **scRhythmBayes** | Zhang et al., bioRxiv [10.64898/2026.10.18.759931](https://www.biorxiv.org/content/10.64898/2026.10.18.759931v1) (Oct 2026) | **None released** ("upon publication"). | Poisson seed-gene likelihood, **sample ZT as a von Mises prior** on each cell (κ = 5), ZINB gene-level rhythm-state calls (gain, loss, amplitude, phase). | Simulations only for phase: MedAE 0.81 h vs Tempo 6.90, CYCLOPS 6.30, Cyclum 3.84. These comparator numbers are far worse than in their own papers and the bulk benchmark, so treat them with care. Removing the ZT prior raised MedAE to 5.96 h. Says 4 time points is a practical lower bound. Uses GSE145197. | a (via ZT prior), c | Would be informative, but no code and it needs ZT, so it cannot phase untimed tumour cells. | No. |
| **Velocity-based phase** (VeloCycle, Lederer et al., *Nat Methods* 2024, [PMC11621032](https://pmc.ncbi.nlm.nih.gov/articles/PMC11621032)) | Cell-cycle method, not circadian. | `velocycle` on PyPI. | Spliced and unspliced counts on a periodic manifold; Bayesian; infers phase and speed. | Cell cycle in several systems. No circadian application found. | **a in principle**: the unspliced/spliced lag gives direction and speed, so spacing is identifiable without a reference. | Needs re-alignment of 10x v2 FASTQs (STARsolo velocyto mode). Intronic reads are sparse in 3' v2 data. High risk. | No (arrays). |
| **tricycle** (Zheng et al., *Genome Biol* 2022, [PMC8802487](https://pmc.ncbi.nlm.nih.gov/articles/PMC8802487)) | Cell-cycle method. | Bioconductor. | Fixed projection learned once on a reference, applied to new data. | Transfers across species and assays for cell cycle. | Same principle as our Atger anchoring (fixed reference, no re-learning on the scored cohort). It supports the design choice; it is not a new circadian tool. | — | — |

**Not recommended for more work:** PENN, DCPR, PROTECT, COFE, Cyclum, reCAT, DeepCycle-style
autoencoders. The independent benchmark places the first six at 3.9–4.9 h on bulk against chance
5.1 h, matching our liver results. A new architecture without a gene-level prior attacks none of
mechanisms a–g.

## 4. Ranked shortlist

Each item has the smallest pilot that could change a decision and a stop criterion fixed now.
Reuse the existing LOMO folds, `circ_err_hours`, `register` and the permutation nulls.

### 1. Reference-anchored single-cell count model on GSE145197 (scRitmo-style), with Tempo as comparator

**Rationale.** This is the direct opposite of the slides pipeline on every failure: counts per cell
instead of KNN minibulks (c), fixed reference phase, amplitude and mesor instead of a learned circle
and cohort centring (a, d, e), a uniform prior instead of a uniformity loss (c), and a posterior per
cell instead of a point. It turns our best existing result (Atger-anchored pseudobulk, 1.28 h) into a
single-cell method with uncertainty. It also gives the readout the slides' disruption claim needs:
biological desynchrony after subtracting counting noise at matched depth.

**What to add beyond scRitmo as published.** A zonation term in the mean (Droin's 55 landmark genes
give each cell a 0–1 coordinate; scRitmo reports low-depth clustering and has no zonation term) and
library size as an offset. Keep the 10-gene clock panel out of the inference set and use it only for
validation (g).

**Feasibility.** High. Data, loader, Atger reference (`atger_rhythmic_reference.tsv`, 1,438 genes with
ln-scale a, b, amplitude, peak) and LOMO scaffolding exist. scRitmo is pip-installable Python; if
its `params_g` format does not fit, the core is a grid posterior over an NB likelihood, about
150 lines added to `anchored.py`. CPU, under an hour for about 19,600 cells.

**Smallest pilot.**
1. Lift the 500-cell cap. Compute each cell's zonation coordinate from the landmark genes.
2. Arms, all on the same cells and folds:
   - S0: slides encoder (frozen reproduction) scored on single cells.
   - S1: scRitmo with the Zhang core-clock reference (`ccg_zhang_context.csv` in its repo), as published.
   - S2: NB grid posterior, Atger top 100 rhythmic genes **excluding the clock panel**, phase and amplitude
     fixed, mesor and dispersion fitted on training mice only, depth offset, zonation term.
   - S3: S2 without the zonation term (isolates that factor).
   - T: Tempo with Zhang priors, default settings.
   - Reference: Atger-anchored pseudobulk (1.28 h, existing).
3. Scores: per-mouse error (circular mean of cell phases), per-cell error vs ZT, simulated interval
   coverage at observed depth, half-cycle gap and R, \|ρ\| of phase residual with depth and zonation,
   σ_bio per mouse, held-out clock-gene peak order. Mouse-level bootstrap for every paired difference.
   Null: shuffled reference phases (already at 5.6–8.6 h for the prior model) and label permutation.

**Continue if** S2 meets all of: per-mouse error within 0.3 h of anchored pseudobulk; per-cell error
better than S0 with a mouse-bootstrap CI excluding 0; 90% interval coverage within ±5 points;
\|ρ\| with depth and zonation < 0.1; half-cycle gap 6 ± 1.5 h. Then apply the σ_bio decomposition to
a within-study malignant vs normal contrast (pilot 1b, not specified here).

**Stop if** per-cell phases still cluster by depth or zonation after both terms are in (\|ρ\| ≥ 0.2),
or coverage is off by more than 10 points. Then per-cell phase on 2,000-UMI hepatocytes is below the
noise limit and the slides' single-cell disruption claim cannot be tested with this assay.

### 2. CHIRAL on human muscle (6 times), with the existing methods and a 4-time thinning

**Rationale.** CHIRAL is the best method in the only independent benchmark, and muscle at 6 times is
the one available design where spacing is identifiable (a). This merges with idea 1 of the extensions
report and adds the strongest unsupervised comparator.

**Feasibility.** High. GSE108539 is already downloaded and needs an Ensembl → symbol map. CHIRAL is a
small package; minutes per run.

**Smallest pilot.** Leave one donor out where the method allows; CHIRAL orders jointly, so fit its
origin and direction on 9 donors and score the 10th (relative order, stated as such). Arms: slides
model, cosine clock panel, clock_seed, Atger-style anchoring with the CHIRAL/GTEx muscle reference,
CHIRAL, PCA. Repeat with the data thinned to 4 times.

**Continue if** CHIRAL (or any learned method) beats the cosine clock panel by more than 0.5 h, paired
over 10 donors with a CI excluding 0, at 6 times but not at 4.

**Stop if** everything stays within 0.5 h at 6 times. "Gene set, not architecture" then holds for bulk
human tissue too.

### 3. CYCLOPS 2.0 with tissue as a covariate on human skin

**Rationale.** It is the only candidate that puts batch and tissue into the model (b), and it is the
method already applied to TCGA breast with GTEx normals, which is the slides' cancer question. Skin
gives a sharp test: today a cross-tissue reference has a constant 2 h offset and same-biopsy
epidermis–dermis pairs scatter with a circular SD of 2.6–2.7 h.

**Feasibility.** Medium. Julia 1.6 setup on the cluster. 158 biopsies is above the N ≤ 48 range where
the benchmark saw it degrade.

**Smallest pilot.** Order epidermis and dermis jointly with tissue as a covariate, about 70 seed genes as
in the PNAS paper, the clock panel held out. Score leave-one-subject-out error per tissue and the
same-biopsy pair SD. Comparator: the same joint run without the covariate, and the existing pooled
reference.

**Continue if** the pair SD falls to ≤ 2.0 h with a CI excluding 2.6 h, with no loss in per-tissue
error. Then use it for TCGA-BRCA tumour vs adjacent-normal, with tumour status as a covariate and a
within-patient label permutation.

**Stop if** the pair SD stays above 2.3 h. Covariate modelling then does not remove tissue-to-tissue
scatter, and the 2.6 h bar for tumour–normal contrasts stands.

### 4. A disruption score validated on clock knockouts (TimeTeller Θ, CYCLOPS 2.0 CMag, scRitmo σ_bio)

**Rationale.** Phase concentration cannot separate damping from bunching (mechanism c, e). Three
published scores measure rhythm quality directly. None has been checked on a clock knockout against
the others, and only TimeTeller has a knockout test (Nr1d1). This merges ideas 3 and 4 of the
extensions report with concrete methods.

**Feasibility.** Medium-high. GSE135898 (Weger et al. 2021): WT, Bmal1 KO and Cry1/2 KO liver every 4 h,
2 replicates per time, ad lib and night feeding. Bulk RNA-seq; TimeTeller trains on WT.

**Smallest pilot.** Train each score on WT ad lib, apply to held-out WT and both KOs. Night feeding in
KO tests whether feeding rhythms pass for clock rhythm.

**Continue if** WT vs KO separate with AUC > 0.8 for a score, and KO under night feeding stays low.

**Stop if** no score reaches AUC 0.8. Then no current method can turn a phase fit into a clock-disruption
claim, and the cancer contrast must be limited to relative phase.

### 5. (Exploratory) Velocity as a source of spacing

**Rationale.** The only route to spacing on 4 times that needs no reference: unspliced RNA leads
spliced RNA, so the data carry the direction and, in principle, the speed of the clock (a, g).

**Feasibility.** Low to medium. Needs GSE145197 FASTQs from SRA and re-alignment of 10 samples with
STARsolo in velocyto mode. 10x v2 3' data give few intronic reads.

**Smallest pilot (feasibility only).** Re-align 2 mice (one ZT0, one ZT12). Count unspliced UMIs for
the 10 clock genes and the top 50 Atger genes.

**Continue if** the median unspliced UMI per cell per gene is ≥ 0.05 and, in pseudobulk, unspliced
peaks lead spliced peaks by 1–4 h for most clock genes.

**Stop if** either fails. Do not build a model.

## 5. Order of work

Pilots 1 and 2 are cheap, independent, and test the two halves of the question (single-cell phase in
mouse liver; whether methods can separate on a design where spacing is identifiable). Pilot 4 should
run before any cancer contrast, because it decides whether a disruption claim is possible at all.
Pilot 3 is the bridge to TCGA breast. Pilot 5 only if pilot 1 stops on the noise limit.

## 6. Sources I could not read in full

- GitHub pages for Tempo, CYCLOPS 2.0 and CHIRAL code were not opened (rate limit or session scope).
  The scRITMO README was read; its `params_g` format is not documented on the page.
- The CYCLOPS 2.0 thesis PDF and the PNAS supplement (seed list) were not read.
- Tempo's Droin-specific numbers are in Supplementary Figs 21–22, not read. Table 1 lists "liver
  hepatocytes" Tempo 3.78 h, CYCLOPS 4.26 h, PCA 5.91 h, but the text does not tie that column to Droin.
- scRitmo's numeric MAE for Tempo vs scRitmo is only in figures.
