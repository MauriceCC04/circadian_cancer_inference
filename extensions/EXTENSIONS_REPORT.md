# Extensions report: what recovers circadian phase, when, and what it says about cancer

**Status date:** 2026-12-11. Branch `claude/faithful-dcpr-penn` at `1e5fe8c` plus this commit.
**This file is the current summary of all work outside the slide reproduction.** It supersedes the
status lines in `extensions/*/README.md` and the "Next" sections of the individual `RESULTS.md`
files, which are kept as run records (see [Document status](#document-status)). The reproduction
itself is still reported in [slides_reproduction/SLIDE_VALIDATION_REPORT.md](../slides_reproduction/SLIDE_VALIDATION_REPORT.md).

**Methodology audit (same day):** no bug that changes a number. Labels, the Atger reference
convention, gene casing, circular error, leave-one-mouse-out (LOMO) registration, split isolation
and permutation nulls were checked independently, and every saved MAE was recomputed from its
per-mouse table (largest difference 4e-15). See [audit/METHODOLOGY_AUDIT_2026-12-11.md](audit/METHODOLOGY_AUDIT_2026-12-11.md).

## Evidence labels

| Label | Meaning |
|---|---|
| **S** | Saved output in this repo. The audit recomputed it from per-mouse or per-sample tables. |
| **S'** | Saved output in this repo, not recomputed by the audit. |
| **T** | HPC terminal output that was pasted into the project. The output files are **not** in this repo. |
| **L** | Local synthetic or theoretical run. It is not liver or human data. |
| **A** | Calculation done by the audit. |
| **P** | Proposal. Nothing has been run. |

All HPC runs were on the Bocconi cluster from a copy that is not a git checkout, so every
`run_config*.json` has `git_commit: ""` (`timed_objectives/benchmark.py:227-231`). The commit
named for each run below was recorded by hand in its RESULTS note. No fresh run was done for this
report.

**Shared scoring.** GSE145197 (Droin et al.), mouse hepatocytes, 10 mice, ZT0/6/12/18, 4,918 cells.
"Error" is the mean shortest circular error in hours on held-out mice. Chance is about 5.7–6 h.
A model that puts every mouse at one angle scores **12 h** under LOMO registration (it is
collapsed, not at chance). With 10 mice, if each animal's true time scatters around its scheduled
ZT with an SD of 1.5 h, a perfect method scores **1.26 h** (A). Gaps between methods below about
0.5 h therefore cannot be resolved on this data set.

---

## 1. Reproduction: matched versus calibrated

Source: `slides_reproduction/SLIDE_VALIDATION_REPORT.md` (status 2026-12-09). It is summarised
here, not rerun.

| Matched without tuning | Matched only after calibration | Not matched |
|---|---|---|
| Slide 6: 12/17 clock genes differentially expressed in BRCA, with every printed q value (113 paired patients, raw counts) | Slide 23: malignant Kuiper V 0.096 against 0.0964 printed, with the uniformity weight **tuned to the slide** (0.15 for the core stages, 0.2 for expanded) | Slides 13–16: the Census cell cohort cannot be recovered from any release or strata selection |
| Slides 7–8: normal co-expression matrices, and the BRCA tumour matrix on all 1,111 tumours (MAE 0.005) | Slide 22: max-density ranking ρ 0.84 in core minibulk at the same tuned weight (it is 0.32–0.52 at the default 0.1) | Slides 7–8: CRC tumour matrix. Slide 9: tumour PCA |
| Slide 9: normal PCA | Slide 23: R ranks agree (ρ 0.85–0.95), but the magnitudes are 3–13× the printed values | Slides 20–21: 50-gene panel (only 38 usable names are visible) |
| | | Slide 25: the "bunched malignant peaks" pattern |

**What the reproduction established for the biology.** At the slide-calibrated weight, a gene
permutation that keeps dataset, donor, cell type and depth composition reproduces the
malignant–normal V gap (p = 0.76–0.95 in the core stages). The slide 22–23 contrast is therefore
composition, not clock. That is the starting point for every extension below.

## 2. What improves on the slides (timed mouse liver)

### 2a. Drop KNN minibulks and the uniformity loss

Source: `timed_objectives/results/droin_donorscreen_v1/` (S'), commit `f63fc0f`, seed 20261203.
The slides baseline is CYCLOPS with KNN and the uniformity loss, at **3.13 h** over 4 seeds
(`droin_v1` + `droin_clock_seeds_v1`, S).

| Same clock panel, cosine fit, no training | Error | Paired difference from slides [95% CI] | Mice better |
|---|---|---|---|
| random same-mouse pools | 1.52 h | −1.61 [−2.47, −0.79] | 8/10 |
| mouse pseudobulk | 1.72 h | −1.41 [−2.56, −0.14] | 8/10 |
| KNN pools | 2.39 h | −0.75 [−1.59, +0.22] | 6/10 |

- **The gain comes from the pooling rule, not from the network or the loss.** A trained CYCLOPS
  on random pools gives 1.71–1.82 h over 4 seeds (S). The difference from the untrained cosine
  fit is −0.25 h [−0.74, +0.25].
- **KNN produces two-cluster warping.** KNN + CYCLOPS maps {ZT18, ZT0} to one angle and
  {ZT6, ZT12} to the opposite one. That exact warp scores 3.24 h (A), which matches the observed
  2.9–3.1 h.
- **The uniformity loss hides real bunching.** With ZT0 and ZT6 mice only (true R 0.72), it reads
  R 0.23–0.27 over 4 seeds. Without it, R is 0.46–0.71 (`droin_v1`, S). Training for 1,000
  epochs changes no finding (`droin_epochs1000_v1`, S).

### 2b. An independent timed reference: Atger anchoring

Sources: `droin_anchored_v1` and `droin_expand_v1` (S').

- **Absolute time with no labels at all.** With 10 anchored clock genes the error is 1.28 h
  (p 0.001) and the best constant offset is −0.1 h. This sits at the 1.26 h floor.
- **More reference genes help.** With the top 100–300 Atger genes, error falls to 0.78–0.87 h.
  On bunched times the ZT0–ZT6 gap is 6.6 h (truth 6) and R is 0.65 (truth 0.72). This is the
  only family that reports bunched times as bunched.
- **One mouse is early in every method.** ZT00A (GSM4308343) reads 3–4 h early under all method
  families (A). Without it the anchored error is 1.0–1.2 h.

### 2c. Clock-seeded discovery: DCPR/PENN ideas in the form that works here

Source: `droin_clockseed_v1` (S'), commit `cf665b1`.

| arm / read | Error | Paired difference from slides [95% CI] | Mice better | Learned genes rhythmic in Atger |
|---|---|---|---|---|
| clock_seed_iterate / pseudobulk | 1.76 h | −1.38 [−2.16, −0.58] | 9/10 | 55% (candidates 18%) |
| clock_seed_iterate / single cells | 1.82 h | −1.31 [−2.00, −0.63] | 8/10 | 55% |
| clock_seed_iterate / KNN pools | 1.83 h | −1.30 [−2.18, −0.37] | 8/10 | 55% |

- **How it works.** The slides' clock panel gives only a rough order. A PENN-style cosine screen
  then picks 100 **non-clock** genes, and the held-out mouse is read from those alone.
- **Evidence that the genes are rhythmic.** They show 3× enrichment for independently rhythmic
  genes. Only 11 of 404 are ribosomal, against 69 of 304 in the reference-free screen. The
  ZT0–ZT6 gap in the balanced design is 6.7 h.
- **Error is flat across read levels** (1.75–1.83 h), whereas the clock panel degrades to 2.4 h
  on single cells and KNN pools.
- **Where it is no better.** It ties a trained CYCLOPS on random pools (−0.02 h [−0.76, +0.56]).
  It fails on bunched times (4.9–6.2 h) and on unequal depth (`dominant`, 3.0–3.3 h).
- **Caveat.** This arm was added after the reference-free screen failed, so it is one further
  variant tried on the same 10 mice.

## 3. What failed, and why

| Approach | Result | Source |
|---|---|---|
| Simplified DCPR-style (distance) and PENN-style (cosine L1) losses on the CYCLOPS encoder | Collapsed (9–12 h, R ≈ 1). Unchanged at 1,000 epochs | `droin_v1`, `droin_epochs1000_v1` (S) |
| Seed-free gene screening (PENN/DCPR idea) | Chance (6.0–11.3 h). Held-out clock genes do not follow the phase (R² ≤ 0.015) | same (S) |
| Faithful PENN 2024 (reimplemented) | 9.8 h (8.0–10.8, 5 seeds), collapsed (R 0.95). With centring: 4.9 h, n.s. CYCLOPS on PENN's genes: 5.4 h | T (job outputs `faithful_methods/results/droin_v1/` stay on the cluster) |
| Faithful DCPR (official code `d148b42`, 20,000 epochs, 1 seed, transductive) | All-gene 4.1 h, against 3.2 h for its own pre-order. Atger-seeded 1.2 h, **identical** to its pre-order (1.2 h). Bunched: 7.1 h (gap 11.9 h) or collapsed | T |
| PCA angle, clock-free genes (simple baseline) | 4.1 h, p 0.16 | T |
| Reference-free donor screen (between-mouse, cell-variance, cell-order) | Chance (5.4–7.6 h). Selected genes are ribosomal (RPL/RPS) and pericentral zonation (GLUL, OAT, CYP1A2) | `droin_donorscreen_v1` (S') |
| Ridge prior toward the Atger rhythms | No gain over fixed anchoring (`lam = inf` best or within 0.03 h). The shuffled-prior control is at 5.6–8.6 h, so the anchored signal is rhythm, not batch | `droin_prior_v1` (S', log tail only) |
| Clock-free anchored screen (`clockfree.py`) | **Not run on liver.** Code committed (`90601dd`) | n/a |

**Mechanisms.** Source: the training-diagnosis patch, L. It was never applied to this repo; the
copy is `training_diagnosis_paste.sh` in the project files. Real-data confirmation
(`run_real.slurm`) has not been run.

1. **Four collection times do not identify spacing.** CYCLOPS reconstruction and PENN Eq. 4 are
   the same affine cosine decoder. With K = 4 times there is a one-parameter family of zero-loss
   spacings, and its far end pairs the times up. Only 26% of noise-free random starts land within
   0.5 h of the truth. With 6 or more times the solution is unique (100%).
2. **Training trades time for batch.** Started at the true phases, every trained model reached a
   *lower* loss at a wrong answer whenever animal-level batch or composition was present (error
   1.2–2.7 h). A day batch aligned with ZT0+ZT12 is the worst case. Seeds and epochs cannot fix this.
3. **DCPR sees only its pre-order rank.** The network input is an exact sinusoid of the PCA rank
   on an even grid (residual 2e-15). Training can keep that order or scramble it, but it cannot
   add timing. This matches the T results above (1.2 → 1.2 h and 3.2 → 4.1 h).
4. **Bunched times read 12 h apart because of cohort centring.** With reference peaks on
   cohort-centred genes, the gap is 12.0 h. With reference peaks and the reference mesor, it is
   6.4 h (truth 6) and R is 0.69. This explains projection (11.7 h) against anchored (8.4 h) on liver.

**Summary.** On this design, every label-free gain came from the input gene set (the clock panel
or an independent timed reference), never from the architecture or the loss.

## 4. Human skin replication

Source: `human_transfer/results/` (S for `human_timed_v2`; `human_seed_v2` is S'). HPC job 820288,
commit `1e5fe8c`. Epidermis GSE112660 and dermis GSE139300: 20 men, 79 biopsies per tissue at
4 times. Muscle GSE108539 did not load because its counts are indexed by Ensembl ids.

- **Every method recovers biopsy time, and none separates from the others.** Errors are
  1.8–2.1 h in epidermis and 2.4–3.2 h in dermis. clock_seed against the slides model: +0.01 h
  [−0.38, +0.38] in epidermis and −0.22 h [−0.72, +0.35] in dermis. clock_seed_iterate is
  significantly **worse** (+0.49 and +1.07 h). **The liver gain does not replicate.**
- **A cross-tissue reference has a constant offset of about 2 h.** For epidermis read with a
  dermis reference, error is 2.65–2.94 h before the offset and 1.85–2.25 h after. The pre-set
  transfer criterion failed, partly because dermis rhythms are weak (CLOCK, CRY1/2, DBP and RORA
  have partial R² ≤ 0.14).
- **The bar for breast.** Same-biopsy epidermis–dermis pairs under one pooled reference have a
  circular SD of **2.6–2.7 h** with the clock panel and 2.1–2.3 h with top30. A paired
  tumour–normal relative-phase shift smaller than about 2.6 h cannot be distinguished from
  tissue-to-tissue scatter.
- **Caveat.** The cross and pooled designs include the target man's other tissue, so they are
  slightly optimistic.

## 5. What can be claimed now

1. In timed mouse liver, collection time is recoverable to the animal-level floor (about
   1.3 h) with an independent timed reference, and to about 1.5–1.8 h with the slides' clock panel
   once KNN and the uniformity loss are dropped. The slides' pipeline (3.1 h) is measurably worse,
   and the reason is identified (two-cluster warping).
2. The uniformity loss, the even-grid DCPR input and cohort centring all make phase concentration
   unreadable. Concentration is only interpretable with a fixed reference amplitude and mesor, and
   with the cohort composition reported.
3. No tested method, faithful or simplified, finds time from untimed single-cell liver without
   gene-level prior knowledge.
4. On human skin, methods tie at about 2 h. Absolute clock-time claims for breast are off under
   the pre-set rule. A relative tumour–normal contrast must exceed about 2.6 h.
5. **Nothing here supports a cancer claim yet.**

## 6. Limits

- **Small cohort.** 10 mice at 4 times. Gaps below about 0.5 h are unresolvable, and the 4-time
  design is itself non-identifying for label-free spacing (mechanism 1).
- **One tissue.** One mouse tissue (liver, the best case for the Atger reference). Human data are
  2 skin compartments of 20 men, on arrays, at 6 h spacing.
- **Timing endpoint.** Timed tissue only. Collection time is not each cell's phase, and time may
  be confounded with processing batch.
- **Provenance gaps.** Faithful DCPR/PENN liver outputs exist only as terminal output. DCPR has 1
  seed. The prior's `balanced` rows were never read.
- **Uncommitted changes in the baseline folder.** `slides_reproduction/df.rds`, `results.rds`
  and `MANIFEST.txt` were overwritten on 2026-12-11 by a TCGAbiolinks query. No analysis reads
  them, but they should be restored with `git checkout -- <files>`. A truncated tarball also sits
  in that folder.

---

## 7. Next ideas, ranked by how much they could change the conclusions

A literature scan of newer methods, mapped to the failure mechanisms in section 3, is in
[NEW_METHODS_PROPOSAL.md](NEW_METHODS_PROPOSAL.md) (proposal, nothing run). Its pilots 2 and 4 refine ideas 1, 3 and 4 below.

**Update 2026-12-12, idea 1 ran** ([muscle_pilot/README.md](muscle_pilot/README.md), S): on GSE108539 at 6 times every
method scores 1.8–2.3 h and none separates (slides 2.1–2.3 h, cosine panel 1.9 h, CHIRAL 1.8–2.7 h over seeds).
The pre-set rule stops the CHIRAL line. At 3 times the slides model falls about 1 h behind the cosine panel.

Each idea has a stop criterion fixed now.

### 1. A dataset where methods can separate: human muscle, 10 donors × 6 times (top priority)

- **Why.** With 6 times, spacing is identifiable (mechanism 1), so learned methods get a fair test
  that liver and skin cannot give.
- **Data.** [GSE108539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108539) (Perrin et
  al. 2018, [eLife 7:e34114](https://elifesciences.org/articles/34114)): vastus lateralis, 10
  donors, one biopsy every 4 h for 24 h (6 per donor), total RNA-seq. The file is already
  downloaded; it only needs an Ensembl → symbol map in the loader. Untrained
  [GTEx-based CHIRAL rhythms](https://zenodo.org/records/7215362) (Talamanca et al. 2023)
  provide an independent human reference.
- **Pilot.** Leave one donor out. Compare slides model, cosine clock panel, clock_seed,
  CHIRAL-anchored and PCA. Repeat with the data thinned to 4 times, to test mechanism 1 on real data.
- **Continue if** any learned method beats the cosine clock panel by more than 0.5 h, paired
  over 10 donors with a CI excluding 0, at 6 times but not at 4.
- **Stop if** all methods stay within 0.5 h at 6 times. The conclusion "gene set, not
  architecture" then stands for bulk human tissue.

### 2. Paired TCGA-BRCA tumour vs adjacent-normal relative phase, judged against the 2.6 h bar

- **Why.** This is the only design that can approach the cancer question without the
  study-of-origin confound of the Census cohort.
- **Data.** 113 paired patients are already in `slides_reproduction` (GDC raw counts).
- **Pilot.**
  - Phase both tissues of each patient under one common reference (CHIRAL breast, or a pooled
    normal-breast fit) with a **fixed mesor**, not cohort centring.
  - Covariates: tumour purity, depth, and a cell-cycle score.
  - Null: permute the tumour/normal labels within patient.
- **Continue if** the median paired |shift| exceeds 2.6 h with a CI excluding it, **and** it
  survives purity and depth adjustment.
- **Stop if** it does not, and report "no resolvable phase shift" as a valid outcome. Collection
  time is unknown, so only relative phase is in scope.

### 3. Clock knockout as a negative control

- **Why.** Every reported "phase" so far could partly be composition or batch. A method that
  returns concentrated or coherent phases from an arrhythmic liver is not reading the clock.
- **Data.** [GSE135898](https://pmc.ncbi.nlm.nih.gov/articles/PMC7826335) (Weger et al. 2021):
  mouse liver of WT, *Bmal1* KO and *Cry1/2* KO, every 4 h (6 times), 2 replicates per time,
  ad lib and night-restricted feeding.
- **Pilot.** Run anchored, clock_seed and the slides model on WT and KO separately.
  Night-restricted feeding in KO tests whether feeding rhythms masquerade as clock phase.
- **Continue if** WT error is less than or equal to 2 h and KO error is near chance (more than
  4.5 h) with low amplitude-to-reference.
- **Stop and revisit every liver result** if KO time is recoverable to within 2 h under ad lib
  feeding.

### 4. Measure disruption through fit to a reference, not through phase

- **Why.** Phase concentration cannot separate damping from bunching (section 2b). Amplitude
  relative to the reference, and coherence across genes, are more direct readouts.
- **Pilot.** Validate on idea 3 first: KO should show low coherence. Only then apply it to the
  idea 2 pairs.
- **Readouts.** Amplitude ratio to reference, the share of variance explained by the fitted
  reference rhythm, and a gene-order coherence statistic (per sample or per patient), each with a
  gene-shuffle null.
- **Continue if** WT and KO separate (AUC > 0.8).
- **Stop if** they do not separate.

### 5. Close the remaining provenance gaps (cheap, about 1 h total)

- Fix `benchmark.py:227` so it checks the return code and records SHA-256 hashes of the code.
- Copy `faithful_methods/results/droin_v1/` back from the cluster.
- Apply the training-diagnosis patch and run `run_real.slurm` (about 10 min), to confirm
  mechanisms 1–2 on liver.
- Check ZT00A's depth, cell count and zonation mix.

These change no conclusion. They make the existing ones auditable.

**Not recommended.** More seeds, epochs or architectures on GSE145197. The 4-time design and
the 1.26 h floor cap what any method can show there.

---

## Document status

| Document | Status |
|---|---|
| `timed_objectives/README.md` | The "`expand.py`: not yet run" status is stale; it ran (`droin_expand_v1`). Superseded by this report for status. |
| `faithful_methods/README.md` | The "Not yet run on GSE145197" status is stale; it ran (results T, section 3). Superseded by this report for status. |
| `timed_objectives/results/droin_v1/RESULTS.md` "Next" | Superseded: Tempo was not run, and screened gene lists are now named in `droin_donorscreen_v1`. |
| `timed_objectives/results/droin_prior_v1/RESULTS.md` | Current. `balanced` rows unread (stays on cluster). |
| `human_transfer/README.md` | Code description is current. Results are in `results/RESULTS.md`. |
| `slides_reproduction/SLIDE_VALIDATION_REPORT.md` | Current for the reproduction. |
