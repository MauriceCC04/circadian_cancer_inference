# Final report: what recovers circadian phase from expression data, when, and what it says about cancer

**Status date:** 2026-12-14. Branch `claude/tcga-paired-test` (from `claude/faithful-dcpr-penn` at `29f1a4e`).
**The project is closed.** On 2026-12-14 it adopted a stop rule: method development ended, one final
experiment (the TCGA-BRCA paired test) ran once under a rule committed beforehand, and this report follows
whatever it showed. The final experiment was UNRESOLVED.

This file is the current summary of all work outside the slide reproduction. It supersedes the 2026-12-11
version of this file (in git history), the status lines in `extensions/*/README.md`, and the "Next" sections of
the individual results notes. Those are kept as run records. The reproduction itself is reported in
[slides_reproduction/SLIDE_VALIDATION_REPORT.md](../slides_reproduction/SLIDE_VALIDATION_REPORT.md).

## The answer in brief

1. **Reproduction.** The bulk TCGA slides (6–8) reproduce, and their co-expression loss in tumours survives
   depth normalisation. The single-cell phase contrast (slides 22–23) matched only after tuning the uniformity
   weight to the slide, and a composition-preserving gene permutation reproduces it. It is composition, not
   clock.
2. **Did newer methods beat the slides model?** On phase accuracy, yes, but **never through DCPR, PENN or
   PROTECT**. Every clear win came from outside timing information (an independent timed reference, or timed
   training donors) or from removing a slides step (KNN minibulks, the uniformity loss, cohort centring). In
   human tissue with repeated timed biopsies (skin, muscle) and in brain, nothing beat the slides model or
   simple clock-gene baselines by 0.5 h.
3. **Cancer.** No claim is supported. Mouse Kras lung tumours keep the clock of the surrounding lung. In 113
   paired TCGA breast tumours and adjacent normals, the pre-set verdict is UNRESOLVED. A non-gating pattern
   fits cancer cells having a weak or uncoupled clock, but it cannot establish that.

## Evidence labels

| Label | Meaning |
|---|---|
| **S** | Saved output in this repo. |
| **T** | HPC terminal output pasted into the project. The output files are **not** in this repo. |
| **L** | Synthetic or theoretical run, not liver or human data. |

Errors are mean shortest circular error in hours on held-out animals or people; chance is about 6 h. "Slides"
is the frozen reproduction: the CYCLOPS encoder with the uniformity loss (weight 0.1) on the slides' clock panel.
Differences are new minus slides, paired per unit, with a 95% bootstrap CI.

---

## 1. Reproduction: matched, calibrated, not matched

Source: `slides_reproduction/SLIDE_VALIDATION_REPORT.md` (2026-12-09), summarised here.

| Matched without tuning | Matched only after calibration | Not matched |
|---|---|---|
| Slide 6: 12/17 clock genes DE in BRCA, every printed q (113 paired patients, raw counts) | Slide 23: malignant Kuiper V 0.096 against 0.0964 printed, with the uniformity weight **tuned to the slide** (0.15 core, 0.2 expanded) | Slides 13–16: the Census cohort cannot be recovered from any release or strata selection |
| Slides 7–8: normal co-expression matrices, and the BRCA tumour matrix on all 1,111 tumours (MAE 0.005) | Slide 22: max-density ranking ρ 0.84 in core minibulk at the tuned weight (0.32–0.52 at the default 0.1) | Slides 7–8: CRC tumour matrix. Slide 9: tumour PCA |
| Slide 9: normal PCA | Slide 23: R ranks agree (ρ 0.85–0.95), but magnitudes are 3–13× the printed values | Slides 20–21: 50-gene panel (38 usable names visible) |
| | | Slide 25: the "bunched malignant peaks" pattern |

What it established for the biology:

* At the slide-calibrated weight, a gene permutation that keeps dataset, donor, cell type and depth composition
  reproduces the malignant–normal V gap (p = 0.76–0.95). The slides 22–23 contrast is composition.
* After depth normalisation, ARNTL's antiphase with NR1D1/NR1D2/DBP/PER3 is −0.56 in BRCA normals and +0.08 in
  tumours (paired p < 0.001). The direction of the slides' bulk claim is better supported than the slides show.

## 2. Ledger: every test against the slides model

| Data | New method | Slides → new (h) | Difference [95% CI] (h) | Beat slides? | What drove it; verdict |
|---|---|---|---|---|---|
| Mouse liver pseudobulk, GSE145197, 10 mice × 4 times | Cosine fit on the clock panel, random same-mouse pools | 3.13 → 1.52 | −1.61 [−2.47, −0.79] | Yes | Dropping KNN minibulks: trained CYCLOPS on random pools also scores 1.71–1.82 (S) |
| same | Atger anchoring (fixed timed liver reference) | 3.13 → 1.28 (10 clock genes); 0.78 (top 100) | no paired CI saved | Yes | Independent timed reference (S) |
| same | clock_seed_iterate (PENN-style screen seeded by the clock panel) | 3.13 → 1.76 | −1.38 [−2.16, −0.58] | Yes | Added after other screens failed; ties CYCLOPS on random pools (−0.02); fails bunched times (S) |
| same | Faithful DCPR (official code) | 3.13 → 4.1 (all genes); 1.2 Atger-seeded | not computed | No | Never beats its own PCA pre-order (3.2 and 1.2). One seed (T) |
| same | Faithful PENN 2024 (reimplemented) | 3.13 → 9.8 (collapsed); 4.9 centred | not computed | No | (T) |
| same | DCPR- and PENN/PROTECT-style losses on the slides encoder; reference-free screens | 3.13 → 8.8–11.5 (collapsed); screens 5.4–11.3 | not computed | No | Screens pick ribosomal and zonation genes (S) |
| Mouse liver single cells, same mice | Count model with rhythms fixed from Atger; official scRitmo | 3.37 → 0.89 registered (0.76 with no labels; scRitmo 0.84) | −2.48 [−3.27, −1.82], 10/10 mice | Yes | Needs both the reference genes and the fixed-rhythm model. STOP under its own null rule (S) |
| Human skin, 20 men × 4 times | clock_seed; clock_seed_iterate | 2.11 / 3.23 (epidermis / dermis) | +0.01 [−0.38, +0.38] / −0.22 [−0.72, +0.35]; iterate +0.49, +1.07 | Tie | Liver discovery gain did not replicate (S) |
| Human muscle, 10 men × 6 times | CHIRAL; cosine clock panel; clock_seed | 2.32 → 1.94 (cosine), 2.14 (CHIRAL), 1.84 | −0.32 [−1.05, +0.42] (cosine) | Tie | Nothing separates at 6 times. STOP (S) |
| Human blood, several draws per person (blood_v1) | PENN-style hybrid seeded by an external reference | 4.93 → 3.34 (CV) | −1.59 [−2.04, −1.16]; transfer −2.62 [−3.17, −2.03] | Yes | Removing each person's mean: person-centred CYCLOPS ties it. STOP (S) |
| Human blood, one draw per person, cohort-centred (single_v1) | PENN-style hybrid | 4.98 → 5.91 | +0.93 [+0.53, +1.31] | No | A fixed external reference scored 3.82 (not pre-registered). STOP (S) |
| Human blood, each draw predicted alone (independent_v1) | Supervised harmonic ridge; TimeMachine | 5.30 → 2.91 / 2.74 | TimeMachine −2.56 [−3.20, −1.85] | Yes | Timed training labels; test set was TimeMachine's own validation set; slides no better than a fixed guess. QUALIFIED (S) |
| Human brain, 146 donors × 1 sample | Supervised timed reference | no slides arm; CYCLOPS on clock genes 3.86 → 3.68 | −0.19 [−0.77, +0.41] | Tie | Also ties clock PCA (3.76). STOP (S) |
| TCGA-BRCA, 113 tumour–normal pairs | Fixed human reference readout, split-gene coupling | not an error metric | see section 5 | No | UNRESOLVED; slides arm cannot discriminate (S) |

## 3. What produced each gain, and why the losses lost

* **KNN minibulks create two-cluster warping.** KNN + CYCLOPS maps {ZT18, ZT0} to one angle and {ZT6, ZT12} to
  the opposite one; that exact warp scores 3.24 h, matching the observed 2.9–3.1 h.
* **The uniformity loss hides real bunching.** With ZT0 and ZT6 mice only (true R 0.72), it reads R 0.23–0.27;
  without it, 0.46–0.71. Phase concentration is only readable with a fixed reference amplitude and mesor.
* **Four collection times do not identify spacing** (L). The CYCLOPS decoder and PENN's cosine fit share an
  affine cosine decoder; with 4 times there is a one-parameter family of zero-loss spacings. At 3 times in
  muscle, the slides model fell about 1 h behind the cosine panel (+1.00 h [+0.21, +1.88]).
* **DCPR sees only its pre-order** (L, T). Its network input is an exact sinusoid of the PCA rank on an even grid,
  so training can keep or scramble that order but cannot add timing.
* **Cohort centring breaks absolute phase when times bunch.** Bunched mice read 12 h apart with centred genes and
  6.4 h apart (truth 6) with the reference mesor (L). The single-cell model also failed on bunched training mice
  (gap 10.9 h).
* **Single-cell attribution** (`singlecell_pilot/ATTRIBUTION.md`). The slides pipeline on the 100 reference
  genes is not significantly better than on its clock panel (−0.49 h [−2.41, +1.56]); the fixed-rhythm model on
  clock genes is worse than the slides (5.54 h). One pseudobulk per mouse equals single cells (0.89 h).
* **Blood.** Person-centred CYCLOPS ties the hybrid, so removing each person's mean is the gain. With one draw per
  person the data-driven screen fails. With timed longitudinal training, a ridge on all genes matches
  TimeMachine on the same platform; only within-sample features transfer to RNA-seq.

**Summary.** Every gain over the slides model came from the input information (an independent timed reference,
timed training labels, or each person's own mean) or from removing a slides step. None came from a newer
architecture or loss.

## 4. The three supplied methods

| Method | What was run | Result | Status |
|---|---|---|---|
| **DCPR** | Official code `d148b42`, all genes and Atger-seeded, 20,000 epochs, 1 seed, transductive, liver | 4.1 h and 1.2 h, each equal to or worse than its own PCA pre-order | Does not beat the slides. Outputs on the cluster only (T) |
| **PENN** | 2024 *Gene expression clock* method reimplemented (`faithful_methods/penn2024.py`); the public repo implements the 2023 conference version | Liver 9.8 h collapsed (4.9 centred); blood 5.26 h; brain 4.77 / 4.66 h | Never beats the slides or CYCLOPS |
| **PROTECT** | Not run. No timed proteomic set fitted the question; its cosine-L1 loss was tested only as an objective on the slides encoder | Collapsed (8.8–11.5 h) on KNN pools and single cells | Not evaluated as published |

An independent bulk benchmark ([Purohit, Grant & Brooks, bioRxiv 2026](https://sciety.org/articles/activity/10.64898/2026.10.08.757747))
also ranks DCPR, PENN and PROTECT near chance and CHIRAL first, per the project's notes; this report did not
re-read its numbers.

## 5. Cancer

* **Census single cells (the slides).** The malignant–normal phase contrast is composition (section 1).
  Malignant and normal cells come from disjoint studies, so disease status is confounded with study.
* **Mouse Kras lung tumours** (`lung_tumour_pilot/`, S). With collection times known and a fixed reference,
  tumours match the remaining lung under light–dark (amplitude ratio 1.00 [0.87, 1.08], shift −0.5 h). Chronic
  jetlag shifts both by about 8 h.
* **Knockout control** (`knockout_control/`, S). The same readout's amplitude falls to 5% (Bmal1 KO) and 10%
  (Cry1/2 KO) of wild type and stays at 95% in the Hlf/Dbp/Tef KO, where the clock runs.
* **TCGA-BRCA pairs, the final experiment** (`tcga_paired/`, S). A tumour and its adjacent normal share one
  operation time. The test asks whether the tumour's clock moves with the normal's across patients, reading each
  tissue from a disjoint half of 16 clock genes with a human epidermis reference.

  | Check | Value | Pass |
  |---|---|---|
  | Normal breast follows the reference | 0.43 of clock-gene co-variation vs 0.16 for shuffled references, p 0.001 | yes |
  | Coupling, adjusted for depth, composition, cell cycle | 0.145 [0.056, 0.238], p 0.0013; above random gene sets, p 0.002 | yes |
  | Coupling, unadjusted | 0.106, p 0.019 against a 0.01 bar | no |

  Verdict: **UNRESOLVED**. Information only: the coupling appears only in the half of tumours with more
  non-malignant cells (0.26, p 0.0001, against 0.055, p 0.54). Tumours follow the clock pattern at 0.41
  [0.34, 0.48] of normal breast's level. No phase shift is detectable (−0.8 h [−2.9, +0.7]).

  The synthetic check, run before the real data, found two flaws in the first rule. Shared per-gene offsets
  (germline eQTLs) inflate same-gene coupling, and a scale-free coupling cannot be tested with shuffled
  references. Both were fixed before the run (`tcga_paired/README.md`, "Amendments"). The slides arm reported a
  tumour–normal difference in every synthetic truth, so it cannot discriminate on this question.

## 6. What can be claimed

1. **Slides pipeline.** On timed data, it recovers collection time worse than simple alternatives, for
   identified reasons: KNN two-cluster warping, the uniformity loss, and too few collection times.
2. **Supplied methods.** DCPR and PENN, run faithfully, did not beat it anywhere they were tested. PROTECT was
   not evaluated as published.
3. **What works.** A readout with gene rhythms fixed from an independent timed reference of the same tissue
   beats the slides model by 1.8–2.5 h in mouse liver. It also falls to 5–10% of wild type when the clock is
   knocked out. With timed training donors, single blood draws are read to about 2.8 h.
4. **Where it doesn't help.** In human tissue with repeated timed biopsies (skin, muscle) and in brain, methods
   tie within 0.5 h. Gene set and outside timing, not architecture, decide accuracy.
5. **Cancer.** Nothing supports a cancer claim. The slides' single-cell contrast is composition. Mouse lung
   tumours keep their clock. In human breast pairs, the pre-set test was UNRESOLVED.
6. **Weak or unstable phase is the outcome for human tumours** with the references and data available here.

## 7. Limits

* **Small timed cohorts.** 10 mice at 4 times; human sets of 10–24 people; gaps below about 0.5 h cannot be
  resolved in liver.
* **References.** The best liver results use the Atger liver reference. No timed human breast reference exists;
  the TCGA test used human epidermis.
* **Timing endpoints.** Collection or draw time, or time of death, not internal phase. TCGA has none.
* **Purity.** The TCGA purity split used a marker-gene proxy.
* **PENN fidelity was not checked against its own reported gain.** PENN 2024 has no public code and was
  reimplemented; it was never run on a dataset where its paper reports beating CYCLOPS, so an implementation
  shortfall cannot be ruled out. The independent 2026 benchmark also places PENN near chance.
* **Compute and tuning were not matched exactly, but the imbalance favours the newer methods.** The slides model
  trained 200 epochs × 3 restarts (median 400 s per 10-fold arm, `timed_objectives/results/droin_v1`); 1,000
  epochs moved its liver results by a median 0.12 h. DCPR trained 20,000 epochs (24 h job limit, one seed) and
  PENN 2024 used layer-wise pre-training plus 300 epochs (five seeds). The simplified loss arms shared the
  slides encoder and budget. No method had a hyperparameter search; the only tuning was the slides model's
  uniformity weight, fitted to slides 22–23 for the reproduction and not used in the benchmarks.
* **Several rules were adapted between runs.** Each stop rule was fixed before its run, but later tests were
  designed after seeing earlier ones. The liver clock_seed arm and the TCGA amendments are the clearest cases.

## 8. Open provenance items

These change no conclusion.

* Faithful DCPR and PENN liver outputs exist only as cluster terminal output (`faithful_methods/results/droin_v1/`
  on the cluster). DCPR has one seed.
* HPC runs have `git_commit: ""` in their `run_config.json` because the cluster copy is not a checkout; code
  hashes identify the versions.
* The training-diagnosis patch (`training_diagnosis_paste.sh` in the project files) was never applied, and its
  real-data confirmation was never run.
* The single-cell attribution outputs (`singlecell_pilot/results/droin_attr_v1/`) were git-ignored on the Mac;
  they are committed on this branch, unchanged.
* The extension branches are not merged into `main`.

## Document status

| Document | Status |
|---|---|
| This file | Current final summary. |
| `slides_reproduction/SLIDE_VALIDATION_REPORT.md` | Current for the reproduction. |
| `NEW_METHODS_PROPOSAL.md` | Proposal of 2026-12-11. Pilots 1 (single-cell) and 2 (muscle) ran; the rest are closed by the stop rule. |
| `extensions/*/README.md` and `*/results/RESULTS.md` | Run records. Their status lines and "Next" sections are superseded by this file. |
| `tcga_paired/README.md`, `tcga_paired/results/RESULTS.md` | Final experiment: design, amendments and result. |
