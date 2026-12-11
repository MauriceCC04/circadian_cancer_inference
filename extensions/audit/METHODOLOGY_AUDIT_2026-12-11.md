# Methodology audit, 2026-12-11

**Scope:** read-only. Local repo `circadian_cancer_inference_publish`, branch `claude/faithful-dcpr-penn` at `1e5fe8c`, plus the saved outputs under `extensions/*/results/`. No result files were changed.

**Verdict:** I found no bug that changes any number. The shared code that every result passes through checks out. The convergence at about 1.3–2 h has a measurable cause in the data. It is not a shared defect.

## 1. Why every good method lands at about 1.3–2 h

* **One mouse is early in every method family.** GSM4308343 (ZT00A) is read 3–4 h early (about ZT20) by:
  * Atger anchoring (−4.2 h)
  * anchor-then-expand on non-clock genes (−2.8 to −4.1 h)
  * the clock-panel cosine model (−4.3 h)
  * CYCLOPS on random pools (−3.5 h)

  These methods share no genes, normalisation or alignment. The only inputs they share are the cells and the labels. A label swap would show up as a 6 h or 12 h error, not a 4 h one.
* **Floor calibration.** I simulated a perfect phase readout of 10 mice under the same 3/2/3/2 LOMO registration. If each animal's true time scatters around its scheduled ZT with an SD of 1.5 h, the MAE is 1.26 h. With an SD of 2 h it is 1.69 h. The observed best of 1.28 h is that floor. With 10 mice, gaps between methods below about 0.5 h cannot be resolved.
* **KNN + CYCLOPS at 2.8–3.7 h is two-cluster warping.** Per-mouse signed errors alternate (ZT0 −2.6, ZT6 +3.7, ZT12 −2.7, ZT18 +4.5 h). The model maps {ZT18, ZT0} to one angle and {ZT6, ZT12} to the opposite one. Under the same registration, that exact warp scores 3.24 h.
* **Collapsed models score 12 h, not 6 h.** If every mouse gets the same angle, the leave-one-out registration predicts the mean of the other nine mice's times. In this design that mean points opposite the held-out mouse, so the error is exactly 12.0 h. This explains cosine_l1/KNN at 11.5 h and distance_preserving at 8–11 h. Their nulls are also about 11 h, so the p-values are right. Describe these arms as "collapsed", not "at chance".

## 2. Verified correct

| Component | How it was checked |
|---|---|
| GSM → mouse → ZT (`cells.read_droin`, same as `validate_timed_hepatocytes.py`) | The loader requires the archive file name `GSM{n}_UMI_tab_{title}`, which ties each GSM to its title. Independent label-free check: Atger-anchored phases (no labels used) match the labels with a constant offset of −0.12 h. Every relabelling by rotation or reflection scores 5.3–10.7 h instead of 1.28 h. |
| Atger reference (`build_reference.py`) | a = cos and b = sin coefficients, peak = atan2(b, a). log2 is converted to ln, matching Droin's ln scale. Peak order NR1D1 7.1 < NR1D2 9.7 < DBP 10.2 < CRY2 12.1 < PER1 12.9 < PER2 14.7 < CRY1 19.2 < NFIL3 21.8 < ARNTL 22.2 < CLOCK 23.4 is the canonical mouse-liver order. A synthetic a/b swap moves the error from 0.36 h to 5.7 h, so the anchored pipeline would expose a sign error. |
| Gene casing | Everything is upper-cased, BMAL1 → ARNTL, in Droin, Atger and human. |
| `circ_err_hours`, `register`, hour/radian conversions | All recomputed independently. Collapse gives 12 h, random angles 5.99 h, perfect angles 0 h. The registration uses only training mice. |
| LOMO isolation | Screening, levels, the anchored theta, PCA order and lambda choice all use training mice only (benchmark, expand, prior, donorscreen). KNN and random pools stay inside one mouse. |
| Permutation nulls | Unsupervised arms reuse label-free folds and repeat the registration for each permutation, which is valid. Anchored, prior and expand predictions use no labels, so permuting the scoring labels is valid. Human nulls permute times within subject. |
| Saved numbers | Every MAE in droin_v1, droin_clock_seeds_v1, droin_epochs1000_v1 and human_timed_v2 was recomputed from the per-mouse or per-sample TSVs. The largest difference is 4e-15. |
| Shared code drift | `cells.py`, `features.py`, `objectives.py` and `register` have not changed in substance since 4848105 (Dec 10). `census_cyclops/model.py` has not changed since Dec 8. Every extension run used the same core. |
| Human loaders | Title regexes for epidermis and dermis (with the space). parse_clock handles "600" → 6, "0" → 0 and "1800" → 18. 79 samples, 20 men, hours {0, 6, 12, 18}. No per-hour bias. |
| Tests | 20 of 20 pass, and they are known-answer tests (finite-difference gradients, registration recovery, synthetic recovery, reference-builder peak), not just runs. In addition, a full CYCLOPS arm on synthetic data gives 0.44 h with true labels and 4.7 h (p = 0.29) with shuffled labels. |

## 3. Confirmed defects (none change results)

1. **Provenance on the HPC.** `extensions/timed_objectives/benchmark.py:227-231`: on the non-git cluster copy, `git rev-parse` fails without raising, so every `droin_*` run_config records `git_commit: ""` and `git_dirty_in_extension: false`. The RESULTS notes name the commit by hand. Fix: check `returncode`, and record a SHA-256 of the code files used.
2. **The baseline folder has uncommitted changes.** `slides_reproduction/df.rds`, `results.rds` and `MANIFEST.txt` were overwritten on Dec 11 at 11:08 by a TCGAbiolinks query (7 → 31 TCGA files). `Wed_Dec__9_05_40_01_2026_26.tar.gz` is truncated (gzip unexpected EOF). No analysis code reads these files. Restore them with `git checkout --` or move them out of the baseline folder.

## 4. Interpretation risks (not code bugs)

* **The donorscreen clock-peak check depends on the labels.** `clock_peak_error_hours` uses phases registered with the training labels, so for the `donor` arm it is not label-free evidence. The faithful_methods version aligns on clock genes alone and is label-free.
* **prior.py normalises differently.** Its pseudobulk depth is the sum over kept genes, not over the whole transcriptome. This adds a small per-mouse constant and is unlikely to matter.
* **Human pooled and cross designs leak a little.** They include the target man's other-tissue biopsies, as the RESULTS note already says.

## 5. Unresolved

* **The GEO record page itself.** It returned a CAPTCHA, so I relied on the archive file names and the label-free anchoring check.
* **The cluster copy vs the repo.** I can't reach the cluster to compare them.
* **Faithful DCPR/PENN outputs on GSE145197.** They are not in the local repo (only `synthetic_pilot`), so I couldn't recompute their "chance" result.
* **Why ZT00A is early.** It could be a late-night sacrifice, biology, or QC. Checking its depth, cell count and zonation mix on the cluster would settle it.

## 6. Trustworthy results

1. **Mouse liver collection time is recoverable label-free.** Atger-anchored pseudobulk: 1.28 h, offset −0.1 h, p 0.001 (`droin_anchored_v1`). This is close to the animal-level floor.
2. **On the clock panel, a simple model matches or beats CYCLOPS.** Cosine model on random pools 1.52 h. CYCLOPS with random pools 1.75 h. KNN minibulks make CYCLOPS worse (2.9–3.1 h) through two-cluster warping.
3. **Learned models cannot measure phase concentration.** In half_cycle (truth 6 h) the uniformity loss put ZT0 and ZT6 10.5–11.9 h apart. Fixed-amplitude anchoring keeps the gap.
4. **Reference-free screens on liver single cells are at chance.** Zonation, composition and ribosomal axes dominate.
5. **Clock-seeded non-clock genes carry time.** 1.75–1.83 h at every read level, 55% Atger-rhythmic vs 18% of candidates. They tie CYCLOPS on random pools and beat it only against KNN.
6. **Human skin.** All methods score about 1.9–2.1 h in epidermis and 2.4–3.2 h in dermis. The cross-tissue offset is about 2 h. Same-biopsy pairs have an SD of about 2.6 h. The liver gain of the seeded method does not replicate.
7. **The floor is a design limit.** On 10 mice at 4 ZTs, any new method needs a bigger cohort or finer sampling to show gains below about 0.5 h.

Sanity script: `audit/sanity_checks.py` (synthetic, runs in about 2 min). It needs `extensions/timed_objectives` on the path.
