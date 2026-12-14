# Muscle pilot: the slides baseline against CHIRAL where spacing is identifiable

**Status (2026-12-12):** code and tests committed. First cluster job (821594) failed: the GEO values
are already log2 and were re-logged, and HGNC's BMAL1 had replaced ARNTL. Both fixed in `8362e0e`.
The corrected pilot then ran on the Bocconi cluster from the GEO file (run of record, outputs in
`results/muscle_v1/`; code SHA-256 in its `run_config.json` match commit `8362e0e`) and, independently,
in a cloud container on CHIRAL's packaged copy of the same table. Every MAE agrees within 0.04 h (the
differences are in the trained slides arms only) and the decision is the same. Numbers below are the
cluster run's where they differ in the second decimal.

## Why this dataset

The aim was a dataset that addresses the known failure modes: more collection times, more donors, an
independent timed reference, a route toward the cancer question, and little disk.

| Dataset | Times × units | Fits | Does not fit | Disk |
|---|---|---|---|---|
| **GSE108539 muscle** (Perrin et al. 2018, *eLife*) | **6 times (every 4 h) × 10 men**, 57 biopsies, bulk RNA-seq | 6 times make spacing identifiable (mechanism 1). Repeated measures per man allow leave-one-man-out folds. Human bulk RNA-seq is the closest assay to TCGA. A GTEx/CHIRAL muscle reference exists. Already in `fetch_data.sh` | Not breast. **It is CHIRAL's own example dataset**, so CHIRAL plays at home | ~15 MB |
| GSE145197 liver (current) | 4 times × 10 mice, single cells | Single cells; Atger reference | 4 times; 1.26 h floor | already there |
| GSE112660 / GSE139300 skin (current) | 4 times × 20 men | Two tissues per biopsy | 4 times | already there |
| GSE135898 liver WT / *Bmal1* KO / *Cry1/2* KO (Weger 2021) | 6 times × 2 mice, one sample per mouse | Arrhythmic negative control | No repeated measures per animal, so no animal-level folds | small (bulk) |
| 2025 single-cell liver series (Parse 6 times; 10x multiome 6 times) | 6 times × 1 mouse or a 4-mouse pool | 6 times in single cells | One unit per time: no animal-level folds | large |
| TCGA-BRCA | untimed | The cancer question | No time labels | — |

No public timed **single-cell** series with 6 or more times and more than one animal per time was
found. The KNN step of the slides pipeline can therefore only be retested on GSE145197. This pilot
retests the slides model itself (CYCLOPS + uniformity loss on the clock panel) on bulk biopsies at 6
times. The single-cell candidate (scRitmo-style, proposal pilot 1) stays on GSE145197.

## What runs

Leave one man out. Every arm sees the same folds, and registration (rotation and reflection) is
learned from the training men's biopsy times only (`human_seed.score`, unchanged).

| Arm | What it is | Scope |
|---|---|---|
| `slides` (+ 2 more seeds) | Frozen slides objective on the standardised clock panel | Inductive |
| `clock_panel` | PCA phase + cosine model of the clock panel | Inductive (simple baseline) |
| `clock_seed` | Clock panel seeds the order, 100 non-clock genes read the held-out man | Inductive |
| `chiral_crg` (3 seeds) | Official CHIRAL, defaults, its own 12 clock reference genes | Transductive: all biopsies ordered jointly without labels. Relative order |
| `chiral_panel` | CHIRAL on the slides' clock panel | Matched features with `slides` and `clock_panel` |
| `slides_crg`, `clock_panel_crg` | Slides model and cosine panel on CHIRAL's 12 genes | Completes the algorithm × gene-set grid |

Designs: `all` (6 times), `thin_a` (12:00, 20:00, 04:00), `thin_b` (16:00, 00:00, 08:00). Inputs:
`raw` (primary, as for a single TCGA sample) and `centred` (genes centred within man).

## Stop rule (fixed before the first real run)

Evaluated automatically into `decision.tsv` and the last log line. Raw input, 6 times, paired over the
10 men, bootstrap 95% CI:

- **A. Candidate vs baseline.** CHIRAL (`chiral_crg`) beats `slides` by more than 0.5 h with a CI
  excluding 0 → **continue** with CHIRAL (skin pairs with tissue covariate, then TCGA tumour vs normal).
  Otherwise **stop** the CHIRAL line. If CHIRAL's three seeds span more than 0.5 h, A is reported as
  unstable whatever its sign.
- **B. Algorithm vs gene set.** `chiral_panel` beats `clock_panel` by more than 0.5 h with a CI
  excluding 0 → the algorithm adds something. Otherwise the report's "gene set, not architecture"
  conclusion extends to bulk human muscle.
- **Reported, no decision:** whether each gain also holds at 3 equally spaced times (mechanism 1
  predicts the learned methods lose more than the cosine panel when times are thinned), and the seed
  spread of `slides`.

Caveats to carry into any write-up: CHIRAL was developed with this dataset as its example; CHIRAL is
transductive, so it is compared on relative order with registration learned on training men; the
`chiral_crg` genes and the slides panel overlap but are not identical, which is why B uses `chiral_panel`.

## Result (cluster run of record, `results/muscle_v1/`)

Raw input, mean absolute error in hours, every arm p ≤ 0.001 (999 permutations):

| Gene set ↓ / method → | slides model | cosine panel | CHIRAL |
|---|---|---|---|
| slides clock panel, 6 times | 2.32 (seeds 2.11–2.32) | 1.94 | 2.14 |
| CHIRAL's 12 genes, 6 times | 2.14 | 2.26 | 2.70 (seeds 1.77–2.70) |
| slides clock panel, 3 times (thin_a / thin_b) | 2.56–3.53 / 3.42–3.88 | 1.55 / 2.31 | 1.73 / 2.28 |

clock_seed: 1.84 h at 6 times.

- **Rule A fails, and is unstable.** CHIRAL vs slides +0.44 h [−0.39, +1.34]. One CHIRAL seed lands
  at 2.70 h, the other two at 1.77–1.78 h (range 0.93 h). **Stop the CHIRAL line.**
- **Rule B fails.** With the slides panel, CHIRAL vs cosine +0.19 h [+0.03, +0.39].
- **No method separates at 6 times.** Everything is 1.8–2.3 h; the slides model vs cosine is
  +0.32 h [−0.42, +1.05]. The "gene set, not architecture" conclusion extends to human muscle.
- **Few times hurt the slides model, not the cosine panel.** At 3 equally spaced times the slides
  model is +1.00 h [+0.21, +1.88] (thin_a) and +0.97 h [−0.28, +2.25] (thin_b) worse than the
  cosine panel, against +0.32 h at 6 times. This is in the direction mechanism 1 predicts.
- An earlier preview in this file (CHIRAL 1.60 h vs slides 2.98 h) was wrong: it re-logged
  log2 values and lacked ARNTL. It is withdrawn.

Outputs: `results/muscle_v1/` (cluster). The container replicate is in the project files
(`muscle_pilot_container_run/`).

## Commands

From the repository root on the cluster (`~/buffa_timed`):

```bash
bash extensions/human_transfer/fetch_data.sh      # muscle counts + series matrix (skips files already there)
bash extensions/muscle_pilot/fetch_extra.sh       # HGNC symbol map + CHIRAL.R pinned to 1f78a9a
mkdir -p logs
sbatch --account="$(whoami)" --partition=stud --qos=stud --job-name=muscle \
  --cpus-per-task=4 --mem=8G --time=03:00:00 \
  --output=logs/%x_%j.out --error=logs/%x_%j.err extensions/muscle_pilot/run_muscle.slurm
```

Outputs go to `extensions/muscle_pilot/results/muscle_v1/`: `summary.tsv`, `per_sample.tsv`,
`paired.tsv`, `decision.tsv`, `run_config.json` (git commit with return code checked, SHA-256 of the
code, data and CHIRAL.R).
