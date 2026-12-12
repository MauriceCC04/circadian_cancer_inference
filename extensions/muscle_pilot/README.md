# Muscle pilot: the slides baseline against CHIRAL where spacing is identifiable

**Status (2026-12-12):** code and tests committed. Synthetic run passes. Not yet run on the GEO
muscle file. A preview on CHIRAL's packaged copy of the same biopsies is below (label L: a stand-in
matrix, not the GEO file, run in a cloud container). This is pilot 2 of [NEW_METHODS_PROPOSAL.md](../NEW_METHODS_PROPOSAL.md) and idea 1 of
[EXTENSIONS_REPORT.md](../EXTENSIONS_REPORT.md) section 7, with the baseline and the candidate on the
same folds.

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

## Preview (L, not the GEO file)

Input: `Pkg/CHIRAL/Example/Muscle_exon.txt` from naef-lab/CHIRAL `1f78a9a` (Perrin 2018 exon data,
already log-normalised by the CHIRAL authors), Ensembl ids mapped with HGNC, 57 biopsies, 10 men.
Raw input, 6 times, 99 permutations, mean absolute error in hours (every arm p = 0.01):

| Gene set ↓ / method → | slides model | cosine panel | CHIRAL |
|---|---|---|---|
| slides clock panel | 2.98 (seeds 2.97–3.28) | 2.10 | 2.23 |
| CHIRAL's 12 genes | 4.21 | 1.97 | **1.60** (3 seeds identical) |

- Rule A: CHIRAL vs slides −1.39 h [−1.95, −0.83], 10/10 men better → would **continue**.
- Rule B: CHIRAL vs cosine with the slides panel +0.10 h [−0.02, +0.24] → **fails**. On CHIRAL's
  own genes CHIRAL beats the cosine model by −0.38 h [−0.58, −0.21], under the 0.5 h margin.
- The slides model is the worst on both gene sets, so on this design its deficit comes from the
  objective (CYCLOPS + uniformity loss), not from the genes or from having only 4 times.
- At 3 times the cosine panel held up (1.5–2.5 h), the slides model stayed at 3.1–4.1 h.

The GEO file is normalised differently (counts, `log(x + 1)` here), so the official run can differ.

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
