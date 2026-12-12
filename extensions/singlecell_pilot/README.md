# Single-cell pilot: reference-anchored count model vs the frozen slides pipeline (GSE145197 liver)

Proposal pilot 1 in [`../NEW_METHODS_PROPOSAL.md`](../NEW_METHODS_PROPOSAL.md). Status: **first real run
done (2026-12-12): PARTIAL, 5 of 6 checks pass; 0.78 h per mouse with no labels, spacing fails when the
training mice are bunched.** See [`results/RESULTS.md`](results/RESULTS.md). The stop rule below was
fixed before that run and has not been edited.

## Question

Can a per-cell count likelihood with gene rhythms fixed from an independent reference (the scRitmo
design) recover collection time in single mouse hepatocytes better than the slides pipeline, with
calibrated per-cell uncertainty that is not explained by sequencing depth or lobule position? If yes,
the per-cell spread can be split into technical noise and biological desynchrony, which is the
quantity a tumour–normal "clock disruption" claim needs. If no, single-cell disruption claims cannot
be tested with this assay and the project stays at pseudobulk.

It targets failure mechanisms (a), (c) and (e) from the proposal: spacing is fixed by the reference
rather than learned from four collection times, there is no KNN pooling or uniformity loss, and the
reference keeps bunched mice from being pushed apart. It does not address (g): the gain, if any,
comes from prior knowledge (the Atger bulk liver time course), not from the cells.

## Design

* **Data.** GSE145197 (Droin et al. 2021), 10 mice, ZT0/6/12/18, every QC-passing hepatocyte (the
  earlier liver runs capped each mouse at 500 cells; `--cap` restores that). Same archive and loader
  (`../timed_objectives/cells.py`) as the earlier liver runs.
* **Splits.** Leave one mouse out. Reference genes, mesor, dispersion, zonation slopes, the slides
  encoder and the registration (rotation and reflection) are learned on the nine training mice only.
  KNN minibulks for the slides arm are built within mouse.
* **Reference.** `../timed_objectives/atger_rhythmic_reference.tsv` (Atger et al. bulk liver, 1,438
  genes with cosinor a, b in ln units). Per fold, the top 100 by partial R² that are detected in ≥ 5%
  of training cells, after removing the 15-gene clock panel, all 25 `HELD_OUT_CLOCK` names and the
  zonation landmarks. **No core clock gene enters the count-model arms**, so the clock genes stay free
  for later validation.
* **Zonation coordinate.** Mean log-normalised pericentral minus periportal landmarks (GLUL, CYP2E1,
  OAT, ... vs CYP2F2, HAL, SDS, ...), standardised over cells. Landmarks with Atger partial R² ≥ 0.3
  are dropped at run time, because a rhythmic landmark would leak time into the covariate. No labels
  are used.

| Arm | What it is | Inputs |
|---|---|---|
| `slides` | Frozen slides pipeline: clock panel, KNN k = 50 within mouse, CYCLOPS with uniformity loss (`objectives.FitConfig` defaults, 200 epochs, 3 restarts). Mouse phase = circular mean of its pools; cell phase = encoder on single cells. | 15 clock genes, registration from training mice |
| `nb_ref` | Negative-binomial likelihood per cell, `log mu = log depth + m_g + a_g cos t + b_g sin t`, uniform prior on a 96-point grid. a, b fixed at the reference (amplitude too); m_g and dispersion by EM on training cells with phase integrated out. | 100 reference genes, no labels |
| `nb_ref_zon` | `nb_ref` plus a per-gene zonation slope. **Primary arm for the stop rule.** | same + zonation coordinate |
| `scritmo_ref` | Official scRitmo (`scritmo.ml.Scritmo`, `fix_phase=True`), same Atger genes and phases; it learns mesor, amplitude and dispersion on training cells, then `predict`. | same as `nb_ref` |
| `scritmo_zhang` | Official scRitmo with its packaged Zhang core-clock reference, as published. Uses clock genes, so it is a comparator, not a clock-free arm. | 15 Zhang genes |

Tempo (Auerbach et al. 2022) is the other single-cell comparator named in the proposal. It is not
wired in: its dependency stack (pyro, specific torch builds) is heavy for the cluster's home quota, and
its reference-phase prior overlaps `scritmo_ref`. Add it only if the count-model arms pass.

## Scores

* **Per-mouse error**, hours: circular mean of the held-out mouse's cell phases vs its ZT. `absolute`
  uses no registration at all (reference arms read ZT directly); `registered` uses rotation and
  reflection learned on the training mice, which is the only score the slides arm has.
* **Per-cell error**, hours: each held-out cell vs its mouse's ZT (registered), averaged per mouse.
* **Calibration** (count-model arms): cells simulated from the fitted model at the held-out mouse's
  depths and zonation with uniform true phases; coverage of the 50% and 90% highest-density sets
  (density at the true phase interpolated on the grid).
* **Desynchrony split:** `sigma_bio = sqrt(sigma_data² − sigma_tech²)`, with `sigma_tech` from cells
  simulated at one phase.
* **Confounding:** Spearman rho of each cell's signed residual with log depth and with zonation.
* **Spacing:** `half_cycle` scenario keeps only the ZT0 and ZT6 mice (five); the predicted ZT6 − ZT0
  gap should be 6 h.
* **Paired differences vs slides** (per-mouse and per-cell), bootstrap over mice (9,999 draws).

## Stop rule (fixed in advance; primary arm `nb_ref_zon`, balanced design)

| Check | Pass if |
|---|---|
| Per-mouse absolute error | ≤ 1.6 h |
| Per-cell error vs slides | mean difference < 0 and 95% CI upper bound < 0 |
| 90% coverage on simulated cells | 0.85–0.95 |
| \|rho\| of residual with depth | < 0.1 |
| \|rho\| of residual with zonation | < 0.1 |
| ZT6 − ZT0 gap in `half_cycle` | 6 ± 1.5 h |

* **CONTINUE** if every check passes: apply the desynchrony split to a within-study malignant vs normal
  single-cell contrast (the proposal's next pilot).
* **STOP** if \|rho\| ≥ 0.2 with depth or zonation, or 90% coverage is off by more than 0.10: per-cell
  phase would be driven by depth or lobule position, or the uncertainty would be miscalibrated, and no
  single-cell disruption claim can be tested with this assay.
* **PARTIAL** otherwise: report which checks failed; no single-cell disruption claim yet.

`sc_pilot.py` writes the verdict to `decision.tsv` and `run_config.json`. The scRitmo arms are
reported next to it but do not enter the rule.

Context for the 1.6 h bar: the earlier anchored estimator on mouse pseudobulks with 10 clock genes
reached 1.28–1.39 h absolute, and one mouse (ZT00A) read 3.3–4.2 h early in every arm
([`../timed_objectives/results/droin_anchored_v1/RESULTS.md`](../timed_objectives/results/droin_anchored_v1/RESULTS.md)).
That estimator failed on single cells (all cells at one phase). Here the bar is set a little looser
because the count model uses no clock genes.

## Synthetic checks (container, 2026-12-12)

`python extensions/singlecell_pilot/sc_pilot.py --source synthetic --slides-epochs 40 --scritmo-epochs 60 --n-sim 300`
(`clockfree.synthetic_inputs`: 10 synthetic mice at four times, variable depth, a nuisance expression axis standing in for zonation, reference phases perturbed by 1 h noise; 9.6 min on 4 CPUs).

| Scenario | Arm | Mouse error, abs (h) | Cell error (h) | 90% cover | ZT6−ZT0 gap (h) |
|---|---|---|---|---|---|
| balanced | slides | 0.46 (registered) | 2.31 | – | – |
| balanced | nb_ref_zon | 0.18 | 1.68 | 0.90 | – |
| balanced | scritmo_ref | 0.18 | 1.66 | – | – |
| balanced | scritmo_zhang | 0.38 | 2.62 | – | – |
| half_cycle | slides | 3.39 (registered) | 4.17 | – | −10.8 |
| half_cycle | nb_ref_zon | 0.23 | 1.70 | 0.91 | 5.6 |
| half_cycle | scritmo_ref | 1.22 | 2.32 | – | 8.4 |

The synthetic verdict is CONTINUE, which only shows the code does what it should when the model is
true. Two things learned on the way:

* **Learning the mesor or a shared amplitude from bunched cells pushes them apart.** With mesor from
  cohort means the ZT0–ZT6 gap was 10.8 h; with an amplitude scan it was 8.8 h. Fixing the amplitude
  at the reference and fitting only the mesor by EM gives 5.6 h. Official scRitmo learns the amplitude
  and shows the same drift (8.4 h). This is mechanism (e) in a model with fixed phases, so a
  reference fixes phase order but not spacing unless amplitude is fixed too. `--fit-amplitude` turns
  the scan back on for comparison.
* **Coverage needs the grid handled carefully.** Counting the true phase's grid cell into the
  highest-density set over-covered the 50% level (0.60); interpolating the density at the true phase
  gives 0.47–0.49 at 50% and 0.89–0.90 at 90% over three seeds.

Tests: `python -m unittest discover -s extensions/singlecell_pilot/tests` (spacing on bunched mice,
calibration, orientation helper).

## Running it

Data: the GSE145197 archive already used by `../timed_objectives` at
`slides_reproduction/data/GSE145197/GSE145197_RAW.tar` (download line in
`../timed_objectives/run_array.slurm`).

Two jobs. The first decides the stop rule and runs in the existing `faithful` env. The second adds
official scRitmo and needs its own env (Python ≥ 3.11, torch). Installing scRitmo with plain pip pulls
the CUDA build of torch (about 6 GB), so the env below installs the CPU build first (about 1.5 GB in
all). Check the home quota before creating it.

```bash
# on the cluster, in ~/buffa_timed
quota -s; du -sh ~/.conda ~/.cache ~/buffa_* 2>/dev/null | sort -h
conda clean -a -y; pip cache purge          # frees package caches if the quota is tight

# job 1: core arms (decides the stop rule)
mkdir -p logs
sbatch --account="$(whoami)" --partition=stud --qos=stud --job-name=sc_core \
  --cpus-per-task=4 --mem=16G --time=03:00:00 \
  --output=logs/%x_%j.out --error=logs/%x_%j.err \
  extensions/singlecell_pilot/run_sc.slurm --arms slides nb_ref nb_ref_zon \
  --out extensions/singlecell_pilot/results/droin_sc_v1

# job 2: official scRitmo
bash extensions/singlecell_pilot/fetch_scritmo.sh
source /software/miniconda3/etc/profile.d/conda.sh
conda create -y -n scritmo python=3.11
conda activate scritmo
pip install --no-cache-dir torch torchvision --index-url https://download.pytorch.org/whl/cpu
pip install --no-cache-dir -e tools/scritmo
python -c "import scritmo.ml, torch; print('scritmo ok, torch', torch.__version__)"
conda deactivate
sbatch --account="$(whoami)" --partition=stud --qos=stud --job-name=sc_scritmo \
  --export=ALL,CONDA_ENV=scritmo --cpus-per-task=8 --mem=24G --time=12:00:00 \
  --output=logs/%x_%j.out --error=logs/%x_%j.err \
  extensions/singlecell_pilot/run_sc.slurm --arms slides scritmo_ref scritmo_zhang \
  --out extensions/singlecell_pilot/results/droin_sc_scritmo_v1
```

Both jobs refit the slides arm with the same seed, so the two `slides` rows double as a
reproducibility check. Expected runtime: job 1 under an hour, job 2 three to five hours (scRitmo
trains 300 epochs on up to 8,000 training cells per fold, 15 folds per arm).

Outputs per run: `per_mouse.tsv`, `per_cell.tsv.gz`, `summary.tsv`, `paired.tsv`, `decision.tsv`,
`run_config.json` (git commit, command, SHA-256 of code and data, zonation landmarks kept, verdict).
