# What produces the single-cell gain? Attribution and shuffled-reference null (GSE145197)

Follow-up to the single-cell pilot (`results/RESULTS.md`, run `droin_sc_v1`). There, a negative-binomial
model with gene rhythms fixed from the Atger bulk liver reference (`nb_ref`, 100 non-clock genes) read
held-out mice to 0.76 h with no time labels, against 3.37 h for the frozen slides pipeline. Three things
changed at once between the two arms: the genes (100 reference genes vs the 15-gene clock panel), the
model (fixed-rhythm count likelihood vs CYCLOPS with the uniformity loss on KNN minibulks) and the unit
(single cells vs minibulks). This run varies one factor at a time against `nb_ref` and adds a null in
which the reference phases are shuffled.

Written and committed before the first run on the real data. Code: `attribution.py`. Same data, QC,
seed (20261203), leave-one-mouse-out folds, gene selection rule and scoring as `sc_pilot.py`.

## Arms (balanced design, 10 mice, leave one mouse out)

| Arm | Differs from `nb_ref` in | Question |
|---|---|---|
| `slides` | everything (the frozen baseline, refit as in `droin_sc_v1`) | reproduces 3.37 h |
| `nb_ref` | – (100 top Atger genes, clock genes excluded, fixed amplitude, EM mesor, per cell) | reproduces 0.76 h |
| `nb_clock` | genes: the clock-panel genes present in the Atger reference and detected in ≥ 1% of training cells (the loader's threshold; up to 10) | is the gain the gene set or the model? |
| `nb_top10` | genes: top 10 non-clock Atger genes | gene number vs clock identity |
| `slides_ref` | model: slides pipeline (KNN k = 50 within mouse, CYCLOPS + uniformity) on the 100 `nb_ref` genes | is the gain the model, given the genes? |
| `nb_pseudobulk` | unit: one pseudobulk per mouse (summed counts), mesor and dispersion by EM on the 9 training pseudobulks | single cells vs pseudobulk |
| `gauss_pseudobulk` | likelihood: Gaussian on ln(CP10k + 1) of the same pseudobulks, mesor and per-gene variance (shrunk halfway to the median) by EM with the NB arm's budget of 11 steps | count likelihood vs Gaussian |
| `nb_fitamp` | amplitude: shared scale scanned (0.5–1.5) by marginal likelihood | does learning amplitude cost accuracy? |
| `nb_cohortmean` | mesor: training cohort mean (no EM) | mechanism (e) on a balanced cohort |

`nb_ref` is also refit with two further seeds (EM subsample of training cells) for seed stability.

**Shuffled-reference null.** Each of the 100 genes gets a phase drawn uniformly on the circle and keeps
its reference amplitude; everything data-dependent (mesor and dispersion EM, registration on the
training mice) is repeated in every fold. 100 draws. This asks whether the result depends on the
reference's phase information or would come from any set of rhythmic-amplitude genes.

Synthetic check (`--source synthetic`, before the real run): every arm runs; `nb_ref` 0.20 h absolute,
`slides` 0.45 h registered, three null draws 5.6–6.4 h absolute and 10.5–10.9 h registered. The
Gaussian EM drifts if run to convergence on 9 pseudobulks (2.2 h at 11 steps, 4.2 h at 30), so its step
budget is fixed to the NB arm's. Under the null the registered error exceeds 6 h because predictions
that carry no time information sit near one phase, and leave-one-mouse-out registration then places
the held-out mouse opposite the training mice; the 4 h threshold is unaffected by this.

## Scores

Per-mouse error, absolute (no registration; reference arms only) and registered (rotation and
reflection learned on the training mice), per-cell error (registered, averaged per mouse), ZT6 − ZT0
gap among held-out mice. Paired differences against `nb_ref` per mouse, bootstrap 95% CI over the 10
mice (9,999 draws). A factor is said to matter when the paired per-mouse registered difference has a CI
that excludes 0 and its mean is at least 0.25 h.

## Stop rule (fixed before the run)

Continue (update the consolidated report with the single-cell, lung and knockout results) only if both
hold:

* **N1, the null.** Over the 100 shuffled-reference draws, the median per-mouse error exceeds 4 h on
  both the absolute and the registered readout, and the observed `nb_ref` error is below the null's
  5th percentile on both (empirical p = (1 + #null ≤ observed)/(1 + draws) ≤ 0.05).
* **N2, no clock genes.** `nb_ref` (clock genes excluded at screening, fitting and alignment) reproduces
  the pilot: per-mouse absolute error ≤ 1.6 h and per-cell error better than `slides` with the paired
  CI below 0.

If N1 fails, the gain is not attributable to the reference's phases and the single-cell claim is
withdrawn to "rhythmic-amplitude genes order cells". If N2 fails, the gain needs clock genes and the
clock genes cannot also serve as independent validation. In either case the report is not updated with
the single-cell claim; the attribution table is reported as it is.

## Running it (cluster, from ~/buffa_timed)

```bash
mkdir -p logs
S='--account='"$(whoami)"' --partition=stud --qos=stud --cpus-per-task=4 --mem=16G'
O=extensions/singlecell_pilot/results/droin_attr_v1
a=$(sbatch --parsable $S --time=08:00:00 --job-name=sc_attr --output=logs/%x_%j.out --error=logs/%x_%j.err \
  extensions/singlecell_pilot/run_attr.slurm --mode arms --out $O)
n=$(sbatch --parsable $S --time=08:00:00 --job-name=sc_null --array=0-9 \
  --output=logs/%x_%A_%a.out --error=logs/%x_%A_%a.err \
  extensions/singlecell_pilot/run_attr.slurm --mode null --draws-per-task 10 --out $O)
sbatch $S --time=00:30:00 --job-name=sc_decide --dependency=afterok:$a:$n \
  --output=logs/%x_%j.out --error=logs/%x_%j.err \
  extensions/singlecell_pilot/run_attr.slurm --mode decide --out $O
```

Outputs in `results/droin_attr_v1`: `per_mouse.tsv`, `summary.tsv`, `paired.tsv`, `null_*.tsv`,
`null_summary.tsv`, `decision.tsv`, `run_config*.json` (command, SHA-256 of code and data, seed).

## Result: droin_attr_v1 (cluster, 2026-12-13), verdict STOP under N1

Outputs: `results/droin_attr_v1/` (committed 2026-12-14 from the Mac copy; they had been git-ignored). Code
SHA-256 in `run_config_arms.json` matches `attribution.py` and `sc_pilot.py` at commit 9160166. 9,998 cells,
seed 20261203, 100 shuffled-reference draws.

| Check | Value | Pass |
|---|---|---|
| N1 null median, absolute > 4 h | 6.44 h | yes |
| N1 observed below null 5th percentile, absolute | p 0.0099 (0.76 h; beat all 100 draws) | yes |
| N1 null median, registered > 4 h | **3.69 h** | **no** |
| N1 observed below null 5th percentile, registered | p 0.0099 (0.89 h) | yes |
| N2 nb_ref absolute ≤ 1.6 h without clock genes | 0.76 h | yes |
| N2 per-cell error better than slides, CI < 0 | −2.15 h | yes |

Registered per-mouse error, paired against `nb_ref` (0.89 h), 95% CI over 10 mice:

| Arm | Error (h) | Difference from nb_ref (h) |
|---|---|---|
| slides | 3.37 | +2.48 [+1.82, +3.27] |
| slides_ref (slides pipeline, nb_ref's 100 genes) | 2.88 | +1.99 [+0.14, +4.21] |
| nb_clock (NB model, clock genes) | 5.54 | +4.65 [+3.74, +5.62] |
| nb_top10 | 1.73 | +0.84 [+0.14, +1.63] |
| nb_pseudobulk | 0.89 | +0.00 [−0.08, +0.09] |
| gauss_pseudobulk | 8.79 | +7.90 [+6.67, +9.24] |
| nb_fitamp | 0.73 | −0.16 [−0.28, −0.03] |
| nb_cohortmean | 0.81 | −0.08 [−0.26, +0.08] |

* **The gain needs both the reference genes and the fixed-rhythm model.** The slides pipeline given the same 100
  genes is not significantly better than the slides pipeline on its clock panel (−0.49 h [−2.41, +1.56]), and
  the NB model on clock genes is worse than the slides.
* **Single cells add nothing over one pseudobulk per mouse.** The count likelihood matters only against a
  Gaussian with the same EM budget, which drifts on 9 pseudobulks (see the synthetic note above).
* **Why N1 failed.** With registration learned on the training mice, random-phase genes that keep the Atger
  amplitudes already order mice to a median of 3.69 h. The bar assumed the null would sit near chance. The
  observed error still beat every null draw on both readouts, but under the rule set in advance the single-cell
  claim is restricted to "rhythmic-amplitude genes order cells", and the consolidated report was not updated.
