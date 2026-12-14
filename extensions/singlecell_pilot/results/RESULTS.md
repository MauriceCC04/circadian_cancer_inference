# Single-cell pilot on GSE145197: results (cluster runs, 2026-12-12)

**Runs.** Bocconi HPC, two jobs, code `sc_pilot.py` SHA-256 `b26bdb02…` = commit `801ef75` (the
cluster directory is not a git checkout, so `git_commit` is empty in `run_config.json`). Seed 20261203.
Data: `GSE145197_RAW.tar` SHA-256 `5b35e9a2…`; reference `atger_rhythmic_reference.tsv` `17e732b8…`;
Zhang reference `395f3e37…` (scRitmo 545185b). 9,998 hepatocytes from 10 mice (418–1,703 per mouse)
after the loader's QC. Python 3.11.18.

* `droin_sc_v1`: `--arms slides nb_ref nb_ref_zon` (decides the stop rule).
* `droin_sc_scritmo_v1`: `--arms slides scritmo_ref scritmo_zhang`.

Both jobs refit the slides arm with the same seed and got identical numbers (3.371 h), so the run is
reproducible across envs.

## Verdict under the rule fixed in advance: PARTIAL (5 of 6 checks pass)

| Check (primary arm `nb_ref_zon`, balanced) | Value | Pass |
|---|---|---|
| Per-mouse absolute error ≤ 1.6 h | 0.78 h | yes |
| Per-cell error better than slides, CI < 0 | −2.13 h [−2.38, −1.88], 10/10 mice | yes |
| 90% coverage on simulated cells 0.85–0.95 | 0.899 | yes |
| \|rho\| residual with depth < 0.1 | −0.011 | yes |
| \|rho\| residual with zonation < 0.1 | −0.098 | yes (borderline) |
| ZT6 − ZT0 gap in `half_cycle`, 6 ± 1.5 h | 10.9 h | **no** |

## Balanced design (10 mice, leave one mouse out)

| Arm | Clock genes in input | Mouse error, absolute (h) | Mouse error, registered (h) | Cell error (h) |
|---|---|---|---|---|
| slides | yes (15) | – | 3.37 | 4.60 |
| nb_ref | no | **0.76** | 0.89 | 2.46 |
| nb_ref_zon | no | 0.78 | 0.90 | 2.47 |
| scritmo_ref (official code) | no | 0.84 | 1.02 | 2.68 |
| scritmo_zhang (official, as published) | yes (Zhang core clock) | 2.18 | 3.22 | 4.53 |

* **No Droin label enters the absolute score.** Genes, phases and amplitudes come from the Atger bulk
  liver reference; the mesor and dispersion are fitted by EM on the training mice's cells without
  times. Earlier best on these mice: 1.28 h (anchored pseudobulk, 10 clock genes,
  `../timed_objectives/results/droin_anchored_v1`), 1.7 h (CYCLOPS on random pools, `droin_v1`).
* **Two implementations agree.** Our NB code (0.76 h) and the official scRitmo (0.84 h) use the same
  genes and phases and land within 0.1 h.
* **Remaining error is per-mouse, not per-cell.** ZT0, ZT6 and ZT12 mice read within 0.1–0.7 h except
  ZT00A (1.6 h early, the same mouse that was the outlier in every earlier liver arm). Both ZT18 mice
  read about 2 h early (20.0 h and 19.7 h), which points at a reference–dataset mismatch in the late
  night rather than at single mice.
* **Bunched mice are spaced correctly when the training cohort is balanced.** The two ZT6 and three
  ZT0 held-out mice read 6.7 h apart in the balanced run.

## Per-cell uncertainty and desynchrony (balanced, `nb_ref`)

* **Calibrated on real cells too.** Using each cell's mouse ZT as truth and a normal approximation to
  the posterior, 88% of cells fall inside their nominal 90% interval and 47% inside the 50% interval.
  Mice with a small per-mouse offset reach 0.88–0.95; the ZT18 pair and ZT00A, which carry a mouse-level
  shift, reach 0.74–0.83.
* **Error tracks depth, and the model knows it.** Mean per-cell error falls from 2.9 h in the lowest
  depth quartile to 2.0 h in the highest; the posterior SD falls from 3.2 h to 1.8 h in step. The
  signed residual is not correlated with depth (rho −0.01).
* **No detectable desynchrony between hepatocytes.** Observed per-cell spread (2.7 h) is smaller than
  the spread of cells simulated at one phase (2.9–3.0 h), so `sigma_bio` = 0: at this depth, the cell
  to cell scatter is all count noise.

## Bunched design (ZT0 and ZT6 mice only): spacing fails

| Arm | Mouse error, absolute (h) | ZT6 − ZT0 gap (truth 6 h) |
|---|---|---|
| slides | 3.31 (registered) | −11.2 |
| nb_ref_zon | 2.46 | 10.9 |
| scritmo_ref | 3.20 | −11.2 |
| scritmo_zhang | 1.10 | 8.3 |

ZT0 mice read 20–22 h and ZT6 mice 8–9 h: each group is pushed about 3 h away from the other. Gene
phases and amplitudes are fixed, so the only cohort-learned part is the mesor (and dispersion). Each
cell's posterior is broad (SD about 2.5 h), so EM puts the mesor close to the average expression of
the training cells, and with only two collection times that average is biased toward the mean of
the two phases. This is mechanism (e) again: **when the training cohort is bunched, learning the
mesor from it brings back the assumption that times are spread over the day.** In synthetic data,
where the reference is exact and per-cell information is higher, this did not happen (5.6 h).

## What this establishes

* In mouse liver single cells, a count likelihood with gene rhythms fixed from an independent bulk
  reference recovers collection time to 0.8 h per mouse with no time labels and no clock genes, about
  2.5 h better than the slides pipeline in every mouse and 0.5 h better than the previous best.
* Per-cell phase is calibrated but carries 2–3 h of count noise. Hepatocyte desynchrony is below what
  this assay can detect, so a per-cell phase-dispersion readout cannot support a disruption claim at
  this depth.
* Absolute phase still needs the mesor to come from a cohort whose times are spread over the day, or
  from samples with known times.

Not yet isolated: whether the gain comes from the count likelihood, from single cells rather than
pseudobulk, or from using 100 rhythmic genes instead of 10 clock genes. No null with a shuffled
reference has been run.
