# Knockout control on Weger 2021 liver: results (container run, 2026-12-12)

**Run of record: `weger_v1`.** Code `ko_control.py` and `bulk_model.py` as committed in `450d895`,
before the run. No changes were made after the run. Seed 20261213; 1,000 rotation-null draws and
1,000 bootstraps for the primary set (200 for the clock-only set). Inputs: `GSE135898_counts_v4.txt.gz`
and `GSE135875_countData_tripleKO.txt.gz`; SHA-256 in `run_config.json` and
`slides_reproduction/data/knockout_control/PROVENANCE_knockout_control.txt`. Reference:
`../timed_objectives/atger_rhythmic_reference.tsv`. All 120 samples matched to GEO (10 groups × 6 ZT × 2
mice). 9 min on one CPU.

## Verdict: PASS (both gates)

| Gate | Value | Pass |
|---|---|---|
| W Bmal1 WT AL | kappa 1.00, rotation p 0.001, shift +0.25 h, median leave-one-out phase error 0.78 h | yes |
| W Cry1/2 WT AL | kappa 1.05, p 0.001, shift +0.25 h, median error 0.78 h | yes |
| K Bmal1 KO / WT (AL) | ratio **0.05** [0.00, 0.05] | yes |
| K Cry1/2 KO / WT (AL) | ratio **0.10** [0.05, 0.10] | yes |

## Group fits (primary set: 40 Atger genes; knocked-out genes dropped per group)

| Group | kappa (primary) | kappa (clock-only) | Shift (h) | Leave-one-out phase error, median (h) | Posterior SD (h) |
|---|---|---|---|---|---|
| Bmal1 WT AL | 1.00 | 1.05 | +0.25 | 0.78 | 0.28 |
| Bmal1 KO AL | 0.05 | 0.05 | – | 7.07 | 4.8 |
| Bmal1 WT RF | 1.00 | 1.05 | +0.25 | 0.82 | 0.27 |
| Bmal1 KO RF | 0.10 | 0.10 | – | 2.73 | 4.1 |
| Cry1/2 WT AL | 1.05 | 1.10 | +0.25 | 0.78 | 0.26 |
| Cry1/2 KO AL | 0.10 | 0.05 | – | 6.00 | flat |
| Cry1/2 WT RF | 1.05 | 1.05 | +0.50 | 0.42 | 0.30 |
| Cry1/2 KO RF | 0.10 | 0.05 | – | 6.00 | flat |
| Hlf/Dbp/Tef WT AL | 0.95 | 1.00 | −0.75 | 0.86 | 0.46 |
| Hlf/Dbp/Tef KO AL | 0.90 | 1.00 | −0.75 | 0.56 | 0.31 |

Shifts in the knockouts are not meaningful (no rhythm to place).

## Secondary readouts

* **Feeding does not rescue kappa.** Under night-restricted feeding, the KO/WT ratio stays at 0.10
  (Bmal1) and 0.10 (Cry1/2) for the primary set, and 0.10 and 0.05 for the clock-only set. For these
  40 genes, kappa reads the clock, not food-driven rhythms. Wild-type kappa does not change with
  feeding (RF/AL ratio 1.00 in both arms).
* **A knockout that removes outputs but keeps the clock keeps kappa.** In the Hlf/Dbp/Tef triple KO,
  the clock runs, and kappa stays at 0.95 of WT [0.90, 1.06] (primary) and 1.00 (clock-only, with Dbp
  and Tef dropped). So kappa does not fall whenever any rhythmic program is perturbed. It falls when
  the core clock is gone.
* **The phase readout goes to chance without a clock.** In Bmal1 and Cry1/2 KO under AL, the
  leave-one-out error is 6–7 h (chance is 6 h) and the posteriors are broad or flat. With a clock,
  every group reads its own ZT to within 0.4–0.9 h. Bmal1 KO under RF reads 2.7 h, with broad
  posteriors (SD 4.1 h). Some food-driven timing may leak into the estimate, but the model reports it
  as very uncertain.

## Caveats

* The rotation null for the knockout groups uses a kappa grid with step 0.1, while the real fit uses
  steps of 0.05. A real kappa of 0.05 can therefore show a small gain that the null cannot match, so
  the knockout p values (0.001–0.06) overstate the evidence for any residual rhythm. They do not
  enter either gate.
* The bootstrap intervals are narrow and lumpy because kappa sits on a 0.05 grid. The KO/WT ratios
  are a factor of 10–20 from the gate threshold, so this does not affect the verdict.
* This is liver. The lung pilot assumes the same behaviour in lung and in tumours.

## What this changes

* The reference-anchored amplitude **does** detect clock loss. In two independent clock knockouts it
  falls to 5–10% of wild type, with and without rhythmic feeding. It stays near 1 when only clock
  outputs are removed.
* Read with that, the lung pilot's result (Kras tumours kappa 0.70 = remaining lung 0.70 under LD,
  ratio 1.00) is evidence that these tumours keep a functioning clock at the bulk level. It is not
  just an insensitive readout. Their possible drop under jetlag (ratio 0.64–0.86, not established)
  is far from the knockout level (0.05–0.10).
