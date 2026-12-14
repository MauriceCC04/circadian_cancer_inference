# Knockout control: does the reference-anchored readout drop when the clock is truly lost?

Status: **design and stop rule fixed on 2026-12-12, after reading the GEO sample metadata and before
any expression value was loaded.** Do not edit the rule after the first run.

## Why

The lung pilot found that Kras tumours keep the same clock amplitude (kappa) as the remaining lung.
"Same kappa" only means "intact clock" if kappa falls when the clock is gone. This control checks
that in liver, where whole-body knockouts with no functional clock were profiled around the day.

## Data (from the GEO series matrices, `slides_reproduction/data/knockout_control/GEO_SUMMARY.txt`)

* **GSE135898** (Weger et al. 2021 *PNAS*): liver RNA-seq (HiSeq 2500), 12:12 LD, ZT0–20 every 4 h,
  two time series per group, males aged 12–16 weeks. 96 samples, raw counts in
  `GSE135898_counts_v4.txt.gz`. Eight groups of 12: Bmal1 KO and its WT, Cry1/2 double KO and its
  WT, each under ad libitum (AL) and night-restricted feeding (RF, food in the dark phase from four
  days before sampling).
* **GSE135875** (same study): Hlf/Dbp/Tef triple KO and WT, AL, 24 samples
  (`GSE135875_countData_tripleKO.txt.gz`). The clock still runs in this knockout and only the PAR bZip
  output arm is removed, so it is a secondary arm.
* **Reference:** `../timed_objectives/atger_rhythmic_reference.tsv`, built from Atger et al. 2015 WT
  ad libitum liver (exon signal, ZT0–22 every 2 h, series a–d; GSE73554).
* **Overlap check (metadata).** The two studies come from the same lab, but they have no GSM,
  BioSample or SRA experiment in common: Weger's samples are GSM4036990–GSM4037562 (2019) and
  Atger's are GSM1897722 onward (2015). The Atger Bmal1 KO samples (RF only) are not part of the
  reference. After loading, the run also confirms that no Weger WT sample is a near-copy of an Atger
  sample (expression correlation).

## Model

`../lung_tumour_pilot/bulk_model.py`, the negative-binomial version, on raw counts with
median-of-ratios size factors. Per group, with known ZT: gene baselines, amplitude scale kappa
(1 = Atger amplitude) and phase shift d (full day). Then a gene-rotation null (1,000 draws) and a
leave-one-sample-out phase readout. Each sample is a separate mouse.

* **Primary genes:** the 40 Atger genes with the highest partial R², with mean count ≥ 20 in the WT AL
  group. Clock genes are included, as in the lung pilot.
* **Clock-only set:** the CCD panel genes (Arntl, Npas2, Clock, Cry1, Cry2, Nr1d1, Nr1d2, Per1, Per2,
  Per3, Dbp, Tef) present in the Atger reference. Genes deleted in a group are dropped from that
  group's fit: Arntl in Bmal1 KO, Cry1 and Cry2 in Cry1/2 KO, Dbp and Tef in the triple KO.
* **Bootstrap:** samples resampled within ZT (two mice per ZT per group), 1,000 draws.

## Stop rule (fixed before loading expression)

| Gate | Pass if | If it fails |
|---|---|---|
| W. Reference transfers: WT AL (Bmal1 and Cry WT groups, each) | kappa ≥ 0.3, rotation p < 0.05, \|d\| ≤ 3 h, median leave-one-out phase error ≤ 2 h | **STOP.** The control cannot be read. |
| K. Clock loss is detected (primary genes, AL) | kappa_KO / kappa_WT ≤ 0.5 with 95% upper bound < 0.75, for **both** Bmal1 KO and Cry1/2 KO | The readout does not detect clock loss. "Similar kappa" in the lung pilot then says nothing about clock integrity. |

Secondary readouts. These are reported but do not decide anything.

* **Feeding rescue (RF).** Night-restricted feeding drives rhythms in many liver genes without a
  clock. The KO/WT kappa ratio under RF is reported for the primary and the clock-only sets. If the
  primary ratio recovers under RF and the clock-only ratio does not, multi-gene kappa reads "any
  rhythm", and only the clock-only set reads "clock". The lung pilot's clock-only ratio (0.94) is
  then the one to quote.
* **Phase readout in KO:** posterior SD and error. These should be broad and near chance when the
  clock is gone.
* **Triple KO** (clock intact, outputs removed): kappa ratio for the primary and the clock-only
  sets.

## Running it

```bash
bash extensions/knockout_control/fetch_geo_metadata.sh   # done 2026-12-12
bash extensions/knockout_control/fetch_data.sh           # about 4 MB of counts
python extensions/knockout_control/ko_control.py --out extensions/knockout_control/results/weger_v1
```
