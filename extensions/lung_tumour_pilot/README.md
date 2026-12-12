# Lung tumour pilot: reference-anchored clock readout in Kras lung tumours vs remaining lung

Status: **run on 2026-12-12; both gates pass. Under LD, tumours and remaining lung match in clock
amplitude and phase. Jetlag shifts both by about 8 h, the size of the light advance.** See
[`results/RESULTS.md`](results/RESULTS.md). The design and stop rule below were fixed after reading
the GEO sample metadata and before any expression value was loaded. They have not been edited. Three
bugs were fixed after the first run (metadata parsing, a ±6 h shift grid, the Arntl/Bmal1 name); they
are listed in RESULTS.md, and the superseded outputs are kept.

## Question

In one study, with collection times known, do Kras-driven lung tumours show a weaker or shifted
clock than the remaining lung of the same mice, and does chronic jetlag change either? This is the
first within-study tumour–normal contrast in the project. It sits at the level the design supports:
a pilot with effect sizes, not a test of clock disruption in human cancer.

## Data (checked from the GEO series matrix, see `slides_reproduction/data/lung_tumour/GEO_SUMMARY.txt`)

* **GSE194097** (Pariollaud et al. 2022, *Sci Adv*). Kras^G12D/+^ C57BL/6 mice, 20 weeks after
  lenti-Cre, housed in 12:12 LD or chronic jetlag (8 h advance every 2–3 days), collected at ZT9 or
  ZT21. 32 samples, BGISEQ-500 single-end 50 bp:

  | | ZT9 | ZT21 |
  |---|---|---|
  | LD tumours | 6 | 6 |
  | LD remaining lung | 2 | 2 |
  | CJL tumours | 6 | 6 |
  | CJL remaining lung | 2 | 2 |

  Two mice per time and condition, three tumours each (the series design says three; one figure
  legend in the paper says six). **The metadata do not say which tumours came from which mouse**, and
  one tumour's description repeats "12:12-DARK-1" for replicate 3. Only grouped TPM are on GEO
  (`GSE194097_Pariollaud.grouped.TPM.all.xlsx`); reads are in SRA (PRJNA799045).
* **Reference: GSE54651** (Zhang et al. 2014 atlas), lung RNA-seq, one sample every 6 h from CT22 to
  CT64 in constant darkness. Independent lab, strain C57BL/6, no tumours. The array arm of the same
  atlas (GSE54650, every 2 h) is used only to cross-check reference phases.

## Feasibility verdict

Feasible as a pilot from the 12 MB of processed files; no SRA download needed. Limits that decide
what can be claimed:

* **Two mice per cell of the design.** Lung samples are one per mouse, so lung contrasts rest on 2
  mice per group. Tumours cannot be assigned to mice from the metadata, so tumour-level uncertainty is
  a lower bound (tumours from one mouse are not independent). If X-linked expression (Xist) splits the
  tumours of a group 3/3, that assignment is used and reported.
* **Two collection times, 12 h apart.** Amplitude and phase are identifiable only through the
  reference: genes peak at different times, so a shift moves them differently. A sample's own phase
  is read against baselines learned from other samples with known times.
* **Jetlagged mice have no true internal time.** Their ZT refers to the light schedule on the day of
  collection. Jetlag is a disruption condition, not a timing test.
* **"Remaining lung" carries tumours,** and tumours differ in cell make-up (more epithelium, per the
  paper's CIBERSORTx). Composition can lower a bulk amplitude without any change in the cells' clocks.
* **TPM only.** The likelihood is Gaussian on ln(TPM + 1) with per-gene variance, not the count
  likelihood used for liver cells. At about 20 M reads the reference genes are well above the range
  where this matters.

## Model

`bulk_model.py` holds the count version; `lung_pilot.py` uses the same structure on ln(TPM + 1):

    y_gs = m_gk + kappa_k * (a_g cos(t_s - d_k) + b_g sin(t_s - d_k)) + noise_g

* a_g, b_g: cosinor fit to ln(FPKM + 1) of the Zhang lung time course; CT read as ZT.
* Groups k: tissue (tumour, lung) x light (LD, CJL). Per group, with known ZT: baselines m_gk,
  amplitude scale kappa_k (1 = reference amplitude, 0 = flat) and phase shift d_k (hours, positive =
  later than the reference).
* **Reference genes.** Primary: the 40 genes with the highest cosinor partial R² in Zhang lung,
  expressed (mean TPM ≥ 5) in both tissues of GSE194097. Clock genes are part of this set on purpose:
  the clock state is the object of the question here, not an independent validation set.
  Sensitivity arms: (i) the 12 core clock genes of the clock correlation distance (CCD) panel;
  (ii) the primary set without those 12.
* **Gene-rotation null.** Each reference gene's phase is replaced by a uniform random phase (1,000
  draws) and kappa refitted. p for "the group follows this reference" = fraction of draws with a
  log-likelihood gain at least as large as observed. This repeats every data-dependent step that uses
  the reference.
* **Phase readout.** For each sample, baselines and kappa from the other samples of its group (with
  their ZT), then a posterior over phase on a 96-point grid; d fixed at 0, so phase reads in ZT.
* **Baseline to compare with: the authors' clock correlation distance** (Shilts et al. 2018) on the
  12-gene panel per group, against the Zhang lung correlation pattern.

Uncertainty: lung contrasts resample mice (2 per group, so effectively descriptive); tumour contrasts
resample tumours within ZT (a lower bound) and, separately, genes.

## Stop rule (fixed before loading expression)

| Gate | Pass if | If it fails |
|---|---|---|
| G1. Reference transfers: LD lung | kappa ≥ 0.3, rotation-null p < 0.05, \|d\| ≤ 3 h, and ≥ 3 of 4 LD lung samples read within 3 h of their ZT | **STOP.** The Zhang reference does not describe this dataset's lung; no tumour statement. |
| G2. Tumours follow the reference: LD tumours | rotation-null p < 0.05 | Report "no detectable reference rhythm in tumours". Not evidence of a disrupted clock (composition and purity can cause it). Contrast A not interpreted. |

Contrasts, reported only if G1 passes (A also needs G2):

* **A. Tumour vs lung under LD:** kappa ratio T/L and shift d_T − d_L. "Weaker clock in tumours" is
  claimed only if the ratio's 95% interval is below 1 under both the tumour and the gene bootstrap,
  and the ratio stays below 1 with the 12 CCD genes removed and with only genes rhythmic in at least
  6 of the 12 Zhang tissues (ubiquitous rhythms, less sensitive to composition).
* **B. Jetlag vs LD, per tissue:** kappa and d under nominal ZT. Lung CJL vs lung LD is the positive
  control: if it shows no shift or dampening beyond the null, tumour CJL vs LD is not interpreted as
  disruption.
* **Composition check:** markers for epithelium (Sftpc, Epcam), immune (Ptprc), endothelium (Pecam1),
  fibroblasts (Col1a1). Report each sample's scores and whether kappa differences follow them.

Outcomes: G1 fails = STOP; G1 passes, G2 fails = report as stated; both pass = report A and B with
the stated limits. Under every outcome: no claim about human tumours and no claim beyond this design.

## Running it

```bash
bash extensions/lung_tumour_pilot/fetch_geo_metadata.sh   # done 2026-12-12
bash extensions/lung_tumour_pilot/fetch_data.sh           # about 12 MB
python extensions/lung_tumour_pilot/lung_pilot.py --out extensions/lung_tumour_pilot/results/pariollaud_v1
```

It needs numpy, scipy, pandas and openpyxl; it runs in minutes on a laptop or the login node.
