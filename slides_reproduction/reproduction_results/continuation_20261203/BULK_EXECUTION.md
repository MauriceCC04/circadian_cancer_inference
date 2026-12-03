# Fresh bulk execution, 3 December 2026

## Evidence and execution

The paired TCGA-BRCA workflow was executed again from the current consolidated
implementation, using the canonical committed biological TPM matrix. This is a
real biological rerun. No historical numerical result was substituted for a
fresh calculation. The output directory is `bulk/` beside this report.

The input contains 18 genes and 232 barcodes: 113 adjacent-normal and 119
primary-tumor samples from 113 paired patients. Its SHA-256 is
`1a274ed2a4b74f8df3e79d434f251207be6ca7118649a84712c728c06cf0aa4a`.
Sorted full-barcode selection supplies one sample per condition and patient;
four patients have multiple tumor candidates. All 36 candidate combinations
were executed. The canonical input hash, actual source hashes, target hashes,
seed, bootstrap settings and completion time are in
`bulk/bulk_execution_manifest.json`.

The 17-gene panel excludes TIPIN and matches the plotted bulk labels. The
18-gene textual panel is a separate sensitivity. Methods remain fixed:
`log2(TPM+1)`, paired t/Wilcoxon tests with BH correction over the selected
panel, Spearman correlation, 200 paired-patient bootstrap resamples (seed 321),
average-linkage clustering using `1-rho`, and separate gene-standardized PCA
within normal and tumor. Centered-only PCA is an additional declared
sensitivity. No panel or aliquot was selected to improve slide agreement.

## Fresh numerical results

| Quantity | Slide target | Re-executed result |
|---|---:|---:|
| Paired patients | 113 | 113 |
| Wilcoxon BH q<0.05, 17 genes | 12/17 | 11/17 default; 11-12/17 over 36 choices |
| Wilcoxon BH q<0.05, textual 18 genes | Panel ambiguously stated | 12/18 default; 12-13/18 over 36 choices |
| CSNK1E mean paired log2 difference | -0.17 | -0.128083324 |
| CSNK1E Wilcoxon BH q, 17 genes | <0.01 | 0.051887432 |
| CSNK1E q range, 17 genes | Unreported | 0.023088891-0.124443395 |
| RORB mean paired log2 difference | -0.74 | -0.220054075 |
| RORB Wilcoxon BH q, 17 genes | <0.01 | 0.014902292 |
| Normal PC1/PC2, 17 genes | 34.5%/21.9% | 34.285531%/22.105922% |
| Tumor PC1/PC2, 17 genes | 34.9%/14.8% | 33.815723%/10.817021% |
| Ten highlighted correlation-change signs | Ten printed signs | 10/10 agree in the paired subset |
| Slide PC1 loading-order Spearman agreement | Numeric loadings unavailable | Normal0.463235; tumor0.867647 |

CSNK1E passes q<0.05 in 11/36 choices for the 17-gene panel and 15/36 for
the 18-gene panel. Neither panel reaches the printed q<0.01 under any available
choice. RORB's effect remains between -0.220054 and -0.183851, and its 17-gene q
remains above 0.01 throughout. No combination reproduces both tumor PCA
percentages at their displayed precision under either fixed panel and either
standardized or centered-only PCA. None of the 15 visible slide 6 mean effects
matches to the displayed two decimals under the default selection.

The direct-PDF review independently reconfirmed all 30 printed normal/tumor/delta
values for the ten slide 7 correlation pairs and both slide 9 loading-order
lists. The saved existing target transcriptions required no changes. The
paired-subset signs establish directional agreement only: slide 7 labels 1,113
tumors, while this analysis uses 113. Slide 8 explicitly identifies Spearman
correlation; slide 7 does not identify its coefficient type and contains a
different printed matrix. Its precise correlation values therefore also have
a method-comparability uncertainty.

## Full BRCA and CRC remain blocked

The current remote-main tree at
`27a48b6a4be003761755a706cefd7951f5237c5d` contains 232 GDC cache files, all
under TCGA-BRCA, and one compact expression matrix, the paired input above.
It does not contain a full BRCA matrix or COAD/READ expression exports. No
complete full-cohort output checkpoint was recovered in this continuation.
A bounded additional historical-branch connector retrieval stalled and was
aborted without returning evidence. This technical failure does not prove
that no checkpoint exists in all past Git objects or on the user's Mac.

The independently saved `environment/network_access.json` records the current
network-access check. The biological runner itself does not query the network;
its status output was corrected to state only that the required matrix flags
were not supplied, avoiding the earlier hardcoded HTTP 403 claim on every run.
Full-cohort BRCA and CRC are explicitly `blocked_missing_input` in
`bulk/execution_status.json`.

The deck is internally inconsistent: slide 4 reports 1,111 BRCA tumors while
slides 7-8 report 1,113. The brief's historical CRC result (108/135 directions,
rank correlation about 0.83) is not newly verified here. CRC 51-per-group identity
is not established by that count. Combining TCGA-COAD and READ remains a
declared reconstruction pending complete data and cohort provenance.

## Outputs and reproduction command

`bulk/` contains full per-gene tests, aliquot selections and sensitivities,
all 36 scenario-specific tests/PCA results, paired correlation bootstrap tables,
complete correlation matrices and linkage tables, PCA scores/loadings/variance,
all slide comparisons, six figures, and a compact `bulk_summary.json`.
The 17-gene heatmap and PCA/loading figure were visually inspected: labels and
panels are complete and legible. No new synthetic evidence is presented as a
biological bulk result.

From the existing repository checkout on
`reproduction/census-execution-20261203`, with the documented Python environment
active:

```bash
cd slides_reproduction
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python execute_bulk_reproduction.py \
  --out reproduction_results/continuation_20261203/bulk
```

The fresh execution confirms differences in circadian-associated bulk-gene
expression/coexpression and leaves several exact slide statistics unrecovered.
It supplies no circadian timing, rhythmicity, synchronization or
malignant-cell-specific clock-function evidence. Full BRCA and CRC numerical
closure still requires their actual expression inputs and provenance.
