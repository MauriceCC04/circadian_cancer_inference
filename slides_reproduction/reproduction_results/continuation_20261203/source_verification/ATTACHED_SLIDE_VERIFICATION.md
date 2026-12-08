# Independent direct-PDF verification, 3 December 2026

Source: `CronoConfMilanoBuffa(2).pdf`, 28 pages. SHA-256: `d642096fad49149e92a1c67df060e01111bac3fe61b3b7046566ab56a185076c`.

All 28 pages were rendered and visually inspected. Analytical pages were additionally inspected at higher resolution and, for small figures, from native embedded images. Text extraction supplemented visual review. Pages 27-28 contain acknowledgments and promotional material; they contain no missing method appendix.

The repository currently contains a detailed original specification and transcribed target files. Independent transcription of the newly attached PDF agrees with all eight target files identified in `slide_specification.json`. **No numerical or gene-name correction is needed in those existing targets.** The verification JSON hashes have been regenerated from the exact restored repository file bytes. The current specification's source filename points to an earlier `(1).pdf`; the present verification establishes the supplied `(2).pdf` source and hash and its hash matches the original hash recorded in `reproduction_specification/repository_provenance.json`.

## Independently reconfirmed targets

- Slide 5 lists 18 genes while claiming 17. Bulk matrix/PCA labels display 17 excluding TIPIN; core single-cell legends display 17 excluding ARNTL and retaining TIPIN. Legends identify plotted genes, not conclusively training inputs.
- Slide 6 actually displays 15 gene panels. CRY2 and NFIL3 are absent; two disconnected red star annotations appear over blank space. All 15 printed effects and adjusted-test categories match `slide6_de_targets.tsv`.
- All ten slide 7 correlation rows and all 30 printed numbers match the repository. Some printed deltas differ by 0.001 from subtraction of rounded coefficients; preserve the printed values.
- Both slide 9 PC1 loading rankings and all four explained-variance percentages match the repository's targets and the bulk execution script's rank dictionaries.
- Both expanded legends on slide 21 display the same 40 names, including CIART, HNRNPD, KDM5A and SETD1A. ARNTL is absent. The ten additional features implied by the slide 20 claim remain unknown.
- Slide 23's ten rows match the existing n/V/R/p targets. The circular diagram explicitly scales arrow lengths with V; the separate R column remains undefined.
- All 21 slide 25 genes and every visible window segment agree with `slide25_window_targets_approx.tsv`. These are graphical estimates on an apparent 0.5-hour grid, not author-provided numerical windows. Retain at least 0.25-hour reading uncertainty. The same 21 genes are present in both differently ordered panels.

## Cohort and method limits confirmed from the slides

The six numbered single-cell groups total 209,704, comprising 134,563 malignant cells and 75,141 cells across five normal annotations. Pooled normal plots additionally include basal, luminal epithelial and mammary gland epithelial annotations whose raw counts are not printed. **209,704 is therefore a subtotal, not a fully specified Census cohort size.** Matching this subtotal cannot identify cohort membership.

Raw lactocyte and luminal-progenitor counts on slide 15 are 763 and 678; slide 23 uses 734 and 670. Filtering/aggregation sufficient to explain these reductions is not stated. Slide 4 has 1,111 BRCA tumors, while slides 7-8 have 1,113. The two tumor totals are internally inconsistent.

The explicit model information is a unit-circle autoencoder bottleneck, phases as latent angles, Wang-Isola uniformity `log E exp(-t ‖z_i-z_j‖²)`, cosine KNN in circadian expression space, k=50, and replacing each cell with its neighborhood mean. Slide 18 prints `Nk=10000`; its meaning is absent. Temperature, weight, layer dimensions, activations, reconstruction objective, normalization, optimizer, restart procedure, fit scope, neighborhood scope, self inclusion and zero-profile handling are not reported. The full machine-readable list of unreported consequential settings is preserved in the JSON record. Slide 12 does not report architecture dimensions, activations, reconstruction objective, uniformity coefficient, temperature, batch pairing convention, optimizer, epochs, restart rule, training scope, or preprocessing.

Slide 7 does not name its correlation coefficient. Slide 8 explicitly uses Spearman and gives average linkage in the CRC caption. Its BRCA coefficients differ from slide 7; those panels must not be treated as the same matrix. The clustering distance is not stated.

## New graphical check: slide 21 density maxima

Native embedded images permit an independent check of the reported histogram maxima. The histograms have 36 visually recoverable equal-width bins. Bin tops were read at bin centers from the contiguous dominant blue region connected to the baseline, excluding legend patches. The printed y-axis ticks calibrate pixel heights. This yields:

| Population | Maximum density from slide 21 | Approximate density integral | Slide 22 printed maximum |
|---|---:|---:|---:|
| Malignant | 0.57190 | 1.00162 | 0.58 |
| Luminal epithelial | 0.24928 | 1.00067 | 0.23 |

A two-pixel reading allowance is approximately 0.00331 and 0.00144 density units respectively. Integrals near one independently support the 36-bin/density interpretation. The small malignant difference is not exactly explained by conventional two-decimal rounding of 0.5719; the luminal difference is clearly larger than raster reading uncertainty. A distinct estimator, run, or summary could explain either, but the slides do not specify one. They cannot be treated as demonstrated exact agreement.

`slide21_histogram_digitization.tsv` preserves the 72 approximate bin heights. These are **PDF-derived graphical targets**, not recovered phase vectors or a biological model execution. Counts must not be reverse-engineered from them as if exact.

## Interpretation boundaries

The clock-status words arrested, partial and functional are interpretations rather than measurements. Uniform inferred angles do not establish functional clocks; concentrated angles do not establish arrest. The 0-24h axes are angles rescaled to hours without reported external time anchoring. Independent model fits can rotate or reflect their circles. Row-normalized heatmaps show relative per-gene patterns and cannot establish absolute expression or amplitude. Window definitions and trajectory smoothing remain absent. Slide 26 explicitly places timing validation and Tempo/scRitmo benchmarking in future work.

The existing original-specification document can be retained as the canonical slide checklist with this verification record and source hash appended; wholesale retranscription would add duplication without resolving an analytical blocker.
