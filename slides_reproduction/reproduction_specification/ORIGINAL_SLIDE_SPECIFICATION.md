# Original slide specification: direct visual inspection

Source: `CronoConfMilanoBuffa(1).pdf`, 28 pages, supplied in this conversation. All pages were rendered and visually inspected. Native embedded images were extracted for small tables and legends. Page numbers below use the PDF order. This record transcribes the presentation; it does not endorse its claims or fill unreported parameters silently.

## Immediate clarifications

- Slide 5 says **17** genes but lists **18**. The bulk matrix/loading panels display **17** names, excluding TIPIN. The single-cell curve legends display **17** names, excluding ARNTL and retaining TIPIN. Plot legends establish plotted outputs, not the complete training feature set.
- Slide 20 says **50** genes; both slide 21 curve legends expose the same **40** names. Ten training features remain unidentified if 50 is the actual training count. ARNTL is absent from both legends. Do not invent ten names or infer that the forty plotted genes necessarily constitute the complete training matrix.
- Slide 6 says **12/17** differentially expressed, but the supplied page contains only **15** visible gene plots. The first embedded image has twelve and the second three. CRY2 and NFIL3 plots are absent; two disconnected red star annotations appear where additional panels may previously have been. This is a genuine limitation of the supplied figure, not unreadable text.
- Slide 4 already reports **1,111** TCGA-BRCA tumors; slides 7 and 8 label the full tumor group **1,113**. The presentation itself therefore has a count discrepancy.
- The six explicitly numbered groups in slides 14-16 total **209,704**. They are not the complete set of populations in other plots, which also include basal, luminal epithelial and mammary gland epithelial cells.
- Slide 15 raw counts are 763 lactocytes and 678 luminal progenitors. Slide 23 uses 734 and 670, respectively. Filtering or aggregation could explain the decrease, but it is not documented.
- Slide 23 expressly says the polar **arrow length is proportional to Kuiper V**. Its separate table column **R** is not defined. It must not be equated to arrow length.
- Slide 25 bars are explicitly **high expression phase** windows and triangles are peaks. Its two panels each contain **21 genes**. The bar windows can be graphically recovered; the thresholds and smoothing rule cannot.

## Slide-by-slide original targets

| Slide | Original contents and recoverable specification | Unreported information / interpretation boundary |
|---|---|---|
| 1 | Title: AI, single-cell data and circadian rhythmicity; Francesca Buffa and affiliations. | No analytical target. |
| 2 | Historical AI illustrations (1943 neuron model; 1958 perceptron). | No analytical target. |
| 3 | Big-data illustrations and SRA growth. | No circadian analytical target. |
| 4 | TCGA dataset overview: BRCA 113 normal / 1,111 tumors; COAD 41 / 473; READ 10 / 166. Normal samples marked paired. | No file release, assay processing, exact aliquots, or CRC pairing rule. A count of 51 normal CRC samples does not establish 51 patient pairs. |
| 5 | Textual 18-gene list under a 17-gene title; Anafi 2017, Takahashi 2017 and auxiliary gene references. | A citation to CYCLOPS is not a machine-readable feature-list specification. |
| 6 | TCGA-BRCA, 113 pairs; y-axis `log2(TPM+1)`; paired t and Wilcoxon tests; Benjamini-Hochberg FDR; 12/17 D.E. claimed. Fifteen visible effects and q-value categories saved in `slide6_de_targets.tsv`. | Original expression file, aliquot choice, TPM definition and correction family absent. CRY2/NFIL3 panels absent; no TIPIN panel. |
| 7 | Tumor n=1,113; normal n=113; 17-gene normal/tumor/difference matrices; ten largest changes printed to three decimal places. | Correlation type not printed on this slide; slide 8 explicitly uses Spearman. The exact rounded full matrices and top-ten table need not agree by arithmetic at the last decimal. |
| 8 | BRCA (1,113 tumors/113 normal) and CRC (51 per group) Spearman matrices, separate hierarchical dendrograms, difference matrices ordered by tumor clustering. Footer indicates average linkage. | Distance metric and exact paired/unpaired CRC sample choice not stated. Separate dendrogram order is not a common gene order across panels. |
| 9 | Separate tumor and normal PCA, both n=113. Tumor PC1/PC2 34.9%/14.8%; normal 34.5%/21.9%. PC1 loading rankings saved. | Centering, scaling, cohort selection and objective interpretation not specified. Loading sign is arbitrary; scores do not establish clock disruption. |
| 10 | Census; no collection times. Hypothesis: normal uniform phase means functional clock; cancer phase clustering means disruption. | These are hypotheses, not a validated implication. No release, query, cohort IDs, donor list, disease filter, or normal definition. |
| 11 | Candidate breast/CRC dataset tables and cards, with conflicting accessions/authors and counts. | No statement that one named study equals the actual Census cohort. Corrections below must not be used to replace the Census analysis with Pal. |
| 12 | CYCLOPS circular bottleneck; unit-circle representation; phase is angle. Added Wang-Isola uniformity `log E exp(-t ||z_i-z_j||^2)` to oppose collapse. | No architecture dimensions, activations, reconstruction objective, uniformity coefficient, temperature, batch pairing convention, optimizer, epochs, restart rule, train scope, or preprocessing. |
| 13 | Core-stage malignant and pooled normal-epithelial panels: histogram, polar frequencies, scaled expression curves. Eight named normal subtypes in overlay. Legends have 17 genes (no ARNTL). | Population definitions and fitting jointly/separately not stated; gene plotting versus training distinction unresolved. |
| 14 | Core-stage luminal adaptive secretory precursor N=34,284 and hormone-sensing N=24,923; same three plot types. | No donor composition; no phase anchoring across separately displayed groups. |
| 15 | Core-stage lactocyte N=763 and luminal progenitor N=678; same plots. | Whether zero-panel cells were filtered later is not stated. |
| 16 | Core-stage basal-myoepithelial N=14,493 and malignant N=134,563. | Malignant figure repeats the slide 13 pattern. N is cell count, not independent donors. |
| 17 | Modification 2: cosine-distance KNN in circadian expression space, k=50, replace each cell by mean of its 50 nearest neighbors. | No inclusion/exclusion of self, neighbor pool, per-sample/per-donor restriction, all-zero profile rule, normalization order, tie handling or fewer-than-50 rule. |
| 18 | Core KNN malignant and pooled normal-epithelial plots. Explicit caption `K=50, Nk=10000` for both. | `Nk` undefined: cap on anchors, pool, minibulks or something else cannot be recovered from this slide. |
| 19 | Core KNN hormone-sensing and basal-cell plots. | Counts not printed; separate versus common models unknown. |
| 20 | Modification 3: 50 genes, core plus genes optimized on mammalian normal function. | No complete list, source, optimization criterion, training data or held-out validation. |
| 21 | Expanded KNN malignant and luminal-epithelial plots; 40 visible names in legends. | No full 50-gene list. Histogram maxima estimated graphically differ from slide 22 for luminal epithelium. |
| 22 | Density maxima: malignant .58, basal .36, basal-myoepithelial .35, hormone-sensing .28, luminal epithelial .23, secretory .28. Status labels arrested/partial/functional. | Estimator, bin count, bin origin, bandwidth, fitting run and uncertainty not given; labels are biological interpretations without timing validation. |
| 23 | Ten population n/V/R/p rows; Kuiper V ranking; mean-direction diagram with arrows proportional to V; phase axis labeled hours. | R definition absent; p formula absent. Nominal n counts overlapping minibulks/cells rather than independent biological replicates. No multiple-test procedure stated. Absolute phase origin cannot be learned from unordered snapshots alone. |
| 24 | Malignant, basal, luminal row-normalized heatmaps with scale 0-1; schematic expected clock-gene phase intervals. | Exact row normalization, binning, smoothing and phase registration not stated. This is relative expression per gene, not absolute levels or oscillation amplitude. Schematic is not independently measured timing. |
| 25 | Malignant versus pooled normal-epithelial **21-gene** high-expression windows and peak triangles; 0-24h coordinate. | Window threshold, trajectory estimator and phase alignment not specified. Native bar endpoints support approximately 0.5-hour grid, not exact numerical recovery. Same-gene inference/visualization is circular without held-out tests. |
| 26 | Claims: atlas-scale inference; strongest disruption malignant; functional normal clocks consistent with differentiation hierarchy. Timing validation, Tempo/scRitmo benchmarking and other cancers are **future work**. | These future tasks are not completed analyses to reproduce or reasons to defer the actual Census pipeline. |
| 27 | Institutional/funder acknowledgement montage. | No methods or source accessions. |
| 28 | Degree-program promotional images. | No methods or source accessions. |

## Panel files and graphical quantities

`slide_gene_panels.json` contains exact directly visible names and labels unknown training features. `slide_raw_cell_counts.tsv`, `slide6_de_targets.tsv`, `slide7_top10_correlation_targets.tsv`, `slide9_pca_targets.json`, `slide22_density_targets.tsv`, and `slide23_kuiper_targets.tsv` contain printed quantities.

`slide25_window_targets_approx.tsv` contains every visible segment for all 21 genes in each population. Values were estimated from native raster bar positions against the 0/3/6/.../24-hour ticks and rounded to the visible 0.5-hour grid. They are **graphical estimates**, not the original analysis output; allow at least 0.25-hour reading uncertainty. Adjacent boundary segments remain separate to preserve wraparound. The coordinate is an inferred angle rescaled to hours, not validated collection time. Peak triangles were not substituted for windows.

The histograms visually appear to have 36 equal angular bins, with polar radii on a probability/frequency scale rather than density per radian. This is a graphical inference, not an explicitly reported binning specification. Exact densities cannot be reconstructed from the PDF alone.

## Parameters that genuinely remain unreported

The slide-specific software, trained weights, inference vectors, full training panels, Census membership and preprocessing are not embedded in this PDF. There is no appendix containing them. The original CYCLOPS publication and Wang-Isola paper can justify a reconstruction of architectural and objective components, but cannot supply the presentation author's undisclosed choices.

Before a reconstructed fit, explicitly freeze a release/query/membership; feature choice; raw-count and library-size normalization; scaling; circular architecture and reconstruction loss; uniformity weight/temperature; training scope; seeds/restarts; neighbor rules; anchor-cap interpretation of `Nk` if used; phase summaries; and window estimator. Label those choices approximate reconstruction. Rotating or reflecting latent angles may align arbitrary coordinates but must not be selected to improve biological claims.

