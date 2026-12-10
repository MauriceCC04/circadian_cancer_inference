> **Superseded (2026-12-09).** The current status is in [SLIDE_VALIDATION_REPORT.md](SLIDE_VALIDATION_REPORT.md). This file is kept unchanged below as a historical record. Known outdated statements: (1) bulk slides 6–9 *are* reproduced exactly from raw STAR counts (see `bulk_raw_counts/`); the TPM-based discrepancies listed here are explained by that preprocessing difference; (2) biological Census fits *were* executed (30 main, 72 regularisation, 63 HPC control fits; `reproduction_results/review_evidence_20261208/`); (3) Pal, mouse-liver and kinase-peak work exists in the repository and is listed in [SIDE_ANALYSES.md](SIDE_ANALYSES.md).

# Slide-by-slide reproduction checklist

**Latest status:** [current continuation checklist](reproduction_results/continuation_20261203/SLIDE_CHECKLIST.tsv) and [execution report](EXECUTION_20261203.md). This detailed initial checklist is retained as historical documentation; the new attached PDF has been independently inspected on every page.

**Review date:** 2026-12-03. **Source:** the supplied `CronoConfMilanoBuffa(1).pdf`, **28 pages**. Page numbers follow PDF order. Headings are transcribed where present; bracketed titles describe untitled figure pages. The [machine-readable checklist](SLIDE_CHECKLIST.tsv) has exactly one row for every page and the eight requested columns.

## Execution boundary

The **paired TCGA-BRCA biological analysis was executed**. Its 17/18-gene and aliquot sensitivities are preserved; several slide values are not reproduced. **Full-cohort BRCA and CRC are pending**, because complete matrices were unavailable locally and GDC access failed. **No biological Census cohort was frozen and no biological Census/CYCLOPS fit was executed**. The final [synthetic execution manifest](reproduction_results/synthetic/SYNTHETIC_EXECUTION.json) records nine main fits and all six quick robustness suites completed, with no blocked suite and zero presentation Census cells used. These establish software behavior only. The printed-statistics checks use values transcribed from the slides; they do not supply newly estimated biological phases.

The original Census membership, complete training panels and numerical settings remain unreported. These specification gaps are separate from this host's technical access/dependency failure. Public datasets are not declared irrecoverable. See the [complete report](REPRODUCTION_REPORT.md), [original slide specification](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md), and execution evidence linked for each page.

`evidence_path` in the TSV contains semicolon-separated paths relative to `slides_reproduction/`. Source transcriptions, executed biological outputs, printed-number audits, and synthetic outputs are identified by their descriptions below; a synthetic artifact is never evidence of a reproduced biological claim.

The **corrected or robustness result** field reports executed alternative analyses, numerical corrections, or explicitly labeled synthetic/software checks. **Discrepancies** separately records mismatches, missing specifications and interpretation limits. A blocked analysis has no invented corrected biological result. Final local validation: **55 tests passed (51 Census tests and 4 sampling tests)**.

## Per-slide review

### 01. AI, single-cell data and circadian rhythmicity

**Assessment:** `NOT_AN_ANALYTICAL_TARGET`

**Original result.** Presentation title, Francesca Buffa, and institutional affiliations.

**Reproduced result.** Title page visually inspected and retained in the complete slide specification.

**Corrected or robustness result.** Not applicable: title and affiliations do not define an analytical result.

**Discrepancies.** No analytical claim or numerical target requiring computational reproduction.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md).

### 02. Artificial Intelligence

**Assessment:** `NOT_AN_ANALYTICAL_TARGET`

**Original result.** Background illustrations of the 1943 neuron model and 1958 perceptron.

**Reproduced result.** Page visually inspected; background context recorded.

**Corrected or robustness result.** Not applicable: no circadian analysis or robustness target is specified.

**Discrepancies.** No circadian result or quantitative reproduction target; the history illustrations were not independently re-created.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md).

### 03. Big data

**Assessment:** `NOT_AN_ANALYTICAL_TARGET`

**Original result.** Big-data context and NIH Sequence Read Archive growth illustration credited to NCBI.

**Reproduced result.** Page visually inspected; context recorded.

**Corrected or robustness result.** Not applicable: no new SRA estimate or circadian analysis was required.

**Discrepancies.** No circadian result or analytical target; no new SRA growth estimate is claimed.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md).

### 04. Circadian Rhythm in Cancer: a RNAseq study

**Assessment:** `PAIRED_BRCA_EXECUTED; FULL_BRCA_AND_CRC_PENDING`

**Original result.** TCGA cohort overview: BRCA 113 normal / 1,111 tumors; COAD 41 / 473; READ 10 / 166. Normal samples are marked paired.

**Reproduced result.** Executed the committed paired BRCA matrix: 113 normal and 119 candidate tumor columns from 113 paired patients; selected one tumor per patient and evaluated all 36 choices across four patients with multiple tumor candidates. Full BRCA and CRC analyses are blocked by missing local inputs and GDC access failure.

**Corrected or robustness result.** Pairing and aliquot selection are explicit and auditable; all 36 tumor-aliquot combinations were evaluated. Actual sample membership is retained, with no count-matching subsampling. Full-cohort BRCA and CRC remain blocked rather than filled with substitute outcomes.

**Discrepancies.** The deck changes BRCA tumor count from 1,111 here to 1,113 on slides 7-8. Combined CRC normal count 51 does not establish 51 patient pairs. Release, aliquots and CRC pairing rule are unreported; full biological matrices are unavailable locally and access failed.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md); [execution_status.json](reproduction_results/bulk/execution_status.json); [paired_samples.tsv](reproduction_results/bulk/panel17_without_TIPIN/paired_samples.tsv); [bulk_summary.json](reproduction_results/bulk/bulk_summary.json).

### 05. 17 core circadian genes

**Assessment:** `PANEL_INCONSISTENCY_DOCUMENTED; TWO_BULK_FAMILIES_EXECUTED`

**Original result.** Positive loop ARNTL/CLOCK/NPAS2; negative loop PER1/PER2/PER3/CRY1/CRY2; NR1D1/NR1D2/RORA/RORB; CSNK1D/CSNK1E; TIMELESS/TIPIN/DBP/NFIL3. CYCLOPS and circadian references are cited.

**Reproduced result.** Transcribed all named panels. Executed paired bulk analyses for the plotted 17-gene family without TIPIN and the textual 18-gene family. Declared the separate single-cell 17-gene plotting panel and 18-gene sensitivity in configuration; biological single-cell fitting was not executed.

**Corrected or robustness result.** Both the plotted 17-gene bulk family and textual 18-gene family were analyzed separately. The single-cell 17-gene and textual 18-gene alternatives are retained explicitly; plot legends are treated as output specifications, not proof of complete training panels.

**Discrepancies.** The heading says 17 but its list contains 18. Bulk plotted names omit TIPIN; single-cell plotted names omit ARNTL and retain TIPIN. Plot legends do not establish the complete training feature set.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md); [slide_gene_panels.json](reproduction_specification/slide_gene_panels.json); [genes.txt](reproduction_results/bulk/panel17_without_TIPIN/genes.txt); [genes.txt](reproduction_results/bulk/panel18_listed/genes.txt); [analysis_config.json](census_cyclops/analysis_config.json).

### 06. Change in expression of circadian genes in cancer

**Assessment:** `APPROXIMATE_BIOLOGICAL_REPRODUCTION_WITH_NUMERICAL_DISCREPANCIES`

**Original result.** 113 paired TCGA-BRCA patients; log2(TPM+1); paired t and Wilcoxon tests with BH FDR; 12/17 differential-expression claim. Fifteen gene panels and categorical q-value annotations are visible.

**Reproduced result.** Executed paired t/Wilcoxon tests and saved gene-level effect/q comparisons and plots. Default Wilcoxon BH hits are 11/17 for the plotted family and 12/18 for the textual family. The 36 aliquot-choice and panel-family sensitivities are reported separately in the corrected/robustness result.

**Corrected or robustness result.** For the 17-gene family, CSNK1E mean paired difference=-0.128083 and Wilcoxon BH q=0.051887; RORB difference=-0.220054 and q=0.014902. Across all 36 aliquot choices, significant genes range from 11-12/17 or 12-13/18. CSNK1E reaches q<0.05 in 11/36 choices for 17 genes and 15/36 for 18 genes; these fractions are selection sensitivities, not biological probabilities.

**Discrepancies.** CRY2 and NFIL3 panels are absent, with two detached star annotations. The printed CSNK1E effect -0.17 with q<0.01 and RORB effect -0.74 with q<0.01 are not recovered by the available paired data/choices. Default 11/17 differs from the claimed 12/17. The historical 15/36 CSNK1E crossing count belongs to the 18-gene family, not the 17-gene family.

**Evidence:** [slide6_de_targets.tsv](reproduction_specification/slide6_de_targets.tsv); [slide06_effect_q_comparison.tsv](reproduction_results/bulk/slide_comparison/slide06_effect_q_comparison.tsv); [paired_gene_tests.tsv](reproduction_results/bulk/panel17_without_TIPIN/paired_gene_tests.tsv); [all_aliquot_gene_results.tsv](reproduction_results/bulk/panel17_without_TIPIN/all_aliquot_gene_results.tsv); [bulk_summary.json](reproduction_results/bulk/bulk_summary.json).

### 07. Co-expression indicates circadian disruption in cancer

**Assessment:** `PAIRED_SUBSET_DIRECTIONAL_SUPPORT; FULL_COHORT_REPRODUCTION_PENDING`

**Original result.** 17-gene normal, tumor and tumor-minus-normal correlation matrices; normal n=113 and tumor n=1,113; table of ten largest reported correlation changes.

**Reproduced result.** Executed Spearman coexpression and patient-paired bootstrap intervals in the available 113-per-group paired subset. Recovered directions of all ten highlighted changes; saved full matrices and printed-value comparisons. The full tumor cohort has not been executed.

**Corrected or robustness result.** All ten highlighted correlation-change directions are recovered in the paired 113-per-group cohort. Patient-paired bootstrap intervals quantify uncertainty in that available cohort; this directional support is not a full-cohort numerical reproduction or a test of disrupted oscillation.

**Discrepancies.** A 113-tumor paired subset is not the 1,113-tumor slide cohort. Slide 7 does not state the correlation type; slide 8 specifies Spearman. Rounded matrix/table values can differ at the final decimal. Coexpression change alone does not establish disrupted circadian oscillation.

**Evidence:** [slide7_top10_correlation_targets.tsv](reproduction_specification/slide7_top10_correlation_targets.tsv); [slide07_all_printed_correlations.tsv](reproduction_results/bulk/slide_comparison/slide07_all_printed_correlations.tsv); [slide_07_paired_subset.tsv](reproduction_results/bulk/slide_comparison/slide_07_paired_subset.tsv); [coexpression_paired_bootstrap.tsv](reproduction_results/bulk/panel17_without_TIPIN/coexpression_paired_bootstrap.tsv); [execution_status.json](reproduction_results/bulk/execution_status.json).

### 08. Breast Cancer / Colorectal Cancer

**Assessment:** `PAIRED_BRCA_CLUSTERING_EXECUTED; FULL_BRCA_AND_CRC_PENDING`

**Original result.** Spearman matrices with separate hierarchical dendrograms, average linkage, and tumor-ordered difference matrices: BRCA 1,113 tumors / 113 normal; CRC 51 per group.

**Reproduced result.** Executed paired-BRCA Spearman matrices, average-linkage heatmaps, gene orders and linkage tables for 113 per group. Full BRCA and CRC input acquisition/analysis remain pending.

**Corrected or robustness result.** Saved separate normal/tumor gene orders and linkage tables make the clustering assumptions inspectable. No artificial selection forces CRC to 51 per group. No robustness outcome for the unexecuted full BRCA or CRC cohorts is claimed.

**Discrepancies.** Distance metric and exact CRC pairing/sample choices are unreported. Separate dendrograms do not imply a common gene order across panels. The executed paired BRCA output is explicitly a different cohort from the slide; full BRCA and CRC remain pending.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md); [correlation_heatmaps.png](reproduction_results/bulk/panel17_without_TIPIN/correlation_heatmaps.png); [normal_linkage.tsv](reproduction_results/bulk/panel17_without_TIPIN/normal_linkage.tsv); [tumor_linkage.tsv](reproduction_results/bulk/panel17_without_TIPIN/tumor_linkage.tsv); [execution_status.json](reproduction_results/bulk/execution_status.json).

### 09. PCA agrees with possible circadian disruption

**Assessment:** `PCA_EXECUTED; PRINTED_VARIANCE_NOT_REPRODUCED`

**Original result.** Separate normal and tumor PCA for 113 observations per group; normal PC1/PC2 34.5%/21.9%; tumor 34.9%/14.8%; PC1 loading rankings.

**Reproduced result.** Executed PCA scores, loadings and variance. Default 17-gene standardized variance: normal 34.285531%/22.105922%; tumor 33.815723%/10.817021%. Broader aliquot/panel/scaling checks are reported separately in the corrected/robustness result.

**Corrected or robustness result.** All 36 aliquot choices were evaluated for both 17/18-gene panels under standardized and centered-only PCA. No examined variant matches both printed tumor percentages at slide precision. Scores, loadings and variance are retained without choosing preprocessing to optimize agreement.

**Discrepancies.** Normal variance is close but does not match at the printed precision; tumor variance differs materially. Original centering/scaling and aliquots are unknown; loading sign is arbitrary. PCA separation is not a rhythmicity or functional-clock test.

**Evidence:** [slide9_pca_targets.json](reproduction_specification/slide9_pca_targets.json); [slide_09.tsv](reproduction_results/bulk/slide_comparison/slide_09.tsv); [pca_loadings_and_scores.png](reproduction_results/bulk/panel17_without_TIPIN/pca_loadings_and_scores.png); [pca_loading_rank_comparison.tsv](reproduction_results/bulk/panel17_without_TIPIN/pca_loading_rank_comparison.tsv); [all_aliquot_pca.tsv](reproduction_results/bulk/panel17_without_TIPIN/all_aliquot_pca.tsv).

### 10. Single-cell RNAseq: snapshots of circadian time

**Assessment:** `COHORT_RECOVERY_IMPLEMENTED; BIOLOGICAL_CENSUS_EXECUTION_BLOCKED`

**Original result.** Census is proposed to separate cell types; collection times are absent. Normal phase uniformity is interpreted as a functional clock and malignant phase clustering as disruption across many donors.

**Reproduced result.** Implemented pinned Census 2025-11-08 metadata recovery, explicit cohort selection, source provenance and export/freeze gates. Actual metadata recovery is blocked by unavailable dependencies and HTTP403 access; no biological observations were frozen and no biological Census model was fitted.

**Corrected or robustness result.** The reconstruction pins Census 2025-11-08, retains actual source/observation identities and fails before fitting when recovery is incomplete. Primary-human-breast, exact-label, healthy-normal, malignant-annotation and UMI-assay rules are explicit reconstruction assumptions. No actual biological membership or robustness estimate has been produced.

**Discrepancies.** Original release, queries, cell membership, donors and disease/normal definitions are undisclosed. Technical dependency/access failure prevented biological metadata recovery. A learned phase distribution cannot by itself validate a functional clock, absolute time or synchronization.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md); [CENSUS_SPECIFICATION.md](census_cyclops/CENSUS_SPECIFICATION.md); [metadata_attempt.json](reproduction_results/census_access/2025-11-08/metadata_attempt.json); [access_and_dependencies.json](reproduction_results/environment/access_and_dependencies.json).

### 11. [Untitled] Candidate breast and colorectal single-cell datasets

**Assessment:** `SOURCE_REFERENCES_CORRECTED; ORIGINAL_COHORT_UNVERIFIED`

**Original result.** Dataset cards/tables propose breast and colorectal source studies with author, accession and count information; some labels conflict.

**Reproduced result.** Recorded exact source ambiguities and primary-source accession corrections already recovered during the audit. No named study was substituted for the Census cohort, and no new biological analysis is attributed to this page.

**Corrected or robustness result.** Correct source identities: Pal single-cell GSE161529; separate Pal sorted-cell bulk GSE161892; Wu GSE176078; Lee 2020 GSE132465 and GSE144735; Zhang 2020 GSE146771; Khaliq, Genome Biology 2022, GSE200997. These corrections identify resources without substituting a study for the unknown Census cohort.

**Discrepancies.** The original cards contain conflicting author/accession/count labels. Correcting resource names does not identify which Census observations, versions or donors generated the figures; the actual cohort remains unverified.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md); [DATASET_ACCESSION_CORRECTIONS.md](reproduction_specification/DATASET_ACCESSION_CORRECTIONS.md); [CENSUS_SPECIFICATION.md](census_cyclops/CENSUS_SPECIFICATION.md); [metadata_attempt.json](reproduction_results/census_access/2025-11-08/metadata_attempt.json).

### 12. CYCLOPS (Cyclic Ordering by Periodic Structure): uniformity modification

**Assessment:** `DECLARED_METHOD_RECONSTRUCTION; SYNTHETIC_SOFTWARE_VALIDATION_ONLY`

**Original result.** Circular-bottleneck autoencoder maps samples to a unit circle; phase is the angle. Added Wang-Isola uniformity log E exp(-t ||z_i-z_j||^2) to oppose collapse.

**Reproduced result.** Implemented learned affine encoder, unit-circle normalization and affine decoder with standardized-feature reconstruction error plus explicit off-diagonal uniformity loss. Executed mathematical gradient, invariance, reload, degenerate-input and synthetic phase-recovery tests; no biological Census fit was executed.

**Corrected or robustness result.** Mathematical and synthetic checks cover gradients, invariance, model reload, degenerate inputs and recovery of known artificial phase order. Undefined latent radii have invalid masks and NaN phases, not invented zero phases. Architecture/training choices are explicitly frozen; no biological robustness finding is inferred from these software checks.

**Discrepancies.** Original dimensions, preprocessing, weight, temperature, optimizer, epochs, restart/model-selection rule and fitting scope are unreported. The reconstruction is not asserted to be the original trained model or original Julia program; no biological Census fit was executed.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md); [MODEL_SPECIFICATION.md](census_cyclops/MODEL_SPECIFICATION.md); [analysis_config.json](census_cyclops/analysis_config.json); [test_model.py](census_cyclops/tests/test_model.py); [SYNTHETIC_EXECUTION.json](reproduction_results/synthetic/SYNTHETIC_EXECUTION.json); [metadata_attempt.json](reproduction_results/census_access/2025-11-08/metadata_attempt.json).

### 13. [Untitled] Core single-cell phases: malignant and pooled epithelium

**Assessment:** `NOT_BIOLOGICALLY_REPRODUCED; IMPLEMENTATION_VALIDATED_SYNTHETICALLY`

**Original result.** Malignant and pooled normal-epithelial histograms, polar frequencies and scaled expression trajectories; overlay names eight normal subtypes. Curve legends contain 17 genes without ARNTL.

**Reproduced result.** Implemented the core_single_cell stage and its full per-fit outputs. Synthetic malignant, pooled-epithelial and luminal-epithelial runs validate software behavior only; the original biological groups, phases and distributions were not reproduced.

**Corrected or robustness result.** The reconstruction records separate-population fitting and arbitrary coordinate origins. Full trajectories identify the features used for inference. Synthetic demonstrations confirm output generation, while biological distributions and cross-population phase registration remain untested.

**Discrepancies.** Original selection rules, normalization, phase registration and common-versus-separate fitting are unknown. Plotted genes are not proof of the complete training panel. Biological distributions remain unreproduced.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md); [slide_gene_panels.json](reproduction_specification/slide_gene_panels.json); [analysis_config.json](census_cyclops/analysis_config.json); [run_status.json](reproduction_results/synthetic/pipeline/run_status.json); [metadata_attempt.json](reproduction_results/census_access/2025-11-08/metadata_attempt.json).

### 14. [Untitled] Core single-cell phases: secretory precursor and hormone-sensing cells

**Assessment:** `ORIGINAL_COUNTS_TRANSCRIBED; BIOLOGICAL_REPRODUCTION_PENDING`

**Original result.** Luminal adaptive secretory precursor N=34,284 and luminal hormone-sensing N=24,923; histogram, polar frequencies and scaled trajectories.

**Reproduced result.** Exact population labels and counts transcribed; both populations are configured in the Census pipeline. No biological phase fit or count recovery for either group was executed.

**Corrected or robustness result.** The cohort specification retains both exact labels and records actual counts/exclusions when recoverable; no subsampling is used to manufacture target counts. No biological robustness result for these two groups was obtained.

**Discrepancies.** Donor composition and shared phase anchoring are undisclosed. Counts are cells, not independent donors. The saved synthetic demonstration does not claim that these biological groups were fitted.

**Evidence:** [slide_raw_cell_counts.tsv](reproduction_specification/slide_raw_cell_counts.tsv); [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md); [pipeline.py](census_cyclops/pipeline.py); [metadata_attempt.json](reproduction_results/census_access/2025-11-08/metadata_attempt.json).

### 15. [Untitled] Core single-cell phases: lactocytes and luminal progenitors

**Assessment:** `COUNTS_INCONSISTENT_ACROSS_SLIDES; BIOLOGICAL_REPRODUCTION_PENDING`

**Original result.** Lactocyte N=763 and progenitor cell of mammary luminal epithelium N=678; histogram, polar frequencies and scaled trajectories.

**Reproduced result.** Exact labels/counts transcribed and represented in the cohort/pipeline specification. No biological phase fit or cohort count recovery was executed.

**Corrected or robustness result.** The 763/678 raw-count and 734/670 statistical-table variants are both retained. Reconstruction records exclusions instead of assuming a count-matching rule; no biological result identifies the cause of the original decrease.

**Discrepancies.** Slide 23 changes the raw counts from 763/678 to 734/670. Filtering, zero-panel exclusion or another cause is not reported, and no recovered biological observations resolve the difference.

**Evidence:** [slide_raw_cell_counts.tsv](reproduction_specification/slide_raw_cell_counts.tsv); [slide23_kuiper_targets.tsv](reproduction_specification/slide23_kuiper_targets.tsv); [CENSUS_SPECIFICATION.md](census_cyclops/CENSUS_SPECIFICATION.md); [metadata_attempt.json](reproduction_results/census_access/2025-11-08/metadata_attempt.json).

### 16. [Untitled] Core single-cell phases: basal-myoepithelial and malignant cells

**Assessment:** `ORIGINAL_COUNTS_TRANSCRIBED; BIOLOGICAL_REPRODUCTION_PENDING`

**Original result.** Basal-myoepithelial N=14,493 and malignant N=134,563; the malignant plot repeats the slide 13 pattern.

**Reproduced result.** Counts and population labels transcribed; the common core-stage implementation supports both labels. No biological fit was executed; synthetic malignant output is only a software check.

**Corrected or robustness result.** The six explicitly counted groups sum to 209,704, which is not the full universe of all plotted populations. Cell counts are separated from donor replication. Synthetic malignant output remains software validation only.

**Discrepancies.** Other plotted groups are omitted from the six-count total. The printed N is not independent biological replication; exact Census membership and donor composition remain unknown.

**Evidence:** [slide_raw_cell_counts.tsv](reproduction_specification/slide_raw_cell_counts.tsv); [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md); [run_status.json](reproduction_results/synthetic/pipeline/run_status.json); [metadata_attempt.json](reproduction_results/census_access/2025-11-08/metadata_attempt.json).

### 17. CYCLOPS (Cyclic Ordering by Periodic Structure): cosine KNN modification

**Assessment:** `KNN_METHOD_IMPLEMENTED_AND_TESTED; BIOLOGICAL_EXECUTION_PENDING`

**Original result.** Modification 2 uses cosine-distance KNN in circadian expression space, k=50, replacing each cell by the mean of its 50 nearest neighbors.

**Reproduced result.** Implemented deterministic exact cosine neighborhoods, explicit self-inclusion, row-identity/tie rules, all-zero exclusion, retained neighbor membership, donor mixing/overlap diagnostics and explicit undersized-group behavior. Executed synthetic and unit checks; no biological Census graph was built.

**Corrected or robustness result.** Declared primary reconstruction averages log1p CP10K expression, includes the anchor itself, uses the population neighbor pool and fails for insufficient eligible cells. Donor-restricted graphs and explicitly reduced k are available as sensitivities. Identity/tie, zero-profile and neighborhood checks passed on artificial inputs; no biological graph sensitivity is claimed.

**Discrepancies.** The slide does not state self-inclusion, scope, normalization order, ties or the fewer-than-50 rule. Declared reconstruction choices are assumptions, not recovered author settings. No biological Census graph was built.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md); [analysis_config.json](census_cyclops/analysis_config.json); [aggregation.py](census_cyclops/aggregation.py); [test_aggregation.py](census_cyclops/tests/test_aggregation.py); [SYNTHETIC_EXECUTION.json](reproduction_results/synthetic/SYNTHETIC_EXECUTION.json); [metadata_attempt.json](reproduction_results/census_access/2025-11-08/metadata_attempt.json).

### 18. [Untitled] Core KNN minibulks: malignant and pooled epithelium

**Assessment:** `DECLARED_NK_RECONSTRUCTION; SYNTHETIC_VALIDATION_ONLY`

**Original result.** Malignant and pooled normal-epithelial histograms, polar plots and expression curves; both panels specify K=50 and Nk=10000.

**Reproduced result.** Implemented and synthetically executed core_minibulk for the displayed comparison; saved graph membership, fits and downstream quantities. No biological Census minibulk or slide phase distribution was reproduced.

**Corrected or robustness result.** Nk=10000 is explicitly reconstructed as at most 10,000 distinct anchors per population, with every eligible population cell retained as a potential neighbor. Actual smaller synthetic sizes and neighborhood membership are recorded; no original biological count or distribution is claimed.

**Discrepancies.** Nk is not defined in the slide. Synthetic fixture sizes are smaller than the original labels and cannot establish the original Nk interpretation or original cell counts; no biological distribution was reproduced.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md); [analysis_config.json](census_cyclops/analysis_config.json); [neighborhood_diagnostics.json](reproduction_results/synthetic/pipeline/core_minibulk/malignant/inputs/neighborhood_diagnostics.json); [neighborhood_diagnostics.json](reproduction_results/synthetic/pipeline/core_minibulk/epithelial_all/inputs/neighborhood_diagnostics.json); [metadata_attempt.json](reproduction_results/census_access/2025-11-08/metadata_attempt.json).

### 19. [Untitled] Core KNN minibulks: hormone-sensing and basal cells

**Assessment:** `BIOLOGICAL_RESULT_NOT_REPRODUCED`

**Original result.** Core KNN hormone-sensing and basal-cell histograms, polar frequencies and scaled expression trajectories; group counts are not printed.

**Reproduced result.** Both exact labels are supported by the same configured core_minibulk workflow. These biological populations were not fitted; the saved synthetic run is not presented as a reproduction of these two panels.

**Corrected or robustness result.** Explicit graph/model settings and donor-aware checks are implemented, but no biological hormone-sensing or basal result is available. Arbitrary origins are retained without reading curve offsets as measured clock-time shifts.

**Discrepancies.** Cell counts, donor composition, original graph pool and common-versus-separate model scope remain unreported. Separate-population angles have arbitrary origins; curve shifts cannot be read as measured clock-time shifts.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md); [analysis_config.json](census_cyclops/analysis_config.json); [pipeline.py](census_cyclops/pipeline.py); [metadata_attempt.json](reproduction_results/census_access/2025-11-08/metadata_attempt.json).

### 20. CYCLOPS (Cyclic Ordering by Periodic Structure): expanded 50-gene modification

**Assessment:** `EXACT_EXPANDED_PANEL_UNRECOVERED; DECLARED_40_GENE_SUBSTITUTE_ONLY`

**Original result.** Modification 3 claims 50 genes: core genes plus genes optimized for normal mammalian function.

**Reproduced result.** Recovered the 40 names visible on slide 21, preserved the unknown-ten distinction and implemented expanded_minibulk with a declared 40-gene substitute. The implementation and synthetic run do not establish the missing original panel.

**Corrected or robustness result.** The 40 visible genes form a declared substitute panel with ten original features still unknown. No missing names are invented. Availability sensitivity, if invoked, preserves intended/actual features and cannot recover the unidentified ten.

**Discrepancies.** The complete 50-gene list, optimization criterion, training data and held-out validation are not provided. Forty plotted curves cannot prove a 40-feature original model. ARNTL is absent from both displayed expanded legends.

**Evidence:** [slide_gene_panels.json](reproduction_specification/slide_gene_panels.json); [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md); [analysis_config.json](census_cyclops/analysis_config.json); [MODEL_SPECIFICATION.md](census_cyclops/MODEL_SPECIFICATION.md).

### 21. [Untitled] Expanded KNN minibulks: malignant and luminal epithelial cells

**Assessment:** `BIOLOGICAL_EXPANDED_RESULT_NOT_REPRODUCED; SPECIFICATION_INCOMPLETE`

**Original result.** Expanded-stage malignant and luminal-epithelial histograms, polar plots and expression curves with 40 visible gene names in both legends.

**Reproduced result.** Implemented expanded_minibulk and executed synthetic malignant/luminal-epithelial demonstrations. Complete exported-gene trajectories and heatmaps are implemented, with training genes identified. Biological distributions and all original fitted values remain unexecuted.

**Corrected or robustness result.** Complete exported-gene curves and heatmaps identify training features. The two graphical histogram maxima remain approximate readings, separate from the exact printed slide 22 targets. Synthetic expanded-stage fits verify the workflow only; no biological expanded-panel robustness result was obtained.

**Discrepancies.** Original training is claimed to use 50 genes but only 40 output names are known. Approximate visual histogram maxima near 0.572/0.249 are not exact numerical targets; slide 22 instead prints 0.58/0.23. Estimator, binning, run and phase origins are unknown.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md); [slide_gene_panels.json](reproduction_specification/slide_gene_panels.json); [slide22_density_targets.tsv](reproduction_specification/slide22_density_targets.tsv); [run_status.json](reproduction_results/synthetic/pipeline/run_status.json); [downstream.py](census_cyclops/downstream.py); [metadata_attempt.json](reproduction_results/census_access/2025-11-08/metadata_attempt.json).

### 22. Gradient in max density of distributions confirms clock disruption in cancer

**Assessment:** `PRINTED_RANKING_AUDIT_EXECUTED; FUNCTIONAL_HIERARCHY_UNSUPPORTED`

**Original result.** Printed maximum densities: malignant 0.58, basal 0.36, basal-myoepithelial 0.35, hormone-sensing 0.28, luminal epithelial 0.23 and secretory 0.28; classified as arrested/partial/functional.

**Reproduced result.** All six printed density values were transcribed and compared mathematically with the slide 23 Kuiper table. No biological Census phase distribution or density estimate was reproduced; the ranking-audit outcomes are reported separately.

**Corrected or robustness result.** Printed-number audit: malignant ranks first by both density and V; basal changes from density rank 2 to V rank 6, and luminal epithelial from density rank 6 to V rank 2. Seven strict pairwise reversals and one tie are present; descriptive Spearman rho=0.05798 and Kendall tau-b=0. These are mathematical summaries of six printed values, not donor-level biological evidence.

**Discrepancies.** Density estimator, bins, origin, bandwidth, fitting run and uncertainty are not stated. Rankings depend on the statistic, so the proposed normal-cell hierarchy is not robust across the printed metrics. No biological phase distribution was fitted here, and maximum density does not validate functional/arrested-clock labels.

**Evidence:** [slide22_density_targets.tsv](reproduction_specification/slide22_density_targets.tsv); [slide22_23_six_group_rankings.tsv](reproduction_results/slide_statistics/slide22_23_six_group_rankings.tsv); [slide22_23_pairwise_ranking_disagreements.tsv](reproduction_results/slide_statistics/slide22_23_pairwise_ranking_disagreements.tsv); [slide22_23_rank_correlations_descriptive.tsv](reproduction_results/slide_statistics/slide22_23_rank_correlations_descriptive.tsv); [execution_status.json](reproduction_results/slide_statistics/execution_status.json).

### 23. Deviation from uniform distribution confirms clock disruption in cancer

**Assessment:** `NOMINAL_P_VALUES_CORRECTED; BIOLOGICAL_CLOCK_CLAIM_UNVERIFIED`

**Original result.** Ten population rows give n, Kuiper V, undefined R and p; polar arrows are explicitly proportional to V; phase axis is labeled hours. Lactocyte n=734,V=0.0532,p=0.0298; progenitor n=670,V=0.0422,p=0.1779.

**Reproduced result.** All ten n/V/R/p rows were transcribed. A finite-N Kuiper implementation and saved independent uniform-null simulations were used for mathematical checks. No biological phases were re-estimated; corrected tails and simulation results are reported separately.

**Corrected or robustness result.** Corrected finite-N nominal p=0.2175459 for lactocytes and 0.6776431 for progenitors. Saved independent 100,000-replicate iid uniform simulations give p=0.2184478 and 0.6772732, respectively. Lactocytes no longer reject at 0.05 under even that idealized null. All ten printed p-values are compatible with 2*exp(-2*lambda^2) after rounding V; this diagnoses a numerical pattern, not unpublished source code. Correct nominal tails do not repair donor, overlap, estimation or regularization dependence.

**Discrepancies.** The printed p-values show the pattern of a bare exponential lacking the appropriate Kuiper tail terms. Fitted/regularized phases, donors and overlapping minibulks invalidate an iid fixed-angle tail as biological inference. R remains undefined and must not be equated to the V-scaled arrows or newly defined mean resultant length. Absolute clock time is not calibrated.

**Evidence:** [slide23_kuiper_targets.tsv](reproduction_specification/slide23_kuiper_targets.tsv); [SLIDE23_FORMULA_CHECK.md](reproduction_specification/SLIDE23_FORMULA_CHECK.md); [slide23_nominal_formula_check.tsv](reproduction_specification/slide23_nominal_formula_check.tsv); [slide23_nominal_p_comparison.tsv](reproduction_results/slide_statistics/slide23_nominal_p_comparison.tsv); [INTERPRETATION.md](reproduction_results/slide_statistics/INTERPRETATION.md).

### 24. Difference in expression in circadian genes across malignant and epithelial types

**Assessment:** `HEATMAP_IMPLEMENTED; BIOLOGICAL_REPRODUCTION_PENDING`

**Original result.** Malignant, basal and luminal row-normalized heatmaps with a 0-1 scale plus schematic expected clock-gene phase intervals.

**Reproduced result.** Implemented per-fit binned/smoothed trajectories, all-exported-gene row-normalized heatmaps and the full 21-window-gene heatmap. Synthetic heatmaps validate output generation only; no biological malignant/basal/luminal heatmap was fitted or reproduced.

**Corrected or robustness result.** The reconstruction declares binning, periodic smoothing and row scaling, and leaves constant or unavailable profiles undefined. Synthetic output checks preserve every requested row and all exported genes. These checks do not establish biological oscillatory amplitude, phase registration or clock function.

**Discrepancies.** Original row normalization, binning, smoothing and phase registration are unreported. Within-gene scaling is relative expression, not absolute level or oscillatory amplitude; the expected-phase schematic is not independently observed timing. No biological heatmap was reproduced.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md); [analysis_config.json](census_cyclops/analysis_config.json); [downstream.py](census_cyclops/downstream.py); [test_integration_contract.py](census_cyclops/tests/test_integration_contract.py); [run_status.json](reproduction_results/synthetic/pipeline/run_status.json); [metadata_attempt.json](reproduction_results/census_access/2025-11-08/metadata_attempt.json).

### 25. Peak analysis for single genes vs circadian clock

**Assessment:** `ALL_21_WINDOWS_TRANSCRIBED; BIOLOGICAL_WINDOWS_NOT_REPRODUCED`

**Original result.** Two panels compare malignant and pooled normal epithelial cells for 21 genes each; bars denote high-expression windows and triangles denote peaks on a 0-24 axis.

**Reproduced result.** Transcribed all 42 gene/population combinations and 56 visible linear bar segments, then calculated printed-window total spans and circular component counts. Implemented actual fitted windows for all 21 named genes and executed synthetic output checks. No biological Census window analysis was executed.

**Corrected or robustness result.** The graphical audit preserves 42 gene/population combinations and 56 visible linear bar segments, then computes total span and circular component count. Reconstruction uses every connected region above 0.75 of a gene's row-normalized range; peaks remain separate fields. Without phase registration, comparisons use span/components rather than absolute endpoint shifts. These are printed-window audits and software checks, not biological fitted-window validation.

**Discrepancies.** Bar endpoints are graphical estimates on an approximately 0.5-unit grid, with at least 0.25-unit reading uncertainty, not original numeric output. Threshold, smoothing and cross-population registration are unknown. Same-gene inference/visualization is not independent validation; no biological window analysis was executed.

**Evidence:** [slide25_window_targets_approx.tsv](reproduction_specification/slide25_window_targets_approx.tsv); [slide_gene_panels.json](reproduction_specification/slide_gene_panels.json); [slide25_21_gene_printed_window_summaries.tsv](reproduction_results/slide_statistics/slide25_21_gene_printed_window_summaries.tsv); [INTERPRETATION.md](reproduction_results/slide_statistics/INTERPRETATION.md); [downstream.py](census_cyclops/downstream.py); [metadata_attempt.json](reproduction_results/census_access/2025-11-08/metadata_attempt.json).

### 26. Summary

**Assessment:** `PARTIAL_BULK_SUPPORT; CENTRAL_BIOLOGICAL_AND_FUNCTIONAL_CLAIMS_UNVERIFIED`

**Original result.** Claims atlas-scale phase inference, strongest malignant clock disruption and functional normal clocks consistent with differentiation hierarchy. Timing validation, Tempo/scRitmo benchmarks and extension to other cancers are future work.

**Reproduced result.** Executed paired-BRCA biological analyses and audits of printed statistics. The final synthetic manifest records nine main fits across three stages and three populations, plus all six quick robustness suites completed with no blocked suite; these are software checks using zero presentation Census cells. Biological Census fitting, full-cohort BRCA/CRC and timing validation remain unexecuted; no synthetic outcome is counted as a reproduced biological slide result.

**Corrected or robustness result.** Supported conclusion is limited to paired-cohort expression/coexpression differences plus computational validation. Corrected Kuiper tails and metric-dependent rankings weaken the original functional interpretation. All nine main synthetic fits and six quick robustness suites completed with no blocked suite; zero presentation Census cells were used, so central biological claims remain unvalidated.

**Discrepancies.** Malignant has the greatest printed density/V, but functional loss, synchronization, absolute timing and differentiation hierarchy are not validated by these results. Future-work statements are not completed original analyses. Full-cohort BRCA/CRC and biological Census fitting remain pending.

**Evidence:** [REPRODUCTION_REPORT.md](REPRODUCTION_REPORT.md); [execution_status.json](reproduction_results/bulk/execution_status.json); [execution_status.json](reproduction_results/slide_statistics/execution_status.json); [SYNTHETIC_EXECUTION.json](reproduction_results/synthetic/SYNTHETIC_EXECUTION.json); [metadata_attempt.json](reproduction_results/census_access/2025-11-08/metadata_attempt.json).

### 27. [Untitled] Acknowledgements

**Assessment:** `NOT_AN_ANALYTICAL_TARGET`

**Original result.** Institutional and funder acknowledgement montage.

**Reproduced result.** Page visually inspected as part of the complete 28-page review.

**Corrected or robustness result.** Not applicable: acknowledgement material has no analytical or robustness result.

**Discrepancies.** No additional methods, source accession, numerical target or analytical result.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md).

### 28. [Untitled] Degree-program promotional material

**Assessment:** `NOT_AN_ANALYTICAL_TARGET`

**Original result.** Degree-program promotional images.

**Reproduced result.** Page visually inspected as part of the complete 28-page review.

**Corrected or robustness result.** Not applicable: promotional material has no analytical or robustness result.

**Discrepancies.** No hidden methods appendix, source accession, numerical target or analytical result.

**Evidence:** [ORIGINAL_SLIDE_SPECIFICATION.md](reproduction_specification/ORIGINAL_SLIDE_SPECIFICATION.md).

