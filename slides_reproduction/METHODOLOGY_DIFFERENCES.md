# Dataset and methodology differences

This table was specified without examining biological Census model outputs: none
were available in this environment. It separates recovered slide content from
choices needed for an executable approximation. A change in the table is a
comparability limitation, not a way to tune the analysis toward the slides.

| Original specification | Independent implementation | Reason for difference | Consequence for comparability |
| --- | --- | --- | --- |
| TCGA-BRCA 113 paired patients; original aliquot identities absent | First lexically sorted full barcode per patient and type; all 36 available choices analyzed | Preserve PR #1 correction and quantify the remaining choice | Patient pairing is reproducible; the author's exact aliquots cannot be asserted |
| Slide 5 says 17 but lists 18 genes | Both the listed 18 and bulk-plotted 17 without TIPIN | Direct panel inconsistency | BH correction families differ; default 12/18 is not a reproduction of 12/17 |
| BRCA full tumor count is 1,111 on slide 4 and 1,113 on slides 7-8 | Available paired matrix executed; full BRCA export/analysis commands preserved | Full matrix absent locally; GDC HTTP 403 | Paired correlation checks cannot replace the full-cohort figure |
| CRC 51 observations per condition; specific pair/sample choices absent | Explicit combined COAD/READ paired and all-sample variants supported | 51 normal barcodes do not prove 51 distinct matched patients | Original CRC cohort remains unidentified and unexecuted here |
| Separate PCA; scaling not disclosed | Within-condition standardization primary, centered-only fixed sensitivity; 17/18 panels and all aliquots | Finite checks of specified ambiguities | Tumor explained-variance discrepancy remains; no preprocessing chosen for agreement |
| Average-linkage Spearman heatmaps; distance unspecified | Average linkage on 1 minus Spearman correlation | A distance is required to reconstruct a dendrogram | Cluster order is approximate and comparison must account for separate dendrogram ordering |
| Census release unspecified; earlier investigation used 2025-11-08 | Explicit 2025-11-08 release and client 1.17.0 dependency pin; observation and dataset-version manifests required before fitting | Reuse the known successful release and prevent moving aliases | Reproducible candidate release; not proof of original cohort identity |
| Six printed raw counts total 209,704; other slides display additional populations | Recover nine exact leaf labels; construct pooled epithelial without duplicating membership | The ten slide-23 groups include one derived pool | No count matching or undocumented downsampling; metadata inventory precedes fit |
| “Normal epithelial” population not clinically defined | Primary healthy-normal disease-token set for eight normal labels; malignant annotation for cancer | Annotation alone does not establish a healthy specimen | Explicit approximate cohort; disease labels do not independently prove healthy donor status |
| Original assay/tissue filters absent | Query tissue or tissue_general breast/mammary; primary data; freeze documented 10x 3'/5' UMI assay families | Restrict the declared UMI count normalization to comparable assay families | Mixed/full-length assays excluded transparently; original memberships can differ |
| Donor/sample IDs not reported | Source collection/dataset/version retained; collection-scoped donor labels; unknown samples remain unknown | Avoid treating datasets as biological samples or inventing donor identities | Cross-collection donor reconciliation is unresolved; sample-level inference can remain blocked |
| Gene-name mapping unreported | Unique feature IDs with explicit ambiguity refusal and per-dataset presence checks | 2025-11-08 symbols may be nonunique; absent features are not observed zeros | Default export may stop; explicit common-feature intersection is a separate sensitivity |
| Core single-cell plots show 17 names, no ARNTL; training panel not confirmed | Those 17 are the primary declared feature reconstruction; textual 18 sensitivity | Closest recoverable named set | Faithful plotted-panel reconstruction, approximate training-panel reconstruction |
| Expanded panel said 50; 40 visible names | Use the 40 recovered names; retain unknown-feature count 10 | Full list unavailable in supplied material | Exact 50-gene reproduction impossible from supplied specification; no invented genes |
| scRNA expression preprocessing absent | Raw UMI counts / full-transcriptome raw_sum × 10,000, then log1p | Defensible explicit size normalization | Unknown original normalization can materially change sparsity and neighborhoods |
| Original published bulk CYCLOPS uses seed filtering/relative dispersion/SVD | Training-only weighted per-gene standardization; direct gene inputs | Slide-specific preprocessing unavailable; few named genes | Not a translation of the original Julia program or its eigengene preprocessing |
| Circular bottleneck autoencoder | Learned affine encoder → two coordinates → unit circle → affine decoder | Original author README specifies linear neurons around circular node | Retains the relevant learned circular representation; no PCA-angle replacement |
| Reconstruction loss scale unspecified | Mean squared error over active standardized input features | Needed to define optimization and regularizer weight | Uniformity coefficient is meaningful only on this declared loss scale |
| Wang-Isola uniformity equation; weight/temperature absent | Log mean off-diagonal Gaussian pair kernel; default weight 0.1, temperature 2; grid 0, 0.01, 0.1 and 1 | Explicit prespecification | Phase distributions are partly constrained by objective; biological uniformity null is not automatically valid |
| Training duration, optimizer, restart and checkpoint rules absent | Adam learning rate 0.003, 200 epochs, batch size 256, three starts; lowest stated objective on a fixed training subset of at most 512 rows | Bounded deterministic reconstruction | Approximate settings; subset selection is not held-out validation; full loss diagnostics retained |
| KNN cosine, k = 50; averaging scale absent | Exact cosine on log-normalized training genes; arithmetic mean of log expression; self included | Need explicit metric, averaging and self convention | Different original ordering of aggregation/normalization could give different results |
| Nk = 10,000 undefined | Cap on distinct sampled anchor cells per population, all eligible cells as reference pool | Explicit plausible interpretation | Neither original meaning nor effective number of independent observations is recovered |
| Neighborhood scope absent | Population-wide primary; within-donor sensitivity; sample scope only with verified IDs | Expose cross-donor mixing and overlapping neighborhoods | Mixed neighborhoods are not attributed to the anchor donor for biological inference |
| Behavior when n < k absent | Fail by default; explicit reduce sensitivity flags all-profile collapse and effective k | Prevent silent creation of identical minibulks | Sparse donor groups may be unusable; the number of minibulks is never the number of independent donors |
| Fitting together/separately absent | Separate population primary; common-model sensitivity on same prepared inputs | Density comparisons can depend on learned transformation | Independent fits lack shared absolute phase registration |
| Zero-radius/collapsed latent states unspecified | Training input with rank < 2 or no variable features rejected; undefined latent radii have invalid masks and NaN phases | A numerical fallback direction is not an inferred phase | Degenerate fits are blocked rather than interpreted as arrested clocks |
| Histogram/KDE settings not reported; plotted bars suggest 36 bins | Fixed 36-bin density per radian; periodic von Mises KDE κ = 8; 24/36/48-bin and half-bin-origin sensitivity | Define estimator and quantify bin dependence | “Maximum density” values are estimator-specific; figure and table discrepancies cannot be resolved without original vectors |
| Printed Kuiper p-values compatible with bare 2 exp(-2λ²) | Validated finite-N Stephens/Paltani nominal calculation; independent uniform Monte Carlo references | Correct the tail formula | Lactocyte nominal significance disappears; remaining nominal p-values still ignore fitting/dependence |
| Table R undefined; arrow length explicitly proportional to V | R = abs(weighted mean exp(iθ)); circular direction undefined at zero resultant | Use a precise standard concentration measure | Do not equate original R, arrows scaled by V and mean resultant length |
| Row-normalized heatmaps with 0-1 scale | 36 phase bins; circular Gaussian smoothing of weighted sums/counts (σ = 1 bin); within-gene min-max | Exact normalization/smoothing absent | Relative shape only; not absolute expression or amplitude; empty-bin coverage saved |
| All 21 high-expression windows; threshold absent | All 21 names, every connected interval at or above row-normalized value 0.75; smoothed peak-bin coordinates reported separately | Transparent window definition | Windows are approximate and origin-unregistered; missing genes keep unavailable rows |
| Biological synchronization/function assigned from density | Expression/circular-coordinate results kept separate from timing, rhythmicity and clock function | No collection-time validation; objective and sampling confounding | Functional/arrested clock labels not established by this reconstruction |
| Cell/minibulk-level significance | Descriptive donor metrics; graph/model-refitted nulls; common/within-donor/equal-donor checks; exploratory 20-refit quantiles | Cells and neighborhoods are dependent and models estimated | No nominal cell-level p-value is promoted to independent biological evidence |
| Expression curves use the same genes as phase inference | Main curves retained; held-out genes excluded from both graph and model, with donor holdouts | Avoid testing the construction against its own inputs alone | Held-out coexpression information still does not establish circadian time |

## Execution versus feasibility

The paired bulk rows have real biological outputs. The printed-table formula
checks have numerical/Monte Carlo outputs. Model and workflow correctness have
synthetic outputs. Census metadata recovery, membership freeze, expression export,
biological CYCLOPS fits and biological robustness checks are **not executed** here.
The official Census and GDC endpoints returned HTTP 403 from the execution host;
optional Census dependencies could not be installed through the blocked PyPI
endpoint. This is a technical environment limitation. Separately, the original
author cohort, full training panels and numerical settings are not disclosed in
the supplied presentation or available repository branch heads.
