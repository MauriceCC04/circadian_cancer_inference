# Finite primary-source recovery: CYCLOPS, uniformity, and dataset identities

Recovered on 2026-12-03. This record supplements the existing reconstruction; it does not claim that the original presentation's source code or model settings were recovered.

## Source recovery status

The original CYCLOPS publication, the authors' public repository README, the CYCLOPS 2.0 README, the Wang–Isola publication and author implementation excerpt, GEO accession records, and official Census documentation were retrieved through web search. These are primary sources. Reading succeeded for the methodological facts below. A direct clone of the original CYCLOPS repository did not return usable files. A subsequent GitHub connector request for its recursive tree did not return before the tool call was interrupted after approximately 648 seconds. No original-program source files or immutable commit SHA were recovered. This is a technical retrieval failure, not evidence that the program is unavailable. The finite source search is now closed. No more network requests are needed to proceed with the explicitly approximate reconstruction.

The public browser view of `CYCLOPS-2.0/CYCLOPS.jl` opened, but its returned excerpt was dominated by navigation and line numbers. It did not supply the executable sections needed for an independent code comparison. Therefore neither version is claimed to have been independently executed or source-verified here.

## Published CYCLOPS: recovered specification

Anafi et al. (2017) describe an autoencoder with linear encoding and decoding neurons and two coupled circular nodes. The angular latent coordinate assigns sample order. The model learns an elliptical reconstruction of the expression data, while the coupled latent outputs represent a circular coordinate. The article reports stochastic batch gradient descent with momentum, batch size 10, learning rate 0.3, momentum 0.5, and 40 random initializations by default, retaining the solution with the smallest output sum of squared errors. The published implementation was Julia 0.3.10. These are publication defaults, not established settings of the attached presentation.

Source: [Anafi et al., PNAS 2017, DOI 10.1073/pnas.1619320114](https://doi.org/10.1073/pnas.1619320114). A PMC attempt at `https://pmc.ncbi.nlm.nih.gov/articles/PMC5441810/` returned a browser challenge, so no additional evidence is attributed to that page.

The original author README confirms a linear projection to one coupled circular node and preprocessing through seed selection and SVD. Its example keeps genes between coefficient-of-variation bounds 0.07 and 0.75, requires mean expression above 500, and caps extremes using a 0.99 quantile parameter. These thresholds come from an older expression-data context and must not be copied as scRNA-seq count thresholds without justification. Expression is expressed as relative deviation from its mean before dimensional reduction. README SVD defaults are total variance fraction 0.85 and incremental fraction 0.03. It lists 40 random starts and a maximum 10,000 seed genes. The latter is called `MaxSeeds`, so it does not resolve the presentation's `Nk=10000` minibulk annotation.

Source: [ranafi/CYCLOPS author README](https://github.com/ranafi/CYCLOPS). Branch shown: `master`; immutable commit not recovered. The public README is sufficient to support these stated defaults but not to verify all implementation details.

The authors' CYCLOPS 2.0 README independently describes the core dimensions as `N_E -> 2 -> 2 -> N_E`: linear dense reduction, projection of `(x,y)` onto the unit circle, and linear expansion. Its phase is `atan2(y,x)` and its pre-normalization magnitude is `sqrt(x^2+y^2)`. Thus that magnitude is distinct from the mean resultant length of a population of phase estimates. Its extra covariate layers and optimization should not silently be treated as part of the 2017 model or the slide modification.

Source: [ranafi/CYCLOPS-2.0 author README](https://github.com/ranafi/CYCLOPS-2.0). Branch shown: `main`; immutable commit not recovered.

## Uniformity regularization

Slide 12 gives the Wang–Isola Gaussian pairwise potential objective,

\[
L_{\mathrm{uniform}}=\log E_{i,j}\exp\{-t\|z_i-z_j\|^2\}.
\]

The cited publication defines this for unit-normalized representations and fixed positive `t`; the uniform distribution minimizes its population expectation. The authors' implementation uses all unordered distinct pairs through `torch.pdist`, excluding self-pairs, with default `t=2`. This establishes a defensible reconstruction choice for `t` and pair handling, not the presentation's actual choices. Its example combines a different alignment loss with the uniformity term, so it supplies no reconstruction-loss weight for a CYCLOPS autoencoder.

Sources: [Wang and Isola, ICML 2020](https://proceedings.mlr.press/v119/wang20k.html), [paper PDF](https://proceedings.mlr.press/v119/wang20k/wang20k.pdf), and [author implementation](https://github.com/ssnl/align_uniform). The implementation excerpt was retrieved, but its immutable commit was not.

### Consequences for the reconstruction

The slide specification agent inspected all rendered pages and confirms that no numeric uniformity weight or `t`, layer widths, optimizer, stopping condition, initialization procedure, expression transform, or model fitting scope is disclosed. Therefore the implemented affine encoder, circular normalization, affine decoder, MSE reconstruction, and weighted Gaussian uniformity constitute a justified **approximate reconstruction**, even though their mathematical core agrees with the published descriptions. A choice of direct standardized genes rather than the original SVD eigengenes must remain visible as a methodological difference.

Using MSE instead of unnormalized sum of squares changes the scale against which the regularization weight acts. The exact reduction and loss scaling must be recorded with each run. A numerical value for the uniformity weight is not portable across reductions, feature panels, and preprocessing conventions.

The regularizer is designed to spread phase coordinates. Uniformity of fitted coordinates consequently cannot serve as independent evidence of clock function. Sensitivity to the weight, initialization, and common versus separate group fitting is required for biological interpretation. Circular rotation and reflection remain unidentified without an independent phase anchor; absolute clock hours cannot be recovered from latent angles alone.

## KNN and Nk

Slide 17 specifies cosine neighbors in the circadian expression feature space, `k=50`, and replacing each cell with the average of its 50 nearest neighbors. Slide 18 displays `K=50, Nk=10000`. The slides do not define whether `Nk` is an anchor count, sampled-cell count, neighbor candidate pool, or number of resulting minibulks. They do not specify self inclusion, donor/sample/population scope, tie handling, low-cell-count handling, or normalization order.

No retrieved primary source resolves these presentation-specific settings. Their status is **unreported/unrecovered**, rather than a license to reinterpret `Nk` as the original CYCLOPS `MaxSeeds`. Any explicit anchor-count interpretation must be labeled an assumption and saved before biological fitting.

## Verified breast dataset identities

| Resource | Primary record | Verified identity and implication |
|---|---|---|
| GSE161529 | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161529) | Pal/Visvader scRNA-seq study of normal, preneoplastic and tumor breast tissues. GEO describes 69 profiles, 421,761 pre-filter cells, and 52 patients. These source-level totals are not the slide cohort membership. |
| GSE161892 | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161892) | Bulk RNA-seq of sorted normal/BRCA2 breast cell subpopulations; 43 samples from 11 individuals. It is not the Pal single-cell atlas. |
| GSE176078 | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078) | Wu/Swarbrick single-cell and spatial breast cancer atlas; the GEO series contains scRNA-seq on 26 tumors and a bulk resource for 24 matched samples. Its single-cell identity is independently confirmed by the author paper. |

Sources: GEO records listed in the table. [Chen et al. Scientific Data 2022](https://www.nature.com/articles/s41597-022-01236-2), independently distinguishes GSE161529 single-cell counts from GSE161892 bulk counts. [Wu et al. Nature Genetics 2021](https://www.nature.com/articles/s41588-021-00911-1), identifies GSE176078 as processed scRNA-seq and EGA EGAS00001005173 as raw human sequence data.

The [Human Cell Atlas Pal project](https://explore.data.humancellatlas.org/projects/7f980afc-4e01-4b9c-a9a1-f50e17fce8c2), links the study to GSE161529 and reports a different curated cell/donor total. Such differences reinforce that accession identity, source-level counts, and Census observation membership are separate questions.

## Colorectal provenance: status after finite recovery

The slide specification agent transcribed contradictory mappings from slide 11: left panel associates Lee 2020 with GSE132465, Joanito 2022 with GSE146771, and Science Advances 2023 with GSE200997; right panel associates GSE132465 plus GSE146771 with Lee 2020 and GSE144735 with a complementary KUL3/Joanito dataset. A batch of four primary GEO searches was queued behind the stalled original-code request and did not return. These accession-to-paper mappings were therefore **not independently verified by this source-recovery subtask**. Do not cite this note as validation of any CRC mapping; use the existing repository's actual dataset record or mark the association unresolved until a successful primary-record lookup.

## Official Census semantics recovered

Official Census documentation distinguishes `X["raw"]` from `X["normalized"]`, with the latter a library-size-normalized layer available from schema 1.1.0 onward. Author-normalized submitted layers are not incorporated as arbitrary author processing. For full-gene sequencing assays, normalized values additionally account for feature length. A panel-only sum therefore cannot be assumed to reproduce whole-transcriptome normalization. The `is_primary_data` field supports removal of duplicate appearances of the same observations; it does not itself establish a study- or donor-level sampling design.

Sources: [Census schema](https://chanzuckerberg.github.io/cellxgene-census/cellxgene_census_schema.html); [Census data and schema](https://chanzuckerberg.github.io/cellxgene-census/cellxgene_census_docsite_schema.html); [CZ CELLxGENE platform paper](https://academic.oup.com/nar/article/53/D1/D886/7912032).

These are current documentation observations. Release `2025-11-08` must still be queried with its actual schema, metadata and source observation identifiers; none of these pages establishes that it was the presentation's release. This subtask did not recover an original Census release, exact dataset IDs, sample identifiers, or a cell membership file. No biological Census expression execution occurred in this subtask.

## Bounded conclusion

The published circular model and cited uniformity objective are recoverable enough to justify the existing mathematical reconstruction. Presentation-specific settings and cohort membership remain unidentified. Exact reproduction is not established by matching the model family, and a technical failure to fetch original source must remain separate from the methodological omissions in the slides. The verified breast accession corrections should be retained. No additional model family or alternative dataset search is warranted by these findings.

## Root follow-up: CRC identities verified after the interrupted request

A separate bounded primary-source lookup completed successfully. [GSE132465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465) records 63,689 cells from the Korean cohort; [GSE144735](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144735) records 27,414 cells from the six-patient Belgian KUL3 cohort. Both point to [Lee et al. 2020](https://www.nature.com/articles/s41588-020-0636-z). [NCBI BioProject PRJNA611928](https://www.ncbi.nlm.nih.gov/bioproject/611928) directly links GSE146771 to Zhang et al., Cell 2020, rather than Lee or Joanito. The data-availability section of [Khaliq et al. 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9092724/), retrieved through the primary-paper search result, explicitly identifies GSE200997. Direct opening of that PMC page still returned a browser challenge. These results confirm the existing accession corrections; they do not supply a Census membership file or biological expression matrices.
