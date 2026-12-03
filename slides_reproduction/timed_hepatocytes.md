# Held-out collection-time benchmark

Run `python slides_reproduction/validate_timed_hepatocytes.py` from the repository root.
It caches the public GEO archive under `slides_reproduction/data/GSE145197/`.
An existing archive can be supplied with `--archive PATH`.

## Timing and analysis units

Droin et al. collected hepatocytes from ten mice under a light–dark schedule.
ZT0 is lights on and ZT12 is lights off. GEO lists 3, 2, 3 and 2 individual
mice at ZT0, 6, 12 and 18, respectively. Each mouse supplies one terminal
sample. This tests prediction of scheduled collection time at four points in
the cycle. It cannot measure free-running cell phase, fine-scale temporal
resolution or transfer to human breast epithelium. Library preparation and
hepatic zonation can contribute to the signal.

- Study and assay: https://pmc.ncbi.nlm.nih.gov/articles/PMC7116850/
- Accession and sample mapping: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145197
- Author matrix reader: https://github.com/naef-lab/Circadian-zonation/blob/f580c28b5e928a0f4639b36b1e687e39c1a5c2e5/reconstruct_zonation_profiles.m

## Computation

Use the published hepatocyte UMI tables, retaining columns with 1,000–10,000
total counts, over 500 expressed genes and at least one measured panel gene.
Cap at 500 cells per mouse (seed 321) and normalize against total expression.
Compare the same cells and Pal 15-gene phase panel at k=0 and k=50, with
neighbors drawn only from the same mouse. Missing or training-invariant genes
are excluded fold by fold. Each mouse's prediction uses a scaler and PCA fit
on the other nine. The training sample mean directions determine whether to
reflect the circle and where to place ZT0. Each mouse has equal weight during
orientation and evaluation. The held-out sample's circular mean gives one
prediction, and its resultant length describes agreement among its cells.

The primary metric is mean shortest circular error in hours. The 9,999
whole-mouse label permutations preserve the collection schedule, reuse the
unsupervised folds, and repeat their time calibration. The same permutations
are used at both k values. A positive paired improvement means smoothing
reduced error. Its null comparison assumes exchangeable mouse labels and
does not by itself establish a smoothing benefit conditional on a true rhythm.

Outputs in `results/timed_hepatocytes/` include `summary.tsv`,
`heldout_mice.tsv` (fold predictions, gene lists and QC), and
`knn_comparison.tsv`. Examine per-mouse errors at all four collection times
before drawing conclusions from the average.
