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

## Independent expanded-panel comparison

Run `python slides_reproduction/timed_liver_panel_comparison.py` after the archive
is cached. The primary comparison is the paired reduction in absolute circular
error for the ZT18-to-ZT0 step. A positive value favors the expanded panel.
ZT6-to-ZT12 and mean absolute collection-time error are secondary outcomes.
There are six unique mouse pairs per endpoint across 36 overlapping folds.
The endpoint was chosen after seeing the original core-panel results.

The 32 additions in `atger_liver_panel.tsv` come exclusively from the
independent Atger wild-type ad-libitum liver RNA time course (GSE73552).
The selector fits a 24-hour harmonic to the 48 deposited exon expression
columns with separate intercepts for series a–d, and ranks by partial R².
Eight genes per six-hour peak bin provide phase coverage. No Droin expression
values, time labels or panel performance enter ranking. These are rhythmic
candidates from bulk mouse liver under the recorded feeding and light schedule.
To reproduce the selection from the pinned input:

```bash
curl -fL -o /tmp/atger_al_wt_FromPaper.txt https://raw.githubusercontent.com/naef-lab/Circadian-zonation/f580c28b5e928a0f4639b36b1e687e39c1a5c2e5/Datasets/Atger/atger_al_wt_FromPaper.txt
python slides_reproduction/select_atger_panel.py /tmp/atger_al_wt_FromPaper.txt --out /tmp/atger_panel.tsv
diff slides_reproduction/atger_liver_panel.tsv /tmp/atger_panel.tsv
```

Both ridge fits use the original core-panel cell eligibility, cell cap,
within-mouse KNN graph, ridge penalty, fold assignments and evaluation.
Training-variable genes are recorded per fold. Inspect `pair_summary.tsv`
and `summary.tsv` in `results/timed_liver_panel_comparison/`. Per-fold mouse
predictions, paired differences and feature audits are included there.

- Atger study: https://doi.org/10.1073/pnas.1515308112
- RNA-seq accession: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73552
