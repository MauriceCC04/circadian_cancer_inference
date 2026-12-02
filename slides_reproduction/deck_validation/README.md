# PowerPoint validation · slides 21–26

**Verdict.** Malignant cells rank first by both peak density on slide 22 and Kuiper V on slide 23. The two tables disagree on the order of the normal epithelial groups. The evidence supports a statement about the distributions of fitted phases. The slides do not establish clock arrest in malignant cells or a functioning clock in normal cells.

## What the slides support

| Slide | Claim or figure | Validation result |
| --- | --- | --- |
| 21–22 | Maximum phase density is greater in malignant than in luminal epithelial cells | Direct readings from the slide 21 histograms are about 0.572 and 0.249 per radian. Slide 22 prints 0.58 and 0.23. The ordering agrees. Neither bar height rounds to the printed table value. It is unclear whether both slides summarize the same fit, a histogram or a smoothed density, and the same binning. |
| 22–23 | A gradient across normal epithelial subtypes | Basal cells rank 2nd of 6 by peak density (0.36) and last of 10 by Kuiper V (0.0295). Luminal epithelial cells rank last of 6 by peak density (0.23) and 2nd of 10 by V (0.0609). These measures describe different features of a distribution and yield different subtype orderings, even within the six shared groups. |
| 23 | Malignant cells give the greatest deviation from uniformity | Yes, among the ten displayed rows. Malignant V is 0.0964, followed by luminal epithelial V of 0.0609. The reported tests compare each row to uniformity. They do not test the malignant–luminal difference. The pooled “Epithelial (all)” row is an aggregate label. |
| 23 | Malignant cells accumulate at a common phase | Their mean resultant length R is 0.0086. The largest displayed R is 0.0131 for luminal epithelial cells. A sharp peak and a small R can coexist when other angles offset it. Slide 23 labels the polar arrows as scaled to V, so arrow length cannot establish coherence at one phase. |
| 24–25 | Expression heatmaps and peak locations validate the inferred clock | Slide 24 uses row-normalized expression, which prevents reading absolute expression differences or between-group amplitude from the colors. Peak locations on slide 25 are relative to the fitted angle. To check gene timing independently, hold target genes out of both neighborhood construction and phase fitting, align phase using a separate anchor, and assess peak ordering on held-out donors. |
| 26 | The malignant clock is disrupted and normal cells retain functional clocks | These remain hypotheses. Donor collection schedules, donor representation, cell state and the uniformity penalty on slide 12 can affect the fitted distributions. A donor-balanced contrast tests the distributional claim. Timed validation and independently measured rhythmic strength are needed for a biological clock interpretation. |

**Suggested wording for slide 26**

> Among the groups shown, malignant breast cells had the highest peak density and the largest deviation from uniformity in inferred phase. The ordering of normal epithelial subtypes depended on the measure. Whether these differences reflect circadian clock disruption remains unresolved.

## Reproduce the checks

From the repository root, run the following command. The default check uses only the Python standard library and prints the ranks of the values transcribed from the slide 22 and 23 tables.

```sh
python3 slides_reproduction/deck_validation/audit_phase_tables.py
```

To repeat the independent bar-height measurements, use Python 3.10+ with PyMuPDF and Pillow installed, and pass the project's PDF export.

```sh
python3 slides_reproduction/deck_validation/audit_phase_tables.py --pdf /path/to/CronoConfMilanoBuffa.pdf
```

The optional check reads the original embedded slide 21 charts from the PDF with SHA-256 `d642096fad49149e92a1c67df060e01111bac3fe61b3b7046566ab56a185076c`. Both have 36 equal-width bins. The script reads the blue bar at each bin center and calibrates the height using labeled y-axis ticks. One pixel corresponds to about 0.00165 density units for malignant and 0.00072 for luminal epithelial cells. The reconstructed histogram areas are 1.0019 and 1.0007. The source values are figure estimates. The rank check uses the printed tables at their displayed precision. Slide 23 gives nominal p-values and counts of observations, without a donor count in the table.

## Next test for the presentation

The immediate target is the malignant–luminal difference on slide 23. The printed difference in V is 0.0355. If the original phase export is available, first reproduce N, V and R for both groups. Then weight each donor equally within each group and resample donors for an interval on the difference in V. Keep linked samples from a donor together. For overlapping minibulks, retain the donor IDs of the constituent cells and restrict new neighborhoods to a single sample. Report within-sample coherence separately from differences across donors. If the original export is unavailable, run the contrast in a named independent breast cohort and label the result as an independent test. Document which normal lineage, cell-count cap, model fit and gene panel were used.

An exact regeneration of slides 21–23 would need the original phase vectors and figure settings. The repository's `analyze_single_cell.py` fits an angle from a normal-reference PCA. It provides a sensitivity analysis for the biological comparison. The deck describes a modified CYCLOPS fit with KNN minibulks.

## Donor-weighted check in the Pal cohort

From the repository root with the project's Python environment active, run `python3 slides_reproduction/pal_phase_contrast.py`. The script reads normal_lp.tsv.gz, normal_basal.tsv.gz and malignant_tnbc.tsv.gz from `slides_reproduction/data/pal/`. Results go to `slides_reproduction/results/slide23_pal/donor_weighted_V_R.tsv`.

Each comparison uses triple-negative breast cancer cells and a separate normal-reference PCA fit. The normal groups are luminal progenitors and basal cells. Slide 23 lists luminal progenitors and luminal epithelial cells separately, so the 0.0355 malignant–luminal epithelial gap is not a numerical target for the progenitor comparison. The check uses the previous 17-gene Pal panel (the repository list excluding RORB), cells with any detected panel gene, a cap of 500 cells per sample and seed 321. It compares unsmoothed cells with cosine KNN smoothing over up to 50 cells within each sample, using a full SVD for the PCA.

Each donor has equal weight in its group, shared equally among that donor's analyzed cells. V measures departure from a uniform angular distribution. R is the length of the group's weighted mean unit vector. The difference is malignant minus normal. Exploratory 95% percentile intervals use 2,000 donor resamples, keeping any shared donor identities together. They condition on the fitted axes and selected cells. Small donor counts and use of the normal donors to train the PCA limit the inference. Whether these PCA angles measure circadian time remains open.

The earlier unsmoothed sample summaries retain directions and within-sample resultant lengths, sufficient to recover donor-weighted cell R. Running the same command with `--saved-only` on those outputs gives these results for 8 malignant and 11 normal donor IDs per comparison.

| Normal reference | Malignant R | Normal R | Difference | Exploratory 95% interval |
| --- | ---: | ---: | ---: | ---: |
| Luminal progenitor | 0.4773 | 0.1668 | 0.3106 | 0.2019 to 0.3903 |
| Basal | 0.2053 | 0.1661 | 0.0392 | −0.0891 to 0.1830 |

Changing the reference changes the fitted coordinates even for the same malignant cells. Recovering V requires the full angular distribution. The cell-export run is summarized below.

### Result for slide 23

In the completed Pal run, the malignant-minus-normal Kuiper V differences were +0.1343 (luminal progenitor reference) and −0.0722 (basal reference) without smoothing. The basal interval includes zero. With 50-neighbor smoothing both differences were positive, +0.5876 and +0.4996. The corresponding increases in the gap were approximately 0.4533 and 0.5718. The intervals in the output apply to each group difference within a fit. They do not quantify uncertainty in the change between smoothing settings. See [the user-run output](pal_reported_phase_contrast.tsv), transcribed to four decimals from the terminal.

Suggested talk wording: “In an independent breast cohort, malignant cells showed greater departure from uniform inferred phase than either normal reference after 50-neighbor smoothing. Without smoothing the contrast depended on the normal reference. The biological source of the clustering remains unresolved.”

### Negative control for the smoothing result

Run `python3 slides_reproduction/pal_phase_contrast.py --shuffle-control` from the repository root. The command shuffles each gene’s nonzero normalized expression values among cells detecting that gene in the same sample, using seed 321. It preserves the exact cell-by-gene detection mask and each sample’s marginal distribution for each gene. For each of 99 shuffled panels it rebuilds neighborhoods and refits the normal PCA at k=0 and k=50, using the same shuffled panel for both settings. It writes `results/slide23_pal/within_sample_shuffle_V.tsv` under slides_reproduction.

Read `V_gain` as the increase in the donor-weighted V gap from k=0 to k=50. If the observed gain is common under shuffling, the retained detection patterns and sample-specific gene distributions can generate a similar increase without the observed pairing of nonzero expression magnitudes. If it exceeds the shuffled gains, that pairing merits investigation. Technical structure can also induce magnitude correlations. The shuffled range is a model-control distribution, distinct from the donor-bootstrap intervals.

### Completed shuffle control and verdict for the talk

The observed luminal-progenitor smoothing gain was 0.4534, close to the shuffle median of 0.4495. In 43 of 99 shuffles the gain equaled or exceeded the observed value. The final smoothed gap (0.5876) was near the upper end of its shuffle distribution (4 of 99 equaled or exceeded it). The gain itself was typical under this control.

The basal gain was 0.5717, above all 99 shuffled gains (median 0.4412). Both endpoints contributed. Before smoothing, the observed gap was −0.0722 versus a shuffle median of +0.0094. After smoothing it was +0.4996 versus +0.4519. Thus the shuffled panels already produced a large positive smoothed gap, and the original basal run started unusually low. Zero exceedances in 99 draws gives limited tail resolution. These comparisons describe a fixed cohort under a specific shuffle. The control preserves cell-by-gene detections, so a signal encoded in those detections can persist. See [the six reported rows](pal_reported_shuffle_control.tsv).

**Suggested slide 23 title.** “Malignant cells show the largest deviation from uniform inferred phase in the displayed analysis.”

**Suggested slide 26 speaker note.** “In the Pal breast cohort, smoothing increased the malignant–normal phase-distribution difference with both normal references. The luminal-progenitor increase was typical under a within-sample shuffle, while the basal increase exceeded all 99 shuffled gains. The inferred distributions alone do not establish clock disruption.”

This independent analysis uses Pal PCA angles. Its conclusions qualify the biological interpretation of the original CYCLOPS slides. The next test for slides 24–25 is to exclude the genes being evaluated from neighborhood construction and phase fitting, then evaluate their phase patterns in held-out donors. Testing a 24-hour interpretation also requires credible timing information.

## Slides 24–25 · do the inferred angles predict held-out genes?

Slide 25 contains a specific comparison for CSNK1D and CSNK1E. In the malignant chart their red high-expression bars coincide. In the pooled normal epithelial chart the CSNK1E bar precedes the CSNK1D bar. Measuring the centers in the original 871 × 711 pixel panels gives an unsigned separation of about 4.5 on the figure's 24-unit axis in normal epithelium and zero in malignant cells. The x-axis spans about pixels 51–858. The malignant bars occupy x=102–151 for both genes, and the normal bars span x=269–352 (E) and 421–503 (D). These are readings of high-expression windows. The sign of an angular difference can flip with PCA orientation, so the primary comparison is separation. The Pal pilot detection tables put these two genes above 28% detection in each group, making them practical targets in this sparse panel. This pair-specific test does not validate all rows in the heatmap or establish a 24-hour period.

Run `python3 slides_reproduction/pal_heldout_peaks.py` from the repository root with the project environment active. It uses the same three Pal exports as the slide 23 check. Results are saved in `slides_reproduction/results/slide25_pal/summary.tsv` and `heldout_donors.tsv`.

- Withhold both target genes together. Use the other 15 genes to select cells with a detectable predictor, cap each sample at 500 cells (seed 321), and fit angle coordinates. The library-size denominator excludes both targets. Repeat with no smoothing and with up to 50 neighbors within each sample. Target expression stays unsmoothed. Each held-out sample can supply its own within-sample neighbors.
- Leave out one donor across all groups per fold. Fit the scaler and PCA only on the remaining normal donors. Within each group, train both expression models on the other donors with equal donor weight. The baseline uses log target-excluded library size and the number of detected predictor genes. The phase model adds sine and cosine of the fitted angle. Center outcomes and regressors within each sample, including the test sample, to evaluate within-sample patterns. This score measures prediction of relative expression within a sample.
- Read each gene's skill as one minus the ratio of donor-averaged test mean squared errors (phase model / baseline). Positive skill means improved prediction. The adjacent donor counts show how widespread that improvement was. Inspect unsmoothed results first, then compare the smoothed results.
- Estimate each gene's first-harmonic peak separately in each held-out donor, adjusting for the same covariates. Summarize the median unsigned separation on a 0–12 half-cycle scale. For this descriptive estimate require at least ten detected cells per target, a full-rank design, nonzero fitted amplitudes and a condition number of at most ten for the two phase terms after removing the baseline terms. The prediction scores retain donors with weak peak estimates. Inspect the eligible donor counts and avoid interpreting spacing when prediction is poor. A single harmonic cannot resolve multiple peaks.
- Evidence for the slide's pattern would require both genes to be predictably associated with phase and nearer fitted peaks in malignant cells than in normal cells. Look for agreement across donors, reference lineages and smoothing choices. Pal's normal subgroups, its untimed PCA angles and its harmonic peak estimator differ from the deck's pooled epithelial group, modified CYCLOPS fit and displayed windows.
