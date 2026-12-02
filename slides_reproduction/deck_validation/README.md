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
