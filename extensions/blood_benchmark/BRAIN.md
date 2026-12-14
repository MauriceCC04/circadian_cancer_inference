# Many people, one timed sample each: human prefrontal cortex (GSE71620)

**Status (2026-12-13):** design, stop rule and code written before any GSE71620 expression was analysed.
Code: `brain.py`; tests: `tests/test_brain.py`.

## Why

The blood runs left two findings:

* **blood_v1** (README): the PENN-style hybrid tied CYCLOPS once both removed each person's mean.
* **single_v1** (SINGLE.md): with one sample per person, the hybrid failed (5.91 h, near chance). Its
  gene screen had only about 19 training samples. Fixed reference rhythms did best (3.82 h), but that
  comparison was not pre-registered.

Tumours give one untimed sample per patient. Two questions follow, and this test answers both:

1. **Method.** With one sample per person and enough people, do rhythms learned from timed training
   donors beat CYCLOPS?
2. **Data.** With enough people, does the data-driven screen recover (the "better data" question)?

GSE71620 (Chen et al., PNAS 2016) is the only open human set found with many people, one timed sample
each, and a ready expression table. It covers 210 donors and two orbitofrontal areas (BA11, BA47), on the
Affymetrix Human Gene 1.1 ST array (RMA). Time of death (TOD) is recorded for 146 donors, as hours relative
to sunrise. The other candidates (GSE45642, GTEx, the skin sets and GSE233242) were set aside because their
timing is either not public or too coarse; see the dataset check in the thread.

## Design

* **Units.** One area per run; every sample is a different donor. BA11 is primary and BA47 is the
  replication. The same donors appear in both areas, so BA47 is a replication across areas, not across
  people. Donors without TOD are dropped and counted.
* **Answer key.** TOD mod 24 h. TOD is a noisy proxy for internal clock phase: manner of death, agonal
  state and post-mortem interval all add error, so even a perfect method has a floor above 0 h.
* **Splits.** 5 folds by donor (seed 20261213). Each fold's training donors are subsampled to 20, 40, 80
  or all (about 117) donors; the subsampled sizes use 5 random subsets each. Test donors are always the
  whole held-out fold.
* **Centring.** Genes are centred on the training donors' mean. No step uses a donor's own mean (there is
  only one sample).
* **Scoring.** Phase is calibrated (rotation and reflection) on the training donors' TOD. The score is the
  absolute circular error in hours, averaged over repeats per donor, then over donors.

### Arms

| Arm | Uses training times for | Description |
|---|---|---|
| `supervised_ref` | gene choice and cosines | **Candidate.** Cosinor on the training donors' TOD. Keep the 100 genes with the highest partial R² among the top 75% by mean. Fit a global amplitude scale on training. Read each held-out donor's phase alone from the fixed cosines. This is the "fixed reference rhythms" idea, with the reference built from timed donors of the same tissue. |
| `hybrid_datadriven` | calibration only | The PENN-style screen: clock-gene PCA seed, then 5 passes of cosinor screen (top 100) and phase refit, with no times. |
| `cyclops_seed` | calibration only | CYCLOPS on the clock-gene seed list (eigengenes, 300 epochs, seeds 1–3 at full size). |
| `cyclops_supgenes` | gene choice | CYCLOPS on the 200 genes `supervised_ref` would choose. Same genes, different model: this isolates the model. |
| `clock_pca` | calibration only | Simple baseline: the first two principal components of the clock genes. |
| `penn` | calibration only | Optional (torch): the faithful PENN 2024 reimplementation. |

Supervision differs by design: `supervised_ref` uses training times to choose and fit genes; the others
use times only to calibrate. That difference is the method being tested, and it is legitimate for tumours:
the training set would be timed normal tissue, and the target untimed tumours.

## Stop rule (fixed before the run)

On BA11, at full training size:

* **B1, beats the comparators.** `supervised_ref` beats each of `cyclops_seed`, `cyclops_supgenes` and
  `clock_pca` by at least 0.5 h. The upper end of the 95% donor-bootstrap CI of the paired difference must
  be below 0.
* **B2, not chance.** It beats a time-permutation null, p ≤ 0.01. The null uses 199 permutations: the
  training TOD are permuted, then gene choice, cosines and calibration are all refitted.
* **B3, useful.** Its error is ≤ 4.0 h (chance is about 6 h).
* **B4, replicates.** On BA47, `supervised_ref` beats `cyclops_supgenes` with the CI upper end below 0.

**SUPPORTED** if B1–B4 hold: the next step is the cancer test, a timed normal-tissue reference applied to
untimed tumours, with a matched-tissue reference. Otherwise **STOP**: report which check failed. A weak or
unstable phase is a valid outcome.

Pre-declared reading of the learning curve (information, not a stop check):

* The data-driven screen **catches up** if, at full size, `hybrid_datadriven` is within 0.5 h of
  `supervised_ref` (point estimate) and beats `cyclops_seed` by at least 0.5 h with CI below 0. Then the
  "better data" explanation for single_v1 holds, and the screen stays as an option for untimed training
  data. Otherwise it is dropped.
* The curve also shows how many timed donors a reference needs: the smallest size within 0.3 h of the
  full-size error.

## Synthetic check

`--source synthetic --reps 2 --seeds 1 --permutations 19 --cyclops-epochs 100`, 24 s. The synthetic set
has 146 people, one sample each, person offsets, and recorded time equal to internal time plus 1 h noise.

| Training donors | supervised_ref | hybrid_datadriven | clock_pca | cyclops_supgenes | cyclops_seed |
|---|---|---|---|---|---|
| 20 | 2.85 h | 4.64 h | | | |
| 40 | 1.82 h | 2.75 h | | | |
| 80 | 1.45 h | 1.74 h | | | |
| all | 1.31 h | 1.48 h | 2.69 h | 3.20 h | 4.86 h |

B1 and B3 pass. B2 cannot pass with 19 permutations (minimum p = 0.05); the real run uses 199. The pipeline
runs end to end; synthetic numbers say nothing about brain.

## Running it

Data go in `slides_reproduction/data/brain/`: `GSE71620_series_matrix.txt.gz` and
the platform file GEO lists for GSE71620 (`GPL*_family.soft.gz`, exactly one in that folder).

```
python extensions/blood_benchmark/brain.py --check
python extensions/blood_benchmark/brain.py --source geo --region BA11 --arms supervised_ref hybrid_datadriven cyclops_seed cyclops_supgenes clock_pca penn --out extensions/blood_benchmark/results/brain_v1_BA11
python extensions/blood_benchmark/brain.py --source geo --region BA47 --arms <same> --out extensions/blood_benchmark/results/brain_v1_BA47
```
