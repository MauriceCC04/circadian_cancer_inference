# A PENN-style hybrid vs CYCLOPS on human blood time courses

**Status (2026-12-13):** design, stop rule and code written before any blood expression was analysed.
Synthetic checks only so far. Loaders follow the GEO metadata summary (`fetch_geo_metadata.sh`).

## Question

Can a method that **selects rhythmic genes from the data and fits each as a cosine of phase**, as
PENN does, but starts from reference rhythms, recover clock time in held-out people better than
CYCLOPS? GSE145197 liver could not answer this. With 4 collection times, spacing is not identifiable,
so a fixed reference wins by construction (`../singlecell_pilot/results/droin_attr_v1`). Blood time
courses sample each person 7–15 times around the clock, so spacing is identifiable from the data.
Many people means held-out people can be scored.

## Data

| Role | Study | People | Sampling | Platform |
|---|---|---|---|---|
| Development (5-fold by person) | GSE39445, Möller-Levet 2013, control condition | 24 (221 control samples) | every 3 h | Agilent custom |
| Transfer test | GSE48113, Archer 2014, control condition | 22 (147) | every 4 h | same Agilent |
| External reference (gene cosines, seed) | GSE56931, Arnardottir 2014, control condition | 14 (130) | every 4 h | Affymetrix custom |
| Later | GSE113883, Braun 2018 | 11 (153) | every 2 h | RNA-seq |

Counts are from the [TimeSignature compilation](https://genomemedicine.biomedcentral.com/articles/10.1186/s13073-017-0406-4/tables/1)
and [Braun et al. 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6166804). They are checked against the series
matrices in `GEO_SUMMARY.txt`. The perturbed conditions (sleep restriction, forced desynchrony,
sleep deprivation) are kept out of the pilot. They are the later clock-disruption test.

Times are the clock time of each blood draw. Reported "error" is the shortest circular distance in
hours between predicted and true draw time, averaged within each held-out person, then over people.

## Arms

All arms see training people's expression without times. Times enter in one place: the rotation and
reflection that map training-sample phases onto training draw times. That mapping is applied unchanged
to held-out people. Every arm is scored the same way, as absolute clock time. Code: `methods.py`.

| Arm | What it is | Role |
|---|---|---|
| `hybrid` | Seed phases from the reference's clock genes → cosinor screen of non-clock genes on training people (person-centred, top 100 by partial R²) → per-gene cosine refit, shrunk halfway toward the reference (λ = 1) → phase re-inference with fixed cosines and per-person mesor → repeat 5×. Held-out people: genes and cosines frozen, only their mesor and phases estimated | **candidate** |
| `cyclops` | CYCLOPS as published: seed cyclers (the reference's top 200 rhythmic genes, standing in for the mouse-atlas list) → standardise → eigengenes (85% variance, ≤ 8) → circular autoencoder, no uniformity term. 3 seeds | **baseline, intended inputs** |
| `cyclops_centred` | the same with each person's mean removed first | matched to the hybrid's centring |
| `slides` | frozen slides model: CYCLOPS encoder + uniformity loss on the slides clock panel. 3 seeds | frozen reproduction |
| `clock_pca` | PCA angle of person-centred clock genes | simple baseline |
| `penn` | faithful PENN 2024 reimplementation (`../faithful_methods/penn2024.py`), all genes. 3 seeds | published comparator |
| `chiral` | official CHIRAL on its 12 clock genes, training and held-out samples ordered jointly (transductive). 3 seeds | published comparator (benchmark leader) |
| `frozen_ref` | reference cosines fixed (top 100 non-clock genes), per-person mesor and global amplitude fitted without times | no data-driven step |
| `seed_only` | the hybrid's seed alone (`frozen_ref` on the reference's clock genes) | |
| `hybrid_1iter`, `hybrid_noshrink`, `hybrid_pcaseed`, `hybrid_datadriven` | one pass; λ = 0; seed from `clock_pca`; clock-PCA seed and λ = 0 (no external timing at all, the purest PENN-style variant) | one factor at a time |
| `cyclops_hybrid_genes` | CYCLOPS on the hybrid's final 100 genes | matched features |

`penn` and `chiral` need torch and R, so they run on the cluster. If either fails to run, that is
reported, and the stop rule does not depend on them.

## Stop rule (fixed before the run)

Development study, 5-fold cross-validation by person (fold assignment seeded, 20261213). Paired
differences per person, bootstrap over people (9,999 draws). For stochastic baselines the first seed is
primary, and the seed range is reported.

* **H1, beats CYCLOPS.** `hybrid` is better than each of `cyclops`, `cyclops_centred` and `slides` by
  at least 0.5 h, with the 95% CI below 0.
* **H2, not chance.** `hybrid` CV error is below the time-permutation null: training draw times are
  permuted before calibration (999 permutations), with p ≤ 0.05.
* **H4, transfers.** Fitted on all development people and scored on GSE48113, the error is at most the
  CV error + 0.5 h.

**Continue** to the full benchmark only if H1, H2 and H4 all hold. The full benchmark swaps the study
roles, adds GSE113883 and scores the perturbed arms. Otherwise report the result as it is.

Reported without being stop checks:
* `hybrid` vs `frozen_ref` and `seed_only`: does the data-driven step add anything over the reference?
* `hybrid_datadriven`: does the method still work with no external timing (the PENN-style claim)?
* 20 shuffled-reference draws. Every reference gene keeps its amplitude but gets a random phase,
  and the seed, screen, shrinkage and fit are rerun. A hybrid that is insensitive to this is
  data-driven. One that collapses relies on the reference.

Synthetic check (`--source synthetic`, before any real data): all core arms run. Results:
- `hybrid` 0.99 h CV and 0.88 h transfer;
- `cyclops` 4.02 h, `cyclops_centred` 2.37 h, `slides` 2.56 h, `clock_pca` 1.39 h;
- `hybrid_datadriven` 1.00 h;
- shuffled-reference draws 1.03–1.09 h.

The synthetic data have a strong shared rhythm, so the seed hardly matters there. Real blood is where
that is tested.

## Running it

```bash
bash extensions/blood_benchmark/fetch_geo_metadata.sh        # step 0, metadata and series matrices
python extensions/blood_benchmark/run_blood.py --source synthetic --out /tmp/bb_syn
# cluster (penn needs torch; chiral needs R and CHIRAL.R)
python extensions/blood_benchmark/run_blood.py --source geo --arms <core + penn chiral> \
  --out extensions/blood_benchmark/results/blood_v1
```

Outputs: `per_sample.tsv.gz`, `summary.tsv`, `paired.tsv`, `null.tsv`, `decision.tsv`, `run_config.json`.
`run_config.json` records the command, git commit, SHA-256 of code and data, the seeds and the verdict.

## Result: blood_v1 (2026-12-13), verdict STOP

Run on the Mac, about 4 min: `python3.12 run_blood.py --source geo --arms <all 12 core arms> penn --out results/blood_v1`, seeds 1–3, 5 folds by person (fold seed 20261213), 20 shuffled-reference draws, 999 time permutations, 300 CYCLOPS epochs. Development GSE39445 controls (24 people, 221 samples), transfer GSE48113 controls (22 people, 145 samples; GSM1168837 dropped, no draw time), reference GSE56931 baseline (14 people), 11,662 shared genes. CHIRAL not run (CHIRAL.R not on this machine). Code at 236aa56; data hashes in `run_config.json`.

Mean absolute clock-time error per held-out person, hours (CV / transfer): hybrid 3.34 / 2.93; cyclops_centred 3.38 / 3.16; frozen_ref 3.82 / 3.06; clock_pca 4.10 / 3.85; hybrid_datadriven 4.36; slides 4.93 / 5.55; penn 5.26 / 5.26; cyclops 5.28 / 6.05.

Stop checks: H1 fails. The hybrid beats published-style `cyclops` by 1.94 h (95% CI −2.66 to −1.20) and `slides` by 1.59 h (−2.04 to −1.16), but ties `cyclops_centred` (−0.04 h, −0.68 to +0.61). H2 passes (time-permutation p = 0.001). H4 passes (transfer 2.93 h ≤ CV + 0.5 h).

What this supports:
* Most of the gain over CYCLOPS comes from removing each person's mean before fitting. CYCLOPS given the same centring matches the hybrid. The cosine readout adds nothing measurable beyond that.
* The gain needs external reference rhythms. With shuffled reference phases the hybrid scores 5.18 h (20 draws, 4.06–5.66). The fully data-driven variant (4.36 h) is worse than clock-gene PCA (4.10 h). Starting from the reference, the data-driven refit helps: 0.48 h better than the frozen reference and 1.24 h better than the seed alone (CIs exclude 0).
* PENN (faithful 2024 reimplementation) is no better than published-style CYCLOPS on these data.
* Per-person centring needs several samples per person, so this result does not carry to one-sample-per-patient tumour data.

Next test (not run): one sample per person, no per-person centring in any arm, scored on held-out people, to match the tumour setting.
