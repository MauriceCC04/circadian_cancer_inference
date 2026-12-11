# Transferring reference anchoring to human tissue, toward breast (pilot)

**Status (2026-12-11):** code, tests and synthetic checks for two analyses that run in one job:
reference transfer (`human_transfer.py`) and clock-seeded discovery (`human_seed.py`). Not yet run
on the GEO data.
This is an extension (slide 26 future work), not part of the slide reproduction.

## Why this step

On GSE145197 mouse liver the only approach that recovered collection time was a timed reference:
fix each gene's rhythm from an independent timed series (Atger liver), estimate only levels and
phase, and read phase in clock hours. With 100 reference genes the error was about 0.8 h and
bunched collection times stayed bunched (`../timed_objectives/results/droin_expand_v1/RESULTS.md`).
Untimed DCPR, PENN and CYCLOPS-style training added nothing over their own starting order.

That result used a reference from the same species, tissue and light schedule. For breast there
is no timed human breast series, so a breast analysis must borrow rhythms from other tissues. The
first question is therefore not about cancer: **how much error does borrowing a human reference from
another tissue add, and is any of it a constant offset that breast could not calibrate?**

## Feasibility verdict

Checked on 2026-12-11 against the GEO, Zenodo and dissertation records linked below.

| Source | What it has | Timing | Use here |
|---|---|---|---|
| [GSE112660](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112660) (Wu et al. 2018 PNAS) | Forearm epidermis (laser capture), 20 men × 12:00, 18:00, 00:00, 06:00; HG-U219 arrays; processed values in the series matrix. Timed titles `GSS0392_<subject>_M_<hhmm>`. Also 219 untimed women | Clock time per biopsy | Pilot: timed target and reference |
| [GSE139300](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139300) | Dermis from the same 20 men and biopsies, same platform; untimed women at three body sites | Same | Pilot. Epidermis and dermis of one biopsy share the collection moment: a two-tissue, same-time pair like tumour and adjacent normal |
| [GSE108539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108539) (Perrin et al. 2018 eLife) | Vastus lateralis, 10 men × 6 biopsies every 4 h (57 samples), RNA-seq normalised counts (14.5 MB) | Clock time per biopsy | Pilot: a different tissue, people, lab and platform. Column layout of the counts file not yet seen; the loader fails loudly and the skin arms still run |
| [GSE87761](https://pmc.ncbi.nlm.nih.gov/articles/PMC6389935) (Christou et al. 2019) | Subcutaneous adipose, 7 men × 5 biopsies, constant routine | Relative to melatonin onset, not clock time | Later: breast stroma is mostly adipose; needs a DLMO-to-clock assumption |
| GTEx v8/v10 breast, adipose, skin | Public expression; donor id in each sample id, so same-donor tissue pairs are public | Time of death is protected (dbGaP phs000424) | No absolute validation. Same-donor breast–adipose pairs give a normal two-tissue null for the paired contrast |
| [Talamanca, Gobet & Naef 2023](https://zenodo.org/records/7215362) (Science) | Rhythm fits for 46 GTEx tissues including breast (Table S3, 2.1 GB, CC BY-NC-ND) | Phases relative to a donor phase defined in skeletal muscle (CHIRAL); time of death used from protected data | Later: a breast-specific reference; the muscle series above could map its phase to clock time. Columns not yet inspected |
| TCGA-BRCA | Repo holds an 18-gene TPM panel and 112 tumour + solid-tissue-normal barcodes (`slides_reproduction/data/tcga_brca_tpm.tsv`); full STAR counts are open at GDC | None recorded. Tumour and adjacent normal of a patient come from one operation, so they share collection time | Breast step: paired contrast needs no time label |
| CYCLOPS 2.0 ([Hammarlund 2025 dissertation](https://researchdiscovery.drexel.edu/esploro/outputs/doctoral/CYCLOPS-20-improving-and-applying-circadian/991022064341804721)) | Covariate-aware CYCLOPS applied to breast cancer and GTEx | — | Prior claim (luminal A rhythms reprogrammed). No public code found, so it cannot be benchmarked |
| [Shilts, Chen & Hughey 2018](https://peerj.com/articles/4327) (PeerJ) | Clock-gene co-expression distance, tumour vs normal across TCGA | — | Prior evidence of disrupted clock co-expression in tumours; relative, not phase |

**Verdict.** Absolute collection-time validation in human breast is not possible with public data:
no timed breast series exists, GTEx time of death is protected, and TCGA records no time. Two
things are feasible:

1. Measure how anchoring transfers across human tissues with known biopsy times (this pilot). The
   size of the cross-tissue offset bounds how wrong a borrowed reference could be in breast.
2. A paired tumour–normal contrast in TCGA-BRCA. Both samples of a patient share collection time,
   so their phase difference needs no time label. It is calibrated against same-time two-tissue
   pairs in healthy people (epidermis–dermis here, breast–adipose in GTEx).

## The pilot (`human_transfer.py`)

Reference fit: per gene, a cosinor on clock time with one intercept per subject. Designs:

| Design | Reference from | Stands for |
|---|---|---|
| `within` | The target tissue, leave one subject out | Best case (like Atger → Droin) |
| `cross` | One other tissue | Borrowing from a single tissue |
| `leave_tissue` | The two other tissues, coefficients averaged | **Breast's situation** |
| `pooled` | All three, leave one subject out | A common reference for paired contrasts |

Where the reference shares people with the target (epidermis and dermis), the target subject is
left out of every reference tissue in its fold. Panels: `clock` (21 named clock genes, kept if
reference partial R² ≥ 0.3, fixed before any run), `top30` and `top100` (most rhythmic genes shared
by all datasets; for pooled references, ranked by the weakest tissue and required to peak within
3 h across tissues). Estimators are `projection` and `anchored`, imported unchanged from
`../timed_objectives/anchored.py`. Gene levels come from the target cohort without labels.

Readouts (`summary.tsv`): absolute error in hours against the recorded biopsy time; `bias_hours`
(one constant offset); `mae_after_bias_hours`; a null that shuffles times within each subject;
amplitude relative to the reference. `pairs.tsv`: epidermis minus dermis inferred phase for the
same biopsy under one common reference (truth: zero up to a fixed tissue offset).

### Continue criterion (fixed before the run)

Go on to the breast step if, for the `clock` panel and a reference that excludes the target tissue
(`leave_tissue`, or `cross` from the most distant tissue if muscle cannot be loaded):

1. permutation p ≤ 0.01 in every target tissue;
2. `mae_after_bias_hours` ≤ 2.5 h in every target tissue (about the published single-sample
   epidermis error, 2.5 h, in [Wu et al. 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7441562));
3. epidermis–dermis same-biopsy pairs under a common reference: circular SD of the difference ≤ 2.5 h.

The largest |`bias_hours`| across targets is carried forward as the absolute-time uncertainty for
breast. If it exceeds 3 h, breast results are reported as relative phase only. If 1–2 fail while
`within` passes, anchoring does not transfer across human tissues; the next move would be a
breast-specific reference from Talamanca et al. Table S3, not a cancer contrast.

### Run

```bash
python -m unittest discover -s extensions/human_transfer/tests -v              # ~10 s
python extensions/human_transfer/human_transfer.py --source synthetic --out /tmp/ht_syn   # ~20 s
bash extensions/human_transfer/fetch_data.sh                                   # ~230 MB, login node is fine
sbatch --account="$(whoami)" --partition=stud --qos=stud --job-name=human_tx \
  --cpus-per-task=4 --mem=8G --time=01:30:00 \
  --output=logs/%x_%j.out --error=logs/%x_%j.err extensions/human_transfer/run_human.slurm
```

Outputs of `human_seed.py` go to `results/human_seed_v1/` (`summary.tsv`, `vs_slides.tsv`,
`enrichment.tsv`, `per_sample.tsv`, `selected_genes.tsv.gz`, `run_config.json`). Outputs of
`human_transfer.py` go to `results/human_timed_v1/`: `summary.tsv`, `per_sample.tsv`, `pairs.tsv`,
`genes_used.tsv`, `clock_reference_by_tissue.tsv` and `run_config.json` (arguments, dataset
summaries, versions, load warnings). `fetch_data.sh` writes checksums to
`slides_reproduction/data/human_timed/PROVENANCE.txt`.

Synthetic check (`results/synthetic_smoke/`, tissue offsets 0, +1 and −1.5 h built in): `within`
top30 errors 0.6–0.8 h; `cross` biases match the built-in offsets (for example −0.96 h for an
epidermis reference read on dermis); epidermis–dermis pairs differ by −0.9 to −1.1 h with circular
SD 1.3 h (top30) and 2.7 h (clock, 4 genes). This checks the code, not biology.

## Clock-seeded discovery on the same human series (`human_seed.py`)

On mouse liver the `clock_seed` arm of `../timed_objectives/donorscreen.py` beat the slides' pipeline
(1.8 h against 3.1 h, 10 mice, `../timed_objectives/results/droin_clockseed_v1/RESULTS.md`): the clock
panel gives a rough order, a PENN-style cosine screen keeps 100 non-clock genes, and held-out units
are read from those alone. Ten mice at four times cannot show that this generalises. The human
series here are independent and larger (20 men × 4 times; 10 men × 6 times), so the same job tests it.

- `donorscreen.train_fold` is imported unchanged; each biopsy plays the role of a donor pseudobulk.
  Leave one subject out. All 25 `HELD_OUT_CLOCK` names are removed before the screen.
- Arms: `clock_panel`, `clock_seed`, `clock_seed_iterate`, and the slides baseline (frozen
  `cyclops_uniformity` objective on the clock panel; epochs raised to 2,000 because a fold has only
  60–80 samples).
- Inputs: `raw` and `centred` (each gene centred within subject). Only `raw` applies to a single
  biopsy, such as a TCGA sample.
- Scoring as in `donorscreen`: rotation and reflection learned from training subjects' times; null
  permutes times within subject and repeats registration; per-subject paired difference against the
  slides baseline with a bootstrap CI (`vs_slides.tsv`).
- Independent check: share of learned genes that are rhythmic in another tissue's timed series with
  different people (muscle for skin, epidermis for muscle), against the share among candidates
  (`enrichment.tsv`). This plays the role Atger enrichment played in liver.

What would count as replication (fixed before the run): in at least two of the three tissues on
`raw` input, `clock_seed_iterate` beats `slides` with a bootstrap CI excluding zero, has permutation
p ≤ 0.01, and its learned genes are enriched for rhythm in the other tissue (share at least twice
the candidate share).

Synthetic check (`/tmp` only, not committed): errors 0.3–0.6 h for the seeded arms against 0.8–1.8 h
for the slides baseline, learned genes 2–4× enriched. This checks the code, not biology.

## Breast step, if the pilot passes

- Data: GDC STAR counts for the TCGA-BRCA patients with tumour and solid-tissue-normal samples;
  GTEx breast, subcutaneous adipose and skin from the same donors.
- Reference: the one chosen in the pilot, fixed before any breast data are scored.
- Readouts: tumour minus normal phase difference per patient (circular mean and SD) against the
  same-time two-tissue null; tumour/normal amplitude ratio; stratified by purity, adipocyte and
  epithelial content, PAM50 subtype and plate.
- What could then be claimed: whether a tumour's clock-gene state departs from its own adjacent
  tissue more than two healthy tissues of one person depart from each other. Not established by
  this: "clock disruption" in itself. With trusted amplitude, damped rhythms and shifted phase are
  confounded; adjacent normal is not healthy tissue; composition differs between the pair members;
  operations cluster in daytime, so only the anchored estimator should be used for concentration.
