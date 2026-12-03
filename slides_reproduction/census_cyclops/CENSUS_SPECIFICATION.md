# Census recovery, cohort freeze and expression export

## Execution status

The software and synthetic integrity checks are implemented. **No biological Census cohort or expression matrix has been recovered in this execution environment.** Direct public-data endpoint probes returned HTTP 403, and the optional Census/TileDB-SOMA/AnnData dependencies are unavailable here. These are technical access/dependency failures. They do not establish that the biological data are irrecoverable.

The original presentation's Census membership remains undisclosed. The supplied PDF has no release, query, dataset list, donor list or preprocessing appendix. The following is a declared **approximate reconstruction**, fixed before fitting expression data. A configuration file by itself is not a frozen cohort; `freeze.json` is written only after actual observation IDs and source dataset versions have been recovered and verified.

## Recoverable original specification versus reconstruction

| Original slide information | Reconstruction | Reason and consequence |
|---|---|---|
| Census, human mammary/breast populations | Census **2025-11-08**, non-spatial `homo_sapiens` RNA | Resumes the release already queried in prior work; original release unknown. Never resolves `stable` or `latest`. |
| Ten populations in slide 23 | Query the **nine distinct cell-type labels**; construct pooled epithelial from the eight healthy-normal subtypes | “Epithelial (all)” is an aggregate, not a tenth cell-type ontology label. Cells remain unique rows. |
| Breast/mammary tissue | Exact `tissue_general` **or** `tissue` in `breast`, `mammary gland` | Wider than only tissue_general, still a declared approximation; no unreported ontology-descendant expansion. |
| Normal epithelial / malignant | Normal requires the disease token set to equal `{normal}`; malignant uses exact malignant-cell annotation | A nonmalignant epithelial cell in a tumor specimen is not relabeled healthy. Malignant annotation is an observational assumption, not validated cancer lineage inference here. |
| Multiple source studies implied | Require `is_primary_data == True`, preserve contributing dataset/version/collection | Avoid secondary representations where Census has identified duplication; residual source integration issues remain. |
| Gene-expression preprocessing unspecified | Default frozen reconstruction retains only documented **10x 3′ / 5′ UMI assay families** | Raw counts divided by whole-transcriptome `raw_sum` are not equivalent to length-normalized full-gene read assays. Recovery metadata retains every queried assay, and exclusions are recorded. |
| Donors mentioned, samples unspecified | Known donor labels scoped by collection; unknown labels stay blank; sample_key remains blank | Dataset IDs are never invented biological sample IDs. Cross-dataset donor-label reuse is flagged as ambiguous. |
| Six printed group counts total 209,704 | Preserve all cells satisfying the prespecified rules, without count-matching subsampling | Count agreement cannot establish cohort identity. Raw and excluded counts remain auditable. |
| 17/18 core and claimed 50/visible 40 panel ambiguity | Export the independently declared union of recoverable symbols, each mapped to a unique Ensembl ID | The default export target is 41 symbols (18 textual core ∪ 40 visible expanded ∪ 21 windows). It does not invent the ten undisclosed features. Training panels are chosen separately in model configuration. |

## Schema and scientific safeguards

The [official release notes](https://chanzuckerberg.github.io/cellxgene-census/cellxgene_census_docsite_data_release_info.html) identify release 2025-11-08 as Census schema 2.4.0 / dataset schema 7.0.0. Two changes affect this reproduction: disease fields can contain values separated by ` || `, and `feature_name` is not guaranteed unique. Consequently, a query such as `disease == 'breast carcinoma'` can miss multi-disease rows, and mapping an expression column by gene symbol alone can be ambiguous.

`metadata` queries all exact target labels without a disease equality filter. `freeze` tokenizes disease labels. A row labeled `normal || breast carcinoma` does not enter the healthy-normal reference. Known malignant cells are retained according to annotation; an accompanying normal-disease conflict is flagged and counted for inspection, not silently rewritten.

The [Census schema](https://chanzuckerberg.github.io/cellxgene-census/cellxgene_census_schema.html) defines `raw_sum` over the entire RNA count matrix. It is exported for every observation alongside `nnz`, `n_measured_vars` and other available technical fields. **Do not recompute the normalization denominator from the 41 selected genes.** For full-gene read assays, Census's normalized layer additionally divides by gene length; that is why this raw-count reconstruction uses the declared UMI assay restriction rather than quietly mixing both assay classes.

The [presence-matrix documentation](https://chanzuckerberg.github.io/cellxgene-census/notebooks/api_demo/census_dataset_presence.html) specifies indexing by dataset and feature **soma_joinid**, not row position. The module reads only the needed dataset-feature rectangle. A false value is conservatively labeled **absent or unavailable in source**; the schema can also make a source-wide all-zero feature false, so it is not asserted to prove that a gene was never assayed. It must not be used as evidence for measured biological zero expression.

Export fails by default if a requested symbol is absent or ambiguous, or if any selected gene is unavailable in any contributing dataset. An explicit `--missing-measurement drop-features` sensitivity drops such features **globally across all populations** and records the changed panel. It does not preferentially drop inconvenient studies or populations. Ambiguous symbols always require a separately justified symbol-to-Ensembl-ID mapping; they are never summed or chosen by the observed result.

## Files and integrity contract

Metadata recovery writes:

- `observations.tsv.gz`: every queried observation, including its original soma_joinid, source dataset, donor label, annotation, disease, tissue, assay and available technical covariates.
- `datasets.tsv`: source dataset IDs, **version IDs**, collection IDs, dataset soma_joinids and available titles/citations/DOIs.
- `spec.json`: exact recovery/inclusion specification.
- `metadata.json`: query, pinned release, package versions, schema columns, counts, evidence kind and source file hashes. This still says **not frozen**.

Freeze writes:

- `obs.tsv.gz`: one included cell per row, sorted by soma_joinid; `cell_id = release:soma_joinid`.
- `source_datasets.tsv`, `cohort_spec.json`, `cohort_counts.tsv`.
- `excluded_observations.tsv.gz`: excluded observations with explicit reasons.
- `freeze.json`: membership digest, specification digest, all source/output hashes, source counts, exclusions, missing populations, donor uncertainty, and `membership_frozen=true`. It always has `original_cohort_recovered=false`.

Expression export adds:

- `counts.npz`: `X` (raw float32 counts, cells × genes), `cell_id`, `feature_id` and `genes` arrays.
- `genes.json`: ordered symbol list; `feature_mapping.tsv`: requested symbols, uniquely mapped IDs and omissions; `gene_presence.tsv`: dataset-feature availability.
- `export.json`: completion status, all expression-file hashes, the frozen manifest hash, exact membership digest, declared panel omissions and package versions. The immutable freeze manifest is not edited when expression becomes available.

`load_frozen(directory)` verifies all hashes, row order, embedded cell IDs, gene order, feature IDs, positive whole-transcriptome totals and panel-sum bounds. It returns **`(obs, X, genes, metadata)`**. `obs.normal_pool` and identity flags are validated booleans. Missing expression output, a changed source, or a reordered/substituted matrix prevents model fitting.

`donor_key` uses `collection_id::reported_donor_id` only for known labels. `donor_identity_verified=false` records that Census labels alone do not prove biological identity. `donor_cross_dataset_ambiguity` flags repeated collection-scoped labels across datasets. `sample_key` is empty: a within-donor KNN procedure must call its scope donor, not sample. No donor-level analysis should count unknown donors as independent invented people.

## MacBook commands

Run from the existing repository root on the dedicated reproduction branch. Use the existing Python environment if compatible, or create an isolated Python 3.11/3.12 environment. The optional package list pins `cellxgene-census==1.17.0`, which the official release notes declare compatible with the selected LTS release; complete installed versions are recorded at execution.

```bash
python3.11 -m venv .venv-census-cyclops
source .venv-census-cyclops/bin/activate
python -m pip install --upgrade pip
python -m pip install -r slides_reproduction/requirements.txt
python -m pip install -r slides_reproduction/census_cyclops/requirements-census.txt

python -m slides_reproduction.census_cyclops.cohort metadata \
  --spec slides_reproduction/census_cyclops/census_cohort.json \
  --out results/census_cyclops/metadata_2025-11-08

python -m slides_reproduction.census_cyclops.cohort freeze \
  --metadata results/census_cyclops/metadata_2025-11-08 \
  --spec slides_reproduction/census_cyclops/census_cohort.json \
  --out results/census_cyclops/frozen_2025-11-08
```

Create the 41-gene union from the transcribed source panels, with a reproducible insertion order:

```bash
python - <<'PY'
import json
from pathlib import Path
panels = json.loads(Path('slides_reproduction/reproduction_specification/slide_gene_panels.json').read_text())
names = ('text_slide5', 'expanded_plotted_slide21', 'window_plotted_slide25')
genes = list(dict.fromkeys(g for name in names for g in panels[name]['genes']))
assert len(genes) == 41
out = Path('results/census_cyclops/export_genes.json')
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(genes, indent=2) + '\n')
PY

python -m slides_reproduction.census_cyclops.cohort export \
  --frozen results/census_cyclops/frozen_2025-11-08 \
  --genes results/census_cyclops/export_genes.json

python -m slides_reproduction.census_cyclops.cohort verify \
  --frozen results/census_cyclops/frozen_2025-11-08
```

If the export stops on absent/unavailable features, inspect `gene_presence_failed_export.tsv` and `feature_mapping_failed_export.tsv`. Resolve ambiguous symbols from independent annotation evidence. If a global feature-drop sensitivity is scientifically justified, rerun export with `--missing-measurement drop-features`; the changed panel will be recorded and cannot be called a full recovered panel. Completed freezes/exports are immutable by default; use a new directory for changed specifications.

## Synthetic checks and their boundary

```bash
python -m unittest discover \
  -s slides_reproduction/census_cyclops/tests \
  -p test_cohort.py -v
```

The tests exercise disease multivalues, healthy-reference inclusion, UMI restrictions, donor identity uncertainty, missing source versions, duplicate cells, source-file tampering, ambiguous symbols, joinid-based feature presence, reordered query axes, full frozen export loading and matrix/metadata substitution. A numeric-looking donor ID such as `001` must preserve its leading zeros across disk writes.

For the synthetic end-to-end harness, `write_synthetic_fixture(out, obs, X, genes)` requires explicit `cell_type` and whole-transcriptome `raw_sum`; optional donor IDs may remain unknown. It creates unmistakable synthetic dataset/feature identities and exercises the same freeze/export validations. `load_frozen(..., allow_synthetic=True)` is required. The default biological loader rejects such fixtures. Passing these tests validates software behavior; it does not demonstrate recovered circadian timing, or reproduce a biological cell-phase distribution.

