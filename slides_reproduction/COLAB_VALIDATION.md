# Continue the validation controls in Colab

Open `Circadian_Validation_Colab.ipynb` in Colab. It uses the tested CPU source at
`8008e6e171b064ee925aca61a9dde3228104dedf`, creates an isolated Python environment,
and runs the missing controls against the existing frozen input. Selecting a GPU
runtime does not accelerate this NumPy implementation. The previous GPU
continuation notebook is an older, separately patched numerical implementation;
do not apply its backend patch to this checkout.

## Transfer once

From the original Mac checkout's `slides_reproduction/` directory:

```bash
zip -r "$HOME/Desktop/census_colab_input.zip" \
  data/census/2025-11-08/frozen_feature_intersection \
  data/census/2025-11-08/analysis_feature_intersection.json
```

Upload the ZIP to `My Drive/circadian_colab/`. An existing ZIP containing these
complete paths can be reused. Include the entire frozen directory, including
every file referenced by its freeze/export manifests. A small review archive
such as `census_audit.zip` cannot supply the matrices needed for fitting.

Add a read-only Contents token for the private repository to Colab Secrets as
`GITHUB_TOKEN`, or use the secure prompt. The notebook passes it only in an
ephemeral Git subprocess environment. It does not save credentials in the
notebook, remote URL, or result files. The sparse checkout avoids downloading the
repository's unrelated raw bulk datasets.

## Run setup, then the controls you need

The setup cells mount Drive, fetch the pinned source, create an isolated local
virtual environment, install numerical dependencies, and preserve their exact
resolved versions under the chosen `RUN_LABEL`. They copy and safely extract the
input on local `/content` storage and invoke the repository's full input and
feature-availability verification. No live Census client or query is required.

Before fitting, the notebook tests exclusive file locking with a second process,
lock release, directory rename and byte hashes **on the selected Drive mount**.
Failure stops the workflow. These checks exercise the current mount's operations;
they do not prove cloud-sync completion or crash durability. The notebook has not
been run on live Colab here, so Drive support and available memory are not assumed.

Each analysis has its own cell:

| Analysis | Default full fit count |
|---|---:|
| Source/eligibility audit | 0 |
| Common versus separate fitting | 3 |
| Fixed-cell graph/model panel comparison | 8 |
| Observed baseline plus stratified permutation controls | 24 |
| Within-donor graphs and donor refits | 22 |
| Held-out genes and donors | 6, if all folds are feasible |

The full sequence requests 63 fits, each with the existing configured restarts.
It does not request the completed main pipeline or regularization grid. The
notebook keeps k=50, the configured 10,000-anchor cap, 200 epochs, three restarts,
and the existing 38-gene intersection configuration. A live peak-memory or runtime
benchmark is not available; full cohort metadata, matrix copies, and exhaustive
neighbor search can be substantial. Use a runtime with sufficient RAM and treat
resource limits as an execution constraint, not a reason to silently subsample.

Completed outputs are stored under
`My Drive/circadian_colab/<RUN_LABEL>/`. The final review cell creates a new compact
ZIP beside that directory and verifies its included files. Large arrays remain
in the run directory and are explicitly omitted from the review archive.

## Resume boundaries

Keep the same source pin, `RUN_LABEL`, inputs and configuration when reconnecting.
The notebook reinstalls the saved dependency lock and checks the recorded runtime
identity before fitting. The scientific checkpoint code additionally verifies
input contents, code, fit identities and output hashes. Completed fits/suites can
then be reused with `--resume`.

Runtime identity includes the exact Python version, OS/platform string (including
the kernel), machine architecture and numerical package versions. Consequently:

- Mac checkpoints are retained separately; start missing work in a new Colab run.
- A replacement Colab VM can have a different identity even when package versions
  match. If it does, preserve the existing outputs and choose a new `RUN_LABEL`.
  Do not edit identities or disable verification to force reuse.
- An unfinished fit restarts from its beginning. Recovery does not continue an
  optimizer from its last minibatch. Incomplete suites can rebuild graphs before
  loading verified fits; completed suites skip that preparation.

The optional final cell calls `drive.flush_and_unmount()` only when manually
enabled after the wanted analyses finish. It cannot protect against an unexpected
runtime termination before writes reach Drive.

## Baseline comparison and interpretation

The strict baseline comparison is optional. Set `BASELINE` only if the entire
completed CPU result directory is available in Colab. Otherwise, leave it unset
and perform this comparison on the Mac. The notebook does not infer full result
integrity from an abbreviated archive or refit completed baseline populations.

These controls address source identifiability, method sensitivity and coexpression
generalization. Their execution does not establish circadian timing or functional
clocks. See [VALIDATION_NEXT_STEPS.md](VALIDATION_NEXT_STEPS.md) for the original
slide claims, estimands, interpretation limits and remaining timed validation.
