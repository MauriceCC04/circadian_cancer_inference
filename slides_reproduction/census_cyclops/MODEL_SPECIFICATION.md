# Reconstructed circular autoencoder and circular statistics

## Status and source recovery

**This is an implemented approximate reconstruction of the modified CYCLOPS
described in slides 12, 17 and 20. Execution here used numerical tests and
synthetic fixtures only. It is not the presenters' unpublished code and is not
a biological Census execution.**

The bounded source recovery inspected the [original CYCLOPS author repository
README](https://github.com/ranafi/CYCLOPS), accessed 2026-12-03. It identifies
linear neurons around a circular node, prior feature selection and scaling,
SVD/eigengene reduction, and multiple random initializations. Its illustrative
defaults include retained variance `.85`, incremental variance `.03`, and
40 starts. The bulk preprocessing examples include mean/CV filters, percentile
clipping and dispersion relative to the gene mean. The README explicitly warns
that cleaning and dimensionality reduction influence the ordering. It links the
[Anafi et al. 2017 publication](https://doi.org/10.1073/pnas.1619320114).

The supplied slides provide the circular bottleneck and Wang--Isola-style
uniformity equation, but omit layer sizes, optimizer, uniformity weight and
temperature, preprocessing, fitting scope, seeds and stopping rule. Attempts to
retrieve the original program tree through the GitHub connector did not complete;
one combined retrieval was aborted after 622 seconds. A direct PMC open displayed
a browser challenge. These are **technical access failures**, not evidence that
the public original sources are unavailable. No claim is made to have executed
or translated the complete original Julia program. More importantly, those
public originals cannot by themselves recover the unpublished slide-specific
modifications.

The following reconstruction choices were therefore made explicitly. They are
not selected to reproduce the displayed density rankings.

| Component | Available original information | Implemented reconstruction | Consequence |
|---|---|---|---|
| Circular representation | Linear neurons and one circular node in author README; unit circle in slides | Affine encoder to two coordinates, exact radial normalization, affine decoder | Preserves learned circular bottleneck; no PCA-derived phases |
| Training features | Inconsistent slide lists; plotted genes do not prove full training set | Caller supplies a documented panel and feature order | Exact original feature set remains unknown |
| Model input scaling | Original bulk workflow uses relative mean dispersion and SVD; slide scRNA preprocessing unreported | External count normalization followed by weighted training mean/SD per gene | Direct gene features and z scores are an explicit departure from original bulk preprocessing |
| Eigenfeatures | SVD in original bulk method | No SVD in default reconstruction | No hidden PCA-angle substitute; model learns its encoder by reconstruction optimization |
| Reconstruction loss | Autoencoder reconstruction stated; slide exact scale absent | Weighted mean squared error over active standardized genes | Weight magnitude is specific to this loss scale |
| Uniformity | Log expected Gaussian pair kernel in slide 12 | Exact off-diagonal pair log-kernel on each minibatch | Pairwise objective can directly spread the inferred phases |
| Optimizer | Slide unreported | Adam; defaults below | Approximate optimizer and stopping procedure |
| Multi-start selection | Original code README illustrates 40 starts | Default three starts; fixed subset objective chooses checkpoint | Smaller bounded reconstruction; not an original-settings claim |
| Phase origin | No time or alignment information supplied | Returned radians in `[0,2pi)` in arbitrary model coordinates | Rotation/reflection remain unidentified; converting radians to a 24-hour scale does not calibrate time |

## Mathematical definition

For training rows `X[i,g]`, caller-provided nonnegative row weights are normalized
to sum to one. The weighted mean and population variance are computed using
**training rows only**. Features with variance at most `1e-12` are excluded from
the reconstruction objective. Zero-weight rows do not affect moments, feature
selection, stochastic batches, checkpoint selection or optimization. Held-out
rows are projected with the saved training transformation.

With `d` active standardized features:

```text
x_i = (X_i - training_mean) / training_SD
u_i = x_i W_encoder + b_encoder             [two learned coordinates]
z_i = u_i / norm(u_i)                        [unit circular bottleneck]
xhat_i = z_i W_decoder + b_decoder
theta_i = atan2(z_i[1], z_i[0]) modulo 2pi
```

There is no principal-component phase calculation. All encoder and decoder
parameters begin at seeded random values and are updated by the analytic
gradient of the objective:

```text
L_reconstruction = sum_i w_i mean_g((xhat_ig - x_ig)^2)

L_uniformity = log(
    sum_{i<j} w_i w_j exp(-t ||z_i-z_j||^2)
    / sum_{i<j} w_i w_j
)

L_total = L_reconstruction + lambda L_uniformity
```

For equal weights, the regularizer is exactly the log mean of the Gaussian
kernel over distinct unordered pairs. Self-pairs are excluded. Both numerator
and denominator are evaluated with `logsumexp`; zero-weight pairs are omitted.
The implementation differentiates the complete radial-normalization Jacobian,
including the off-diagonal coupling between the two latent coordinates.

The uniformity loss is nonpositive, with zero at complete collapse. Its minimum
does not validate a circadian clock: independent expression noise can also be
mapped around the circle. An exactly identical set of profiles remains identical
under any deterministic encoder; uniformity gradients vanish at a fully
identical representation by symmetry. Regularization cannot create independent
information from identical minibulks.

### Undefined radii and insufficient structure

For norm at most `radius_epsilon=1e-8`, the numerical normalization routine uses
`[1,0]` and a zero gradient solely to avoid division by zero. **Predicted phase
for that row is NaN**, not zero. `model.phase_valid_mask(X)` and
`model.latent_radius(X)` expose this condition, and the fit result saves both
vectors for the caller. The downstream workflow must not interpret an undefined
coordinate as a concentrated phase. Diagnostics count invalid rows and weighted
near-zero-radius frequency.

All-constant input and weighted standardized feature rank below two raise an
explicit non-identifiability error. Rank at least two is only a necessary
computational condition; it does not establish a circular trajectory, circadian
phase or rhythmicity. Each fit also reports resultant length, near-zero radii,
unit-norm errors and whether `R > .999`; that last threshold is a numerical
collapse flag, not a biological classification.

## Optimization, weighting and saved state

Code defaults (the caller's configuration takes precedence):

| Setting | Default |
|---|---:|
| epochs | 200 |
| batch size | 256 |
| Adam learning rate (standalone API default) | .01; workflow JSON explicitly uses .003 |
| Adam beta1 / beta2 / epsilon | .9 / .999 / 1e-8 |
| global gradient-norm clipping | 10 |
| uniformity weight lambda | .1 |
| Gaussian inverse-width t | 2 |
| restarts | 3 |
| seed | 20261203 |
| checkpoint interval | 10 epochs, plus initial and final |
| maximum fixed checkpoint-evaluation rows | 512 |

Every epoch randomly permutes positive-weight training rows; it does not sample
according to the inferred phases or any slide target. A final singleton batch
is merged into the preceding batch rather than discarded. Row weights are
renormalized within a minibatch. This weighted log-kernel objective is a
**stochastic approximation** to the full empirical objective; log expectation
and finite-batch expectation do not commute. With unequal weights, batch
self-normalization introduces another approximation. These choices must be held
fixed or investigated in sensitivity checks.

One seeded, label-free subset of up to 512 positive-weight training rows is
fixed before fitting and reused for all checkpoints and restarts. The selected
model minimizes the complete weighted objective on that subset. This is
**training-objective selection, not held-out validation**. The saved diagnostic
`evaluation_indices_in_input` makes the subset recoverable. The complete input's
weighted reconstruction MSE is evaluated separately after fitting and recorded
as `full_training_reconstruction_loss`. It should not be confused with the
subset's `selected_evaluation_objective`.

Fit seeds, all evaluated loss components, initial and selected checkpoints,
training moments, active-feature mask, four parameter arrays and configuration
are retained. The model's NPZ uses `allow_pickle=False` when loading. A caller
must keep its ordered feature names and input/cohort manifests next to that
numeric state.

Equal donor row weights alter each donor's contribution to moments and loss.
They do **not** make cell rows, shared neighbors or minibulks independent, and
they do not automatically remove study or sample confounding.

### Python interface

```python
from census_cyclops.model import fit_cyclops, CircularAutoencoder

fit = fit_cyclops(X_training, config_dict, sample_weight=weights)
fit.model.save("model.npz")
training_phases = fit.phases
heldout_phases = fit.model.predict(X_heldout)
valid = fit.model.phase_valid_mask(X_heldout)
reloaded = CircularAutoencoder.load("model.npz")
```

`fit.latent`, `fit.latent_radius`, `fit.phase_valid_mask`, `fit.history` (a pandas
DataFrame) and `fit.diagnostics` are also available. Prediction never refits
scaling or coordinates. Calling code must fit only on training donors when it
claims held-out-donor projection.

## Circular statistics

`circular.py` implements the one-sample Kuiper statistic from both empirical-CDF
gaps against a uniform circle. Weighted variants are descriptive. The mean
resultant length is explicitly

```text
R = abs(sum_i w_i exp(1j theta_i))
mean_direction = arg(sum_i w_i exp(1j theta_i))
```

When `R <= 1e-12`, mean direction is undefined (`NaN`). R lies between zero and
one; it is not Kuiper V and is not an arrow scaled by V.

The nominal iid-uniform tail follows Stephens/Paltani with the corrected
finite-N series documented in the [official Astropy
implementation](https://docs.astropy.org/en/stable/_modules/astropy/stats/funcs.html).
The formula uses exact finite-sample expressions in the extreme regions and
a finite-N approximation in the interior. It is not the bare
`2 exp(-2 lambda^2)` from the suspected slide calculation. Small-sample branches
are checked against independent uniform simulations; the two important rounded
slide rows yield:

| Population | n | Rounded V | Corrected nominal approximation |
|---|---:|---:|---:|
| Lactocyte | 734 | .0532 | .2175459069 |
| Luminal progenitor | 670 | .0422 | .6776431047 |

The independently saved 100,000-replicate checks in the slide target record
provide the more precise simulation comparison. The API also supplies a seeded
Monte Carlo helper, explicitly labeled as an **iid-uniform angle null**. It is
not a null that refits CYCLOPS, reshuffles expression, resamples donors or
rebuilds overlapping neighborhoods. Correct nominal tails therefore remain
insufficient evidence for the presentation's biological claims.

The module's histogram uses fixed edges over `[0,2pi)` and integrates to one
in density units per radian. Its optional periodic KDE is an explicitly
parameterized von Mises mixture with `kappa=4` by default, sampled on 360 points.
Those are declared reconstruction settings, not recovered slide settings.
Histogram maxima depend on bin width and origin; a maximum from one estimator
must not be compared as numerically identical to a maximum from another.

## Executed validation record (2026-12-03)

Command from the repository's `slides_reproduction` directory:

```bash
python -m unittest census_cyclops.tests.test_model census_cyclops.tests.test_circular -v
```

**17 tests passed.** They include complete weighted-objective finite differences
for all encoder/decoder parameters, pair-kernel normalization, rotation
invariance, exact unit norms, undefined-radius masks, true optimization on a
known synthetic circle, independent noise, zero-weight exclusion, training-only
prediction scaling, state serialization, insufficient-rank rejection,
weighted/replicated empirical distributions, exact n=2 Kuiper tails, monotonic
and bounded tails, small-n Monte Carlo checks, slide-row numerical checks, and
density integrals.

Executed diagnostic values:

| Check | Result | Interpretation |
|---|---:|---|
| Complete weighted objective, central finite difference step 1e-6 | maximum absolute gradient error 7.24e-11 | Analytic backpropagation agrees with numerical differentiation |
| 100 synthetic rows with five sinusoidal features, one start, 220 epochs | reconstruction MSE .0028221763 | Optimization reduces standardized reconstruction error |
| Same synthetic circle | rotation/reflection-invariant ordering agreement .9998909784 | Implementation can recover a noiseless known circle |
| Latent unit normalization | maximum tested deviation 2.22e-16 | Circle constraint holds numerically |
| Independent Gaussian-feature control | seeded test passes low agreement with unrelated truth while phases spread | Spread is not independent timing evidence |

These are mathematical and synthetic validations. They establish that the
implemented model is a functioning circular autoencoder and that the corrected
nominal statistic behaves as intended on the tested nulls. They do not establish
that Census phases recover circadian time, that the original slide cohort has
been recovered, or that its malignant/normal conclusions survive correction.
