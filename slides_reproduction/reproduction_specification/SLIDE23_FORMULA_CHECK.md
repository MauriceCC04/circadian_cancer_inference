# Independent nominal Kuiper calculation

This is an executed mathematical diagnostic using the **rounded printed** statistics and sample sizes, not a biological CYCLOPS run.

`verify_slide23_nominal.py` recalculates the ten rows, preserves the suspected bare exponential for comparison, and compares two established Kuiper approximations. The finite-N Stephens/Paltani branch was checked against the [official Astropy source](https://docs.astropy.org/en/stable/_modules/astropy/stats/funcs.html). The source documents the correction to the misquotation of Stephens in Paltani; do not copy the latter's equation blindly. The bounded script asserts that all ten printed values fall in the applicable branch.

All **10/10** printed p-values lie within the bare-exponential range allowed by rounding V to four decimal places:

`p_wrong = 2 exp(-2 ((sqrt(n) + 0.155 + 0.24/sqrt(n)) V)^2)`.

That compatibility is strong evidence for the suspected error, but cannot prove the unpublished code's exact expression. The correct Kuiper tail contains a sum and polynomial factors. Two approximations are retained under distinct names; neither is presented as an exact finite-sample p-value.

| Population | Printed p | Finite-N Stephens/Paltani approximation | iid-uniform simulation p | 95% Monte Carlo interval |
|---|---:|---:|---:|---:|
| Lactocyte (n=734, V=.0532) | .0298 | .2175459 | .2184478 | [.2158817, .2210139] |
| Luminal progenitor (n=670, V=.0422) | .1779 | .6776431 | .6772732 | [.6743617, .6801669] |

Simulation: 100,000 independent uniform samples per row, PCG64 seeds `20261203 + n`; compute V directly from both empirical-CDF one-sided gaps; `(exceedances+1)/(B+1)` p estimate; Clopper-Pearson interval for the exceedance rate. These independently generated results agree with the corrected finite-N formula within simulation uncertainty. The lactocyte significance claim at .05 is not supported even under the idealized independent uniform null.

The simpler scaled-asymptotic Kuiper series gives approximately .22110 and .68632 for these rows. Those are different approximations; silently reporting them as the finite-N values would create a new discrepancy.

The nominal calculations do **not** solve the original inferential problem. Cells share donors; minibulks overlap; learned phases depend on the input expression and uniformity regularizer; cell counts are not biological replicate counts. Therefore even the corrected small p-values in other rows do not independently establish a disrupted clock. Appropriate pipeline-level/donor-level checks remain necessary.

