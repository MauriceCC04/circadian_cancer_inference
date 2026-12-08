# Targeted circular/downstream code review

Reviewed on 3 December 2026: `census_cyclops/circular.py`, `downstream.py`, and their existing mathematical tests. This was a targeted source inspection; it did not rerun biological models or duplicate the running synthetic suite.

## Findings

The four branches in `kuiper_pvalue` match the formulas in the official Astropy `kuiper_false_positive_probability` implementation, including its correction of the Stephens formula quoted in Paltani. The finite-N interior series uses z=V*sqrt(n), with the -8V/3 correction; the presentation's bare exponential is not used. Support-boundary handling and logarithmic factorials strengthen numerical behavior without changing the formulas applicable to the slide23 values.

Source checked directly: https://docs.astropy.org/en/stable/_modules/astropy/stats/funcs.html#kuiper_false_positive_probability . The documentation describes an approximation, including limitations for some small/intermediate n values. It cannot provide biological significance for fitted/regularized or dependent phase observations.

The weighted Kuiper routines use left and right empirical CDF limits; the downstream version consolidates ties. Circular resultant length and mean direction are distinct from KuiperV. Histogram densities use per-radian units and separate bin probabilities; the vonMises kernel normalization is correct. Trajectory smoothing divides the smoothed expression-weighted numerator by the smoothed occupancy denominator and saves original bin counts. Windows identify connected threshold intervals, preserve wraparound, and keep fitted peaks separate. The pipeline marks constant trajectory rows undefined before window extraction. All21 requested genes receive an output/status row.

One non-blocking API edge remains: calling `high_expression_windows` directly on a finite constant row, bypassing `trajectories`, can return an arbitrary peak or full-circle window contrary to its flat-profile docstring. The normal pipeline path supplies all-NaN constant rows, so this edge does not affect the documented execution path. It is recorded without changing the model/downstream fingerprint used by previously generated local fits.

No material error was found in the default circular summaries or existing pipeline window path. This conclusion covers code/formula inspection, not a validation of inferred circadian time or donor-independent biological inference.
