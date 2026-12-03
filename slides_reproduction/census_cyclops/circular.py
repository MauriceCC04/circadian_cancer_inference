"""Circular descriptive statistics and *nominal iid* Kuiper calculations.

No p-value here adjusts for fitted phases, regularization, donors, or overlapping
minibulks. These functions must not turn a cell count into biological replication.
The finite-N formula follows Stephens/Paltani as corrected in Astropy's official
``kuiper_false_positive_probability`` implementation (see MODEL_SPECIFICATION.md).
"""

from __future__ import annotations

import numpy as np
from scipy.special import gammaln

TAU = 2 * np.pi


def _angles_weights(angles, weights=None):
    a = np.asarray(angles, dtype=float)
    if a.ndim != 1 or len(a) == 0 or not np.isfinite(a).all():
        raise ValueError("Angles must be a nonempty finite vector in radians.")
    w = np.ones(len(a), dtype=float) if weights is None else np.asarray(weights, dtype=float)
    if w.shape != a.shape or not np.isfinite(w).all() or (w < 0).any() or w.sum() <= 0:
        raise ValueError("Weights must be finite, nonnegative, match angles, and have positive sum.")
    keep = w > 0
    return a[keep] % TAU, w[keep] / w[keep].sum()


def kuiper_statistic(angles, weights=None):
    """One-sample V=D+ + D- against a uniform circle; weights descriptive only."""
    a, w = _angles_weights(angles, weights)
    order = np.argsort(a, kind="stable")
    x, w = a[order] / TAU, w[order]
    right = np.cumsum(w)
    left = right - w
    return float(np.max(right - x) + np.max(x - left))


def circular_summary(angles, weights=None):
    a, w = _angles_weights(angles, weights)
    z = np.sum(w * np.exp(1j * a))
    r = float(np.clip(abs(z), 0, 1))
    return {
        "n": len(a),
        "mean_direction_rad": float(np.angle(z) % TAU) if r > 1e-12 else float("nan"),
        "mean_resultant_length_R": r,
        "circular_variance": 1 - r,
        "kuiper_V": kuiper_statistic(a, w),
        "weight_effective_count_descriptive_only": float(1 / np.sum(w**2)),
    }


def kuiper_pvalue(v, n):
    """Stephens/Paltani nominal tail P(V>=v) for n independent uniform draws.

    Uses finite-sample formulas in the extreme regions and the corrected
    finite-N series elsewhere. Interior values remain an approximation, not an
    exact tail. No estimated distribution parameters are allowed by this null.
    """
    if isinstance(n, bool) or int(n) != n or n < 1:
        raise ValueError("n must be a positive integer.")
    n = int(n)
    v = float(v)
    if not np.isfinite(v) or not 0 <= v <= 1 + 1e-12:
        raise ValueError("V must lie in [0,1].")
    v = min(v, 1.0)
    if n == 1 or v <= 1 / n:
        return 1.0
    if v == 1:
        return 0.0
    if v < 2 / n:
        p = 1 - np.exp(gammaln(n + 1) + (n - 1) * np.log(v - 1 / n))
    elif v < 3 / n:
        if n > 200:
            # The finite-N lower-tail correction is below double precision in
            # this region. Avoid the indeterminate product 0 * a**(n-1).
            return 1.0
        k = -(n * v - 1) / 2
        r = np.sqrt(k * k - (n * v - 2)**2 / 2)
        a, b = -k + r, -k - r
        # This branch applies only close to the deterministic lower support;
        # logarithms avoid factorial overflow at large n.
        factor = np.exp(gammaln(n) - (n - 2) * np.log(n))
        p = 1 - factor * (b ** (n - 1) * (1 - a) - a ** (n - 1) * (1 - b)) / (b - a)
    elif (v > 0.5 and n % 2 == 0) or (v > (n - 1) / (2 * n) and n % 2 == 1):
        t = np.arange(int(np.floor(n * (1 - v))) + 1, dtype=float)
        y = v + t / n
        polynomial = (n * y**3 - y**2 * t * (3 - 2 / n)
                      + y * t * (t - 1) * (3 - 2 / n) / n
                      - t * (t - 1) * (t - 2) / n**2)
        # comb may overflow for huge n, but this high-V branch has negligible
        # tail at that n. Use logarithms and signed polynomial terms.
        log_terms = ((t - 3) * np.log(y) + gammaln(n + 1)
                     - gammaln(t + 1) - gammaln(n - t + 1))
        rest = np.maximum(1 - y, 0)
        exponent = n - t - 1
        positive = rest > 0
        terms = np.zeros_like(y)
        terms[positive] = polynomial[positive] * np.exp(
            log_terms[positive] + exponent[positive] * np.log(rest[positive]))
        p = np.sum(terms)
    else:
        z = v * np.sqrt(n)
        # exp(-2 j² z²)<exp(-708) beyond 18.82/z; finite summation.
        j = np.arange(1, max(2, int(np.ceil(18.82 / z))), dtype=float)
        e = np.exp(-2 * j**2 * z**2)
        p = 2 * np.sum((4 * j**2 * z**2 - 1) * e)
        p -= 8 * v / 3 * np.sum(j**2 * (4 * j**2 * z**2 - 3) * e)
    return float(np.clip(p, 0, 1))


def kuiper_mc_pvalue(v, n, replicates=10000, seed=20261203, batch_size=256):
    """Independent-uniform simulation diagnostic, never a fitted-pipeline null."""
    if int(n) != n or n < 1 or int(replicates) != replicates or replicates < 1:
        raise ValueError("n and replicates must be positive integers.")
    rng = np.random.default_rng(seed)
    right, left = np.arange(1, n + 1) / n, np.arange(n) / n
    exceed = 0
    for start in range(0, replicates, batch_size):
        values = np.sort(rng.random((min(batch_size, replicates - start), n)), axis=1)
        statistic = np.max(right - values, axis=1) + np.max(values - left, axis=1)
        exceed += int(np.sum(statistic >= v))
    return {"p_plus1": (exceed + 1) / (replicates + 1), "exceedances": exceed,
            "replicates": replicates, "seed": seed, "null": "independent uniform angles"}


def phase_histogram(angles, bins=24, weights=None):
    """Fixed-origin probability density per radian; integral equals one."""
    a, w = _angles_weights(angles, weights)
    edges = np.linspace(0, TAU, bins + 1)
    mass, _ = np.histogram(a, bins=edges, weights=w)
    return edges, mass / np.diff(edges)


def von_mises_density(angles, grid=None, kappa=4.0, weights=None):
    """Periodic fixed-bandwidth KDE per radian, evaluated on [0,2pi)."""
    from scipy.special import i0e
    a, w = _angles_weights(angles, weights)
    if kappa < 0 or not np.isfinite(kappa):
        raise ValueError("kappa must be finite and nonnegative.")
    grid = np.linspace(0, TAU, 360, endpoint=False) if grid is None else np.asarray(grid, float)
    density = np.zeros(len(grid))
    for start in range(0, len(a), 2048):
        d = np.cos(grid[:, None] - a[None, start:start + 2048])
        density += np.exp(kappa * (d - 1)) @ w[start:start + 2048] / (TAU * i0e(kappa))
    return grid, density
