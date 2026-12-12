"""Reference-anchored rhythm model for bulk RNA-seq counts (lung tumour pilot).

For sample s of tissue group k and gene g (rhythm a_g, b_g fixed from an independent time course):

    y_gs ~ NB(mu_gs, phi_g),  log mu_gs = log size_s + m_gk + kappa_k * (a_g cos(t_s - d_k) + b_g sin(t_s - d_k))

* ``calibrate`` uses samples with known collection times t_s to estimate, per group, the gene baselines
  m_gk, a shared amplitude scale kappa_k (1 = reference amplitude) and a shared phase shift d_k (hours,
  positive = group peaks later than the reference). Because the times are known, neither kappa nor d
  depends on how the times are spread over the day.
* ``phase_posterior`` reads the collection phase of a new sample on a grid, given baselines learned on
  other samples of its group (absolute ZT: d = 0 unless a shift is passed).
* ``rhythm_evidence`` is the per-sample log-likelihood gain of the best phase over a flat profile.
Everything is plain numpy/scipy so it runs in the existing env.
"""
from __future__ import annotations

import numpy as np
from scipy.special import gammaln

H = 12 / np.pi
GRID = np.linspace(0, 2 * np.pi, 96, endpoint=False)
KAPPA_GRID = np.round(np.arange(0.0, 3.01, 0.05), 2)
SHIFT_GRID_H = np.arange(-12.0, 12.0, 0.25)  # full day


def nb_loglik(y, log_mu, phi):
    """Elementwise NB log-likelihood (mean mu, variance mu + phi mu^2); y, log_mu broadcast; phi per gene."""
    r = 1.0 / np.maximum(phi, 1e-6)
    mu = np.exp(log_mu)
    return (gammaln(y + r) - gammaln(r) - gammaln(y + 1)
            + r * np.log(r / (r + mu)) + y * (log_mu - np.log(r + mu)))


def rhythm(a, b, theta, kappa=1.0, shift=0.0):
    """kappa * (a cos(theta - shift) + b sin(theta - shift)); theta (n,) -> (n, genes)."""
    t = np.asarray(theta, float)[:, None] - shift
    return kappa * (np.cos(t) * a[None, :] + np.sin(t) * b[None, :])


def size_factors(y):
    """DESeq-style median-of-ratios size factors on genes detected in every sample (log scale)."""
    pos = np.all(y > 0, axis=0)
    if pos.sum() < 5:
        return np.log(y.sum(axis=1) / np.median(y.sum(axis=1)))
    lg = np.log(y[:, pos])
    return np.median(lg - lg.mean(axis=0), axis=1)


def _baseline(y, log_s, rh):
    """Closed-form NB/Poisson MLE of m_g given the rhythm: log(sum y / sum exp(log s + rhythm))."""
    return np.log(y.sum(axis=0) + 0.5) - np.log(np.exp(log_s[:, None] + rh).sum(axis=0) + 0.5)


def _dispersion(y, log_mu):
    mu = np.exp(log_mu)
    phi = (((y - mu) ** 2 - mu) / np.maximum(mu ** 2, 1e-9)).mean(axis=0)
    return np.clip(phi, 1e-3, 5.0)


def calibrate(y, log_s, theta, a, b, fit_kappa=True, fit_shift=True, iters=3):
    """Known-time fit for one group. Returns dict(m, phi, kappa, shift_h, loglik, profile)."""
    phi = np.full(y.shape[1], 0.05)
    kappas = KAPPA_GRID if fit_kappa else np.array([1.0])
    shifts = SHIFT_GRID_H if fit_shift else np.array([0.0])
    best = None
    for _ in range(iters):
        prof = np.full((len(kappas), len(shifts)), -np.inf)
        for i, k in enumerate(kappas):
            for j, d in enumerate(shifts):
                rh = rhythm(a, b, theta, k, d / H)
                m = _baseline(y, log_s, rh)
                prof[i, j] = nb_loglik(y, log_s[:, None] + m[None, :] + rh, phi).sum()
        i, j = np.unravel_index(np.argmax(prof), prof.shape)
        k, d = kappas[i], shifts[j]
        rh = rhythm(a, b, theta, k, d / H)
        m = _baseline(y, log_s, rh)
        phi = _dispersion(y, log_s[:, None] + m[None, :] + rh)
        best = dict(m=m, phi=phi, kappa=float(k), shift_h=float(d), loglik=float(prof[i, j]), profile=prof,
                    kappas=kappas, shifts_h=shifts)
    return best


def phase_posterior(y, log_s, m, phi, a, b, kappa=1.0, shift_h=0.0):
    """Posterior over GRID (uniform prior) for each row of y; returns (n, len(GRID))."""
    rh = rhythm(a, b, GRID, kappa, shift_h / H)  # (grid, genes)
    ll = np.stack([nb_loglik(y, log_s[:, None] + m[None, :] + rh[t][None, :], phi).sum(axis=1)
                   for t in range(len(GRID))], axis=1)
    ll -= ll.max(axis=1, keepdims=True)
    p = np.exp(ll)
    return p / p.sum(axis=1, keepdims=True)


def rhythm_evidence(y, log_s, m, phi, a, b, kappa=1.0):
    """Per-sample log-likelihood of the best grid phase minus that of a flat profile (same baselines)."""
    rh = rhythm(a, b, GRID, kappa)
    ll = np.stack([nb_loglik(y, log_s[:, None] + m[None, :] + rh[t][None, :], phi).sum(axis=1)
                   for t in range(len(GRID))], axis=1)
    m_flat = m + np.log(np.mean(np.exp(rh), axis=0))  # flat profile with the same mean level
    flat = nb_loglik(y, log_s[:, None] + m_flat[None, :], phi).sum(axis=1)
    return ll.max(axis=1) - flat


def circ_mean_h(hours, w=None):
    t = np.asarray(hours, float) / H
    w = np.ones_like(t) if w is None else np.asarray(w, float)
    z = (w * np.exp(1j * t)).sum() / w.sum()
    return float(np.angle(z) % (2 * np.pi) * H), float(np.abs(z))


def wrap_h(x):
    return (np.asarray(x, float) + 12) % 24 - 12


def posterior_summary(p):
    """MAP hour, circular-mean hour and circular SD (hours) per row."""
    z = p @ np.exp(1j * GRID)
    R = np.clip(np.abs(z), 1e-12, 1)
    return GRID[p.argmax(axis=1)] * H, np.angle(z) % (2 * np.pi) * H, np.sqrt(-2 * np.log(R)) * H


def cosinor_reference(expr, hours, log_base=np.e):
    """Per-gene cosinor on a log-expression time course (genes x samples). Returns a, b in ln units,
    amplitude, peak hour and partial R^2 of the rhythmic terms."""
    t = np.asarray(hours, float) / H
    X = np.column_stack([np.ones_like(t), np.cos(t), np.sin(t)])
    Y = np.asarray(expr, float).T * np.log(log_base)
    beta, *_ = np.linalg.lstsq(X, Y, rcond=None)
    resid = Y - X @ beta
    ss_res = (resid ** 2).sum(axis=0)
    ss_tot = ((Y - Y.mean(axis=0)) ** 2).sum(axis=0)
    r2 = 1 - ss_res / np.maximum(ss_tot, 1e-12)
    a, b = beta[1], beta[2]
    return dict(a_ln=a, b_ln=b, amplitude_ln=np.hypot(a, b), peak_h=np.arctan2(b, a) % (2 * np.pi) * H,
                partial_r2=r2)
