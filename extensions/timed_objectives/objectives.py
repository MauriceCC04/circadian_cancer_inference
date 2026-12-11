"""Circular-bottleneck phase models that differ only in the training objective.

All arms share the encoder of the slides reconstruction
(``slides_reproduction/census_cyclops/model.py``): a linear map of standardized
features to R^2, normalized onto the unit circle. Phase is the angle.

Objectives
----------
``cyclops_uniformity``
    Reconstruction MSE + ``uniformity_weight`` * log mean Gaussian kernel. The
    loss and gradient are imported unchanged from the slides reconstruction.
``cyclops_plain``
    The same with ``uniformity_weight = 0``.
``cosine_l1``
    PROTECT/PENN-style cosine fit: each feature is ``L_g + A_g cos(phi + psi_g)``
    and the error is absolute (q=1, lambda=0, as in PROTECT's final model).
    With a fixed 24-hour period this curve equals ``L_g + a_g cos(phi) + b_g
    sin(phi)``, i.e. a linear decoder from the unit circle, so the arm differs
    from ``cyclops_plain`` only in L1 versus squared error. That identity is the
    point: it isolates what the cosine objective actually changes. PROTECT's
    learnable per-feature period and deep layer-wise pretrained encoder are not
    implemented (see README).
``distance_preserving``
    DCPR-inspired: reconstruction MSE + ``distance_weight`` * cross-entropy
    between Gaussian pair affinities in standardized input space (P) and on the
    circle (Q). It discourages collapse without asking for uniform phases.

Gradients are analytic NumPy, checked by finite differences in the tests.
No time labels enter any objective.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import sys
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

_REPRO = Path(__file__).resolve().parents[2] / "slides_reproduction"
if str(_REPRO) not in sys.path:
    sys.path.insert(0, str(_REPRO))

from census_cyclops.model import loss_and_gradients as cyclops_loss_and_gradients  # noqa: E402
from census_cyclops.model import unit_circle  # noqa: E402

OBJECTIVES = ("cyclops_uniformity", "cyclops_plain", "cosine_l1", "distance_preserving")


@dataclass
class FitConfig:
    objective: str = "cyclops_uniformity"
    epochs: int = 200
    batch_size: int = 256
    learning_rate: float = 0.003  # frozen slides-reconstruction value
    uniformity_weight: float = 0.1  # frozen slides-reconstruction value
    temperature: float = 2.0
    distance_weight: float = 1.0
    distance_bandwidth: float = 1.0  # delta in Q_ij ~ exp(-|z_i - z_j|^2 / delta)
    restarts: int = 3
    seed: int = 20261203
    radius_epsilon: float = 1e-8
    gradient_clip: float = 10.0
    evaluation_size: int = 512
    evaluation_every: int = 10
    variance_epsilon: float = 1e-12

    def validate(self):
        if self.objective not in OBJECTIVES:
            raise ValueError(f"objective must be one of {OBJECTIVES}")
        for key in ("epochs", "batch_size", "restarts", "evaluation_size", "evaluation_every"):
            if int(getattr(self, key)) != getattr(self, key) or getattr(self, key) < 1:
                raise ValueError(f"{key} must be a positive integer")
        if self.batch_size < 2:
            raise ValueError("batch_size must be at least two")
        for key in ("learning_rate", "temperature", "distance_bandwidth", "gradient_clip"):
            if not np.isfinite(getattr(self, key)) or getattr(self, key) <= 0:
                raise ValueError(f"{key} must be positive")
        for key in ("uniformity_weight", "distance_weight"):
            if not np.isfinite(getattr(self, key)) or getattr(self, key) < 0:
                raise ValueError(f"{key} must be nonnegative")


def _radial_backprop(gz, z, radius, safe):
    gu = np.zeros_like(z)
    gu[safe] = (gz[safe] - z[safe] * np.sum(gz[safe] * z[safe], axis=1)[:, None]) / radius[safe, None]
    return gu


def _encode(params, x, eps):
    u = x @ params["encoder_weight"] + params["encoder_bias"]
    return unit_circle(u, eps)


def input_affinities(x):
    """Symmetric joint P over ordered pairs i != j; bandwidth = median sq. distance."""
    sq = np.sum(x**2, axis=1)
    d = np.maximum(sq[:, None] + sq[None, :] - 2 * x @ x.T, 0.0)
    off = ~np.eye(len(x), dtype=bool)
    scale = np.median(d[off])
    if not np.isfinite(scale) or scale <= 0:
        scale = 1.0
    logits = np.where(off, -d / scale, -np.inf)
    return np.exp(logits - logsumexp(logits))


def distance_loss_gradient(z, p, bandwidth=1.0):
    """Cross-entropy -sum P log Q with Q_ij ~ exp(-|z_i-z_j|^2/delta), i != j."""
    diff = z[:, None, :] - z[None, :, :]
    d = np.sum(diff**2, axis=2)
    off = ~np.eye(len(z), dtype=bool)
    logits = np.where(off, -d / bandwidth, -np.inf)
    log_q = logits - logsumexp(logits)
    q = np.exp(log_q)
    loss = -float(np.sum(p[off] * log_q[off]))
    coefficient = (4.0 / bandwidth) * (p - q)
    gradient = np.sum(coefficient[:, :, None] * diff, axis=1)
    return loss, gradient


def objective_and_gradients(params, x, cfg: FitConfig, *, affinities=None):
    """Total loss, gradient dict and diagnostics on one standardized batch (equal weights)."""
    n, g = x.shape
    if cfg.objective in ("cyclops_uniformity", "cyclops_plain"):
        weight = cfg.uniformity_weight if cfg.objective == "cyclops_uniformity" else 0.0
        return cyclops_loss_and_gradients(params, x, None, uniformity_weight=weight,
                                          temperature=cfg.temperature, radius_epsilon=cfg.radius_epsilon)
    z, radius, safe = _encode(params, x, cfg.radius_epsilon)
    residual = z @ params["decoder_weight"] + params["decoder_bias"] - x
    if cfg.objective == "cosine_l1":
        fit_loss = float(np.sum(np.abs(residual)) / (n * g))
        dres = np.sign(residual) / (n * g)
    else:
        fit_loss = float(np.sum(residual**2) / (n * g))
        dres = 2 * residual / (n * g)
    gradient = {"decoder_weight": z.T @ dres, "decoder_bias": dres.sum(axis=0)}
    gz = dres @ params["decoder_weight"].T
    extra = 0.0
    if cfg.objective == "distance_preserving" and cfg.distance_weight > 0:
        p = input_affinities(x) if affinities is None else affinities
        extra, gd = distance_loss_gradient(z, p, cfg.distance_bandwidth)
        gz = gz + cfg.distance_weight * gd
    gu = _radial_backprop(gz, z, radius, safe)
    gradient["encoder_weight"] = x.T @ gu
    gradient["encoder_bias"] = gu.sum(axis=0)
    total = fit_loss + (cfg.distance_weight * extra if cfg.objective == "distance_preserving" else 0.0)
    diagnostics = {"total_loss": float(total), "fit_loss": fit_loss, "distance_loss": float(extra),
                   "mean_resultant_length_R": float(abs(np.mean(z[:, 0] + 1j * z[:, 1])))}
    return float(total), gradient, diagnostics


@dataclass
class PhaseModel:
    params: dict
    mean: np.ndarray
    scale: np.ndarray
    active: np.ndarray
    config: dict

    def standardize(self, x):
        return ((np.asarray(x, float) - self.mean) / self.scale)[:, self.active]

    def predict(self, x):
        z, _, safe = _encode(self.params, self.standardize(x), self.config["radius_epsilon"])
        phase = np.arctan2(z[:, 1], z[:, 0]) % (2 * np.pi)
        phase[~safe] = np.nan
        return phase


def fit(x, cfg: FitConfig):
    """Fit on rows of x (cells or pools by features). Returns (PhaseModel, diagnostics)."""
    cfg.validate()
    x = np.asarray(x, dtype=float)
    if x.ndim != 2 or len(x) < 2 or not np.isfinite(x).all():
        raise ValueError("x must be a finite matrix with at least two rows")
    mean = x.mean(axis=0)
    var = x.var(axis=0)
    active = var > cfg.variance_epsilon
    if active.sum() < 2:
        raise ValueError("fewer than two variable features")
    scale = np.sqrt(np.where(active, var, 1.0))
    train = ((x - mean) / scale)[:, active]
    g = train.shape[1]
    eval_rng = np.random.default_rng(np.random.SeedSequence([cfg.seed, 918273]))
    evaluation = np.sort(eval_rng.choice(len(train), min(len(train), cfg.evaluation_size), replace=False))
    eval_affinity = input_affinities(train[evaluation]) if cfg.objective == "distance_preserving" else None
    best, best_score, selected = None, np.inf, None
    history = []
    for restart in range(cfg.restarts):
        rng = np.random.default_rng(np.random.SeedSequence([cfg.seed, restart]))
        params = {
            "encoder_weight": rng.normal(0, 1 / np.sqrt(g), (g, 2)),
            "encoder_bias": rng.normal(0, 0.05, 2),
            "decoder_weight": rng.normal(0, 0.1, (2, g)),
            "decoder_bias": np.zeros(g),
        }
        m1 = {k: np.zeros_like(v) for k, v in params.items()}
        m2 = {k: np.zeros_like(v) for k, v in params.items()}
        step = 0
        for epoch in range(cfg.epochs + 1):
            if epoch % cfg.evaluation_every == 0 or epoch == cfg.epochs:
                score, _, _ = objective_and_gradients(params, train[evaluation], cfg, affinities=eval_affinity)
                history.append((restart, epoch, float(score)))
                if np.isfinite(score) and score < best_score:
                    best_score, best = score, {k: v.copy() for k, v in params.items()}
                    selected = (restart, epoch)
            if epoch == cfg.epochs:
                break
            order = rng.permutation(len(train))
            batches = [order[s:s + cfg.batch_size] for s in range(0, len(train), cfg.batch_size)]
            if len(batches) > 1 and len(batches[-1]) < 2:
                batches[-2] = np.concatenate([batches[-2], batches.pop()])
            for batch in batches:
                _, grads, _ = objective_and_gradients(params, train[batch], cfg)
                norm = np.sqrt(sum(np.sum(v**2) for v in grads.values()))
                if not np.isfinite(norm):
                    raise FloatingPointError("nonfinite gradient")
                factor = min(1.0, cfg.gradient_clip / max(norm, 1e-30))
                step += 1
                for k in params:
                    gk = grads[k] * factor
                    m1[k] = 0.9 * m1[k] + 0.1 * gk
                    m2[k] = 0.999 * m2[k] + 0.001 * gk**2
                    params[k] -= cfg.learning_rate * (m1[k] / (1 - 0.9**step)) / (np.sqrt(m2[k] / (1 - 0.999**step)) + 1e-8)
    if best is None:
        raise FloatingPointError("all fits nonfinite")
    model = PhaseModel(best, mean, scale, active, asdict(cfg))
    phases = model.predict(x)
    r = float(abs(np.nanmean(np.exp(1j * phases))))
    # Convergence of the selected restart: how much the evaluation objective still moved late in training.
    trace = {e: v for r, e, v in history if r == selected[0]}
    at = lambda fraction: trace[min(trace, key=lambda e: abs(e - fraction * cfg.epochs))]
    span = abs(at(0.0) - min(trace.values())) or 1.0
    diagnostics = {"objective_trace": ";".join(f"{e}:{v:.5g}" for e, v in sorted(trace.items())),
                   "late_improvement_share": float((at(0.75) - at(1.0)) / span),
                   "gradient_steps_per_restart": int(cfg.epochs * max(1, int(np.ceil(len(train) / cfg.batch_size)))),
                   "selected_restart": selected[0], "selected_epoch": selected[1],
                   "selected_objective": float(best_score), "active_features": int(active.sum()),
                   "train_rows": len(x), "train_resultant_R": r, "collapsed_R_above_0_999": r > 0.999}
    return model, diagnostics
