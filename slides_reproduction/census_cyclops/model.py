"""Learned affine/circular/affine autoencoder, with analytic gradients and Adam.

This is an approximate reconstruction of the presentation-specific CYCLOPS,
not the authors' unpublished implementation. No PCA angles or time labels are
used. See MODEL_SPECIFICATION.md for objective, assumptions and provenance.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import json
from pathlib import Path
import platform

import numpy as np
import pandas as pd
from scipy.special import logsumexp
from threadpoolctl import threadpool_limits


@dataclass
class ModelConfig:
    epochs: int = 200
    batch_size: int = 256
    learning_rate: float = 0.01
    uniformity_weight: float = 0.1
    temperature: float = 2.0
    restarts: int = 3
    seed: int = 20261203
    radius_epsilon: float = 1e-8
    gradient_clip: float = 10.0
    evaluation_size: int = 512
    evaluation_every: int = 10
    variance_epsilon: float = 1e-12

    def validate(self):
        for key in ("epochs", "batch_size", "restarts", "evaluation_size", "evaluation_every"):
            value = getattr(self, key)
            if isinstance(value, bool) or int(value) != value or value < 1:
                raise ValueError(f"{key} must be a positive integer.")
        if self.batch_size < 2 or self.evaluation_size < 2:
            raise ValueError("batch_size and evaluation_size must be at least two.")
        for key in ("learning_rate", "temperature", "radius_epsilon", "gradient_clip", "variance_epsilon"):
            if not np.isfinite(getattr(self, key)) or getattr(self, key) <= 0:
                raise ValueError(f"{key} must be positive and finite.")
        if not np.isfinite(self.uniformity_weight) or self.uniformity_weight < 0:
            raise ValueError("uniformity_weight must be nonnegative and finite.")
        if isinstance(self.seed, bool) or int(self.seed) != self.seed or self.seed < 0:
            raise ValueError("seed must be a nonnegative integer.")


def _validate_matrix(x):
    x = np.asarray(x, dtype=np.float64)
    if x.ndim != 2 or x.shape[0] == 0 or x.shape[1] == 0 or not np.isfinite(x).all():
        raise ValueError("X must be a nonempty finite two-dimensional matrix.")
    return x


def _weights(weights, n):
    w = np.ones(n, dtype=float) if weights is None else np.asarray(weights, dtype=float)
    if w.shape != (n,) or not np.isfinite(w).all() or (w < 0).any() or w.sum() <= 0:
        raise ValueError("sample_weight must be finite, nonnegative, match rows and have positive sum.")
    return w / w.sum()


def unit_circle(u, epsilon=1e-8):
    """Normalize exactly to S1; fixed [1,0] for undefined/near-zero radii.

    The constant fallback has zero derivative, is explicitly diagnosed, and is
    not evidence of recovered phase. Every returned latent row has unit norm.
    """
    u = np.asarray(u, dtype=float)
    radius = np.linalg.norm(u, axis=1)
    safe = radius > epsilon
    z = np.zeros_like(u)
    z[:, 0] = 1
    z[safe] = u[safe] / radius[safe, None]
    return z, radius, safe


def uniformity_loss_gradient(z, temperature=2.0, weights=None):
    """Log weighted off-diagonal Gaussian kernel mean and its Euclidean gradient.

    Pair weights are w_i*w_j, i<j; no self-pairs are included. For equal weights
    this is exactly log mean_{i<j} exp(-t ||z_i-z_j||²). At least two positive
    weights are required. The pair denominator is constant with respect to z.
    """
    z = np.asarray(z, dtype=float)
    w = _weights(weights, len(z))
    keep = np.flatnonzero(w > 0)
    if len(keep) < 2:
        raise ValueError("Uniformity requires at least two positive-weight rows.")
    q = z[keep]
    row, col = np.triu_indices(len(q), k=1)
    difference = q[row] - q[col]
    pair_log_weight = np.log(w[keep[row]]) + np.log(w[keep[col]])
    logits = pair_log_weight - temperature * np.sum(difference**2, axis=1)
    numerator = logsumexp(logits)
    loss = numerator - logsumexp(pair_log_weight)
    probability = np.exp(logits - numerator)
    pair_gradient = -2 * temperature * probability[:, None] * difference
    gradient = np.zeros_like(z)
    np.add.at(gradient, keep[row], pair_gradient)
    np.add.at(gradient, keep[col], -pair_gradient)
    return float(loss), gradient


def loss_and_gradients(params, x, sample_weight=None, *, uniformity_weight=0.1,
                       temperature=2.0, radius_epsilon=1e-8):
    """Complete differentiable objective on an already standardized batch.

    Return total loss, gradient dict, and component/normalization diagnostics.
    Public to permit finite-difference validation without an autodiff dependency.
    """
    x = _validate_matrix(x)
    w = _weights(sample_weight, len(x))
    u = x @ params["encoder_weight"] + params["encoder_bias"]
    z, radius, safe = unit_circle(u, radius_epsilon)
    reconstruction = z @ params["decoder_weight"] + params["decoder_bias"]
    residual = reconstruction - x
    reconstruction_loss = np.sum(w[:, None] * residual**2) / x.shape[1]
    predicted_gradient = 2 * w[:, None] * residual / x.shape[1]
    gradient = {
        "decoder_weight": z.T @ predicted_gradient,
        "decoder_bias": predicted_gradient.sum(axis=0),
    }
    gz = predicted_gradient @ params["decoder_weight"].T
    uniformity_loss = 0.0
    if np.count_nonzero(w) >= 2:
        uniformity_loss, uniformity_gradient = uniformity_loss_gradient(z, temperature, w)
        gz += uniformity_weight * uniformity_gradient
    elif uniformity_weight:
        raise ValueError("A regularized batch needs at least two positive-weight rows.")
    gu = np.zeros_like(u)
    # Full Jacobian of radial normalization, including cross-component terms.
    gu[safe] = (gz[safe] - z[safe] * np.sum(gz[safe] * z[safe], axis=1)[:, None]) / radius[safe, None]
    gradient["encoder_weight"] = x.T @ gu
    gradient["encoder_bias"] = gu.sum(axis=0)
    total = float(reconstruction_loss + uniformity_weight * uniformity_loss)
    diagnostics = {
        "total_loss": total,
        "reconstruction_loss": float(reconstruction_loss),
        "uniformity_loss": float(uniformity_loss),
        "mean_latent_radius": float(np.sum(w * radius)),
        "minimum_latent_radius": float(radius[w > 0].min()),
        "near_zero_radius_fraction": float(np.sum(w * ~safe)),
        "mean_resultant_length_R": float(abs(np.sum(w * (z[:, 0] + 1j * z[:, 1])))),
    }
    return total, gradient, diagnostics


@dataclass
class CircularAutoencoder:
    params: dict
    mean: np.ndarray
    scale: np.ndarray
    active_features: np.ndarray
    config: dict

    def standardize(self, x):
        x = _validate_matrix(x)
        if x.shape[1] != len(self.mean):
            raise ValueError("Prediction feature count differs from the training feature order.")
        return ((x - self.mean) / self.scale)[:, self.active_features]

    def encode(self, x):
        standardized = self.standardize(x)
        u = standardized @ self.params["encoder_weight"] + self.params["encoder_bias"]
        return unit_circle(u, self.config.get("radius_epsilon", 1e-8))[0]

    def predict(self, x):
        z = self.encode(x)
        phase = np.arctan2(z[:, 1], z[:, 0]) % (2 * np.pi)
        phase[~self.phase_valid_mask(x)] = np.nan
        return phase

    def latent_radius(self, x):
        standardized = self.standardize(x)
        u = standardized @ self.params["encoder_weight"] + self.params["encoder_bias"]
        return np.linalg.norm(u, axis=1)

    def phase_valid_mask(self, x):
        return self.latent_radius(x) > self.config.get("radius_epsilon", 1e-8)

    def reconstruct(self, x):
        z = self.encode(x)
        normalized = z @ self.params["decoder_weight"] + self.params["decoder_bias"]
        result = np.broadcast_to(self.mean, (len(z), len(self.mean))).copy()
        result[:, self.active_features] += normalized * self.scale[self.active_features]
        return result

    def save(self, path):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        # A file handle keeps the supplied name exact (numpy otherwise appends .npz).
        with path.open("wb") as handle:
            np.savez_compressed(handle, **self.params, mean=self.mean, scale=self.scale,
                                active_features=self.active_features,
                                config_json=np.array(json.dumps(self.config, sort_keys=True)))

    @classmethod
    def load(cls, path):
        with np.load(path, allow_pickle=False) as arrays:
            params = {name: arrays[name].copy() for name in (
                "encoder_weight", "encoder_bias", "decoder_weight", "decoder_bias")}
            return cls(params, arrays["mean"].copy(), arrays["scale"].copy(),
                       arrays["active_features"].copy(), json.loads(str(arrays["config_json"])))


@dataclass
class FitResult:
    model: CircularAutoencoder
    phases: np.ndarray
    latent: np.ndarray
    history: pd.DataFrame
    diagnostics: dict
    phase_valid_mask: np.ndarray
    latent_radius: np.ndarray


def _initialize(n_features, rng):
    return {
        "encoder_weight": rng.normal(0, 1 / np.sqrt(n_features), (n_features, 2)),
        "encoder_bias": rng.normal(0, 0.05, 2),
        "decoder_weight": rng.normal(0, 0.1, (2, n_features)),
        "decoder_bias": np.zeros(n_features),
    }


def _fit(x, config, sample_weight):
    x = _validate_matrix(x)
    cfg = config if isinstance(config, ModelConfig) else ModelConfig(**(config or {}))
    cfg.validate()
    weights = _weights(sample_weight, len(x))
    positive = np.flatnonzero(weights > 0)
    if len(positive) < 2:
        raise ValueError("CYCLOPS fitting requires at least two positive-weight rows.")
    # The fitted moments use only the positive-weight training distribution.
    mean = np.sum(weights[:, None] * x, axis=0)
    variance = np.sum(weights[:, None] * (x - mean)**2, axis=0)
    active = variance > cfg.variance_epsilon
    if not active.any():
        raise ValueError("No variable positive-weight training features: circular phase is not identifiable.")
    scale = np.sqrt(np.where(active, variance, 1))
    standardized = ((x - mean) / scale)[:, active]
    train = standardized[positive]
    train_weights = weights[positive]
    covariance = train.T @ (train_weights[:, None] * train)
    eigenvalues = np.linalg.eigvalsh(covariance)
    numerical_rank = int(np.sum(eigenvalues > eigenvalues.max() * 1e-10))
    if numerical_rank < 2:
        raise ValueError("Training expression has rank below two: a nondegenerate circular trajectory is not identifiable.")
    eval_rng = np.random.default_rng(np.random.SeedSequence([cfg.seed, 918273]))
    evaluation = np.sort(eval_rng.choice(len(train), min(len(train), cfg.evaluation_size), replace=False))
    history, best, best_score = [], None, np.inf
    selected_restart, selected_epoch = None, None
    for restart in range(cfg.restarts):
        rng = np.random.default_rng(np.random.SeedSequence([cfg.seed, restart]))
        params = _initialize(train.shape[1], rng)
        first = {name: np.zeros_like(value) for name, value in params.items()}
        second = {name: np.zeros_like(value) for name, value in params.items()}
        iteration = 0
        for epoch in range(cfg.epochs + 1):
            if epoch == 0 or epoch % cfg.evaluation_every == 0 or epoch == cfg.epochs:
                score, _, metrics = loss_and_gradients(
                    params, train[evaluation], train_weights[evaluation],
                    uniformity_weight=cfg.uniformity_weight, temperature=cfg.temperature,
                    radius_epsilon=cfg.radius_epsilon)
                history.append({"restart": restart, "epoch": epoch, **metrics})
                if np.isfinite(score) and score < best_score:
                    best_score = score
                    best = {name: value.copy() for name, value in params.items()}
                    selected_restart, selected_epoch = restart, epoch
            if epoch == cfg.epochs:
                break
            permutation = rng.permutation(len(train))
            batches = [permutation[s:s + cfg.batch_size] for s in range(0, len(train), cfg.batch_size)]
            # Never silently drop the final cell or evaluate a singleton pair kernel.
            if len(batches) > 1 and len(batches[-1]) == 1:
                batches[-2] = np.concatenate([batches[-2], batches[-1]])
                batches.pop()
            for batch in batches:
                _, gradients, _ = loss_and_gradients(
                    params, train[batch], train_weights[batch],
                    uniformity_weight=cfg.uniformity_weight, temperature=cfg.temperature,
                    radius_epsilon=cfg.radius_epsilon)
                norm = np.sqrt(sum(np.sum(g**2) for g in gradients.values()))
                if not np.isfinite(norm):
                    raise FloatingPointError("Nonfinite gradient: fitting aborted without publishing phases.")
                factor = min(1.0, cfg.gradient_clip / max(norm, 1e-30))
                iteration += 1
                for name in params:
                    gradient = gradients[name] * factor
                    first[name] = 0.9 * first[name] + 0.1 * gradient
                    second[name] = 0.999 * second[name] + 0.001 * gradient**2
                    corrected_first = first[name] / (1 - 0.9**iteration)
                    corrected_second = second[name] / (1 - 0.999**iteration)
                    params[name] -= cfg.learning_rate * corrected_first / (np.sqrt(corrected_second) + 1e-8)
    if best is None:
        raise FloatingPointError("All model fits were nonfinite.")
    model = CircularAutoencoder(best, mean, scale, active, asdict(cfg))
    latent = model.encode(x)
    predicted = latent @ best["decoder_weight"] + best["decoder_bias"]
    full_reconstruction_loss = float(np.sum(weights[:, None] * (predicted - standardized)**2) / train.shape[1])
    phases = model.predict(x)
    _, raw_radii, raw_safe = unit_circle(standardized @ best["encoder_weight"] + best["encoder_bias"], cfg.radius_epsilon)
    mean_vector = np.sum(weights * (latent[:, 0] + 1j * latent[:, 1]))
    diagnostics = {
        "implementation": "numpy_affine_unit_circle_affine_autoencoder",
        "reproduction_status": "approximate reconstruction; presentation settings unavailable",
        "n_rows": len(x), "positive_weight_rows": len(positive),
        "input_features": x.shape[1], "active_features": int(active.sum()),
        "weighted_training_feature_rank": numerical_rank,
        "excluded_constant_feature_indices": np.flatnonzero(~active).tolist(),
        "preprocessing": "weighted training mean and population SD; constant features excluded",
        "objective": "weighted standardized-feature MSE + weight * log weighted off-diagonal Gaussian kernel mean",
        "uniformity_pair_weights": "w_i*w_j for i<j, renormalized within each batch",
        "optimizer": "Adam beta1=.9 beta2=.999 epsilon=1e-8, clipped global gradient",
        "minibatch_caveat": "batch-normalized weighted log-kernel loss is a stochastic approximation to the full empirical objective",
        "selected_restart": selected_restart, "selected_epoch": selected_epoch,
        "selected_evaluation_objective": best_score,
        "selection_rule": "minimum complete weighted objective on one fixed, label-free evaluation subset across all checkpoints/restarts",
        "evaluation_indices_in_input": positive[evaluation].tolist(),
        "evaluation_is_holdout": False,
        "full_training_reconstruction_loss": full_reconstruction_loss,
        "mean_resultant_length_R": float(abs(mean_vector)),
        "near_zero_radius_fraction": float(np.sum(weights * ~raw_safe)),
        "invalid_phase_rows": int(np.count_nonzero(~raw_safe)),
        "undefined_radius_policy": "NaN phase for norm<=epsilon; computational [1,0] fallback is never an inferred phase",
        "minimum_latent_radius": float(raw_radii[weights > 0].min()),
        "latent_unit_norm_max_error": float(np.max(np.abs(np.linalg.norm(latent, axis=1) - 1))),
        "collapsed_by_resultant_R_above_0_999": bool(abs(mean_vector) > 0.999),
        "phase_identifiability": "arbitrary rotation and reflection; no calibrated circadian time",
        "row_weights_are_biological_replication": False,
        "python_version": platform.python_version(), "numpy_version": np.__version__,
        "config": asdict(cfg),
    }
    return FitResult(model, phases, latent, pd.DataFrame(history), diagnostics, raw_safe, raw_radii)


def fit_cyclops(x, config=None, sample_weight=None):
    """Fit actual learned circle phases; no labels, PCA angles, or test-data scaling.

    X is cells/minibulks by genes after external count normalization. To project
    held-out donors, fit only on training rows and call result.model.predict(Xtest).
    sample_weight can equalize donor contribution; it does not make rows independent.
    """
    with threadpool_limits(limits=1):
        return _fit(x, config, sample_weight)


def load_model(path):
    return CircularAutoencoder.load(path)
