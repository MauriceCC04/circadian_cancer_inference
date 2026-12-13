"""Phase methods for the blood benchmark. Every method sees training people's expression only (no
times) and returns a phase (radians) per training and per held-out sample. Times are used in one
place, ``calibrate``: the rotation and reflection that map training phases onto training clock times,
applied unchanged to held-out people. So every arm is scored the same way, as absolute clock time.

Arms (see README.md for the design and stop rule)
``clock_pca``     PCA angle of person-centred, standardised clock genes.
``slides``        frozen slides model: CYCLOPS encoder + uniformity loss on the slides clock panel.
``cyclops``       CYCLOPS as published: seed cyclers -> standardise -> eigengenes (85% variance, <= 8)
                  -> circular autoencoder, no uniformity term. Cyclers = the reference's top 200
                  rhythmic genes (the role the mouse atlas plays in the original).
``penn``          faithful PENN 2024 reimplementation (``faithful_methods/penn2024.py``), all genes.
``chiral``        official CHIRAL on its 12 clock genes, train + test ordered jointly (transductive).
``frozen_ref``    gene cosines fixed from the external timed reference (top 100 non-clock genes);
                  per-person mesor and a global amplitude scale fitted without times.
``seed_only``     the hybrid's seed: the same as ``frozen_ref`` on the reference's clock genes.
``hybrid``        seeded cosine EM: seed phases -> cosinor screen of non-clock genes on training
                  people -> per-gene cosine refit (shrunk toward the reference, lambda = 1) -> phase
                  re-inference -> repeat 5 times. Held-out people: genes and cosines frozen, only their
                  own mesor and phases estimated.
Ablations: ``hybrid_1iter`` (one pass), ``hybrid_noshrink`` (lambda = 0), ``hybrid_pcaseed`` (seed from
``clock_pca`` instead of the reference), ``cyclops_hybrid_genes`` (CYCLOPS on the hybrid's final genes), ``cyclops_centred`` (CYCLOPS on
person-centred input), ``hybrid_datadriven`` (clock-PCA seed and no shrinkage: no external timing at all).
Null: ``hybrid`` with the seed phases permuted across training samples (every later step rerun).
"""
from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXT = HERE.parent
for p in (EXT / "timed_objectives", EXT / "faithful_methods", EXT / "muscle_pilot", EXT / "human_transfer",
          EXT.parent / "slides_reproduction"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from clockfree import HELD_OUT_CLOCK  # noqa: E402

GRID = np.linspace(0, 2 * np.pi, 192, endpoint=False)
H = 12 / np.pi
CHIRAL_CRG = ["DBP", "PER3", "TEF", "NR1D2", "PER1", "PER2", "NPAS2", "ARNTL", "NR1D1", "CRY1", "CRY2", "CIART"]
SLIDES_PANEL = ["ARNTL", "CLOCK", "NPAS2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "RORA",
                "TIMELESS", "TIPIN", "DBP", "NFIL3"]


# ----------------------------------------------------------------------------- helpers
def wrap_h(d):
    return (np.asarray(d) + 12) % 24 - 12


def centre_within(x, subject):
    x = np.array(x, float, copy=True)
    for s in np.unique(subject):
        m = subject == s
        x[m] -= x[m].mean(axis=0)
    return x


def calibrate(theta_tr, hours_tr):
    """Sign and rotation that map training phases onto training clock times (least circular error)."""
    truth = np.exp(1j * np.asarray(hours_tr) / H)
    pos, neg = truth @ np.exp(-1j * theta_tr), truth @ np.exp(1j * theta_tr)
    return (1, np.angle(pos)) if abs(pos) >= abs(neg) else (-1, np.angle(neg))


def to_hours(theta, sign, rot):
    return ((rot + sign * np.asarray(theta)) * H) % 24


@dataclass
class Study:
    name: str
    x: pd.DataFrame          # samples x genes, natural-log expression
    subject: np.ndarray      # person id per sample
    hour: np.ndarray         # clock time of the draw, 0-24
    condition: np.ndarray    # e.g. control / sleep_restriction
    meta: dict = field(default_factory=dict)

    def subset(self, mask):
        mask = np.asarray(mask)
        return Study(self.name, self.x.loc[mask], self.subject[mask], self.hour[mask], self.condition[mask], self.meta)


@dataclass
class Reference:
    """Per-gene cosine from an independent timed study: x = m_p + a cos(t) + b sin(t), t = clock time."""
    a: pd.Series
    b: pd.Series
    r2: pd.Series
    source: str

    @classmethod
    def fit(cls, study: Study, min_mean_quantile=0.25):
        x = study.x
        keep = x.mean(axis=0) >= x.mean(axis=0).quantile(min_mean_quantile)
        x = x.loc[:, keep]
        t = study.hour / H
        design = centre_within(np.column_stack([np.cos(t), np.sin(t)]), study.subject)
        xc = centre_within(x.to_numpy(float), study.subject)
        coef, *_ = np.linalg.lstsq(design, xc, rcond=None)
        resid = xc - design @ coef
        r2 = 1 - (resid ** 2).sum(0) / np.maximum((xc ** 2).sum(0), 1e-12)
        g = x.columns
        return cls(pd.Series(coef[0], g), pd.Series(coef[1], g), pd.Series(r2, g), study.name)

    def top(self, n, exclude=(), within=None):
        r = self.r2.drop([g for g in exclude if g in self.r2.index], errors="ignore")
        if within is not None:
            r = r[r.index.isin(within)]
        return list(r.sort_values(ascending=False).index[:n])


# ----------------------------------------------------------------------------- fixed-cosine phase inference
def anchored_phases(x, subject, a, b, kappa=1.0, iters=30):
    """Phase per sample and mesor per person given fixed gene cosines (least squares, alternating)."""
    x = np.asarray(x, float)
    r = kappa * (np.outer(np.cos(GRID), a) + np.outer(np.sin(GRID), b))  # X x G
    m = np.zeros_like(x)
    for s in np.unique(subject):
        m[subject == s] = x[subject == s].mean(axis=0)
    idx = np.zeros(len(x), int)
    for _ in range(iters):
        resid = x - m
        # ||resid - r_k||^2 = const - 2 resid.r_k + |r_k|^2
        score = 2 * resid @ r.T - (r ** 2).sum(1)[None, :]
        new = score.argmax(1)
        for s in np.unique(subject):
            sel = subject == s
            m[sel] = (x[sel] - r[new[sel]]).mean(axis=0)
        if np.array_equal(new, idx):
            break
        idx = new
    sse = ((x - m - r[idx]) ** 2).sum()
    return GRID[idx], sse


def fit_kappa(x, subject, a, b, grid=np.round(np.arange(0.25, 2.01, 0.25), 2)):
    """Global amplitude scale by least squares, no times (platform and tissue rescaling)."""
    best = min(((anchored_phases(x, subject, a, b, k)[1], k) for k in grid))
    return best[1]


def cosinor_fit(xc, theta, subject):
    """Per-gene cosine on person-centred data given phases: coefficients and partial R^2."""
    d = centre_within(np.column_stack([np.cos(theta), np.sin(theta)]), subject)
    coef, *_ = np.linalg.lstsq(d, xc, rcond=None)
    resid = xc - d @ coef
    r2 = 1 - (resid ** 2).sum(0) / np.maximum((xc ** 2).sum(0), 1e-12)
    return coef[0], coef[1], r2


# ----------------------------------------------------------------------------- arms
@dataclass
class Config:
    n_genes: int = 100
    iterations: int = 5
    shrink: float = 1.0
    n_cyclers: int = 200
    cyclops_epochs: int = 300
    seed: int = 1
    min_mean_quantile: float = 0.25


def _clock_cols(cols, genes):
    s = set(cols)
    return [g for g in genes if g in s]


def clock_pca(tr: Study, te: Study, cfg: Config):
    genes = _clock_cols(tr.x.columns, sorted(HELD_OUT_CLOCK))
    xtr = centre_within(tr.x[genes].to_numpy(float), tr.subject)
    xte = centre_within(te.x[genes].to_numpy(float), te.subject)
    sd = xtr.std(0)
    sd[sd == 0] = 1
    _, _, vt = np.linalg.svd(xtr / sd, full_matrices=False)
    proj = lambda z: (z / sd) @ vt[:2].T  # noqa: E731
    ang = lambda p: np.arctan2(p[:, 1], p[:, 0]) % (2 * np.pi)  # noqa: E731
    return ang(proj(xtr)), ang(proj(xte)), dict(genes=len(genes))


def _cyclops_fit(xtr, xte, objective, cfg, eigen=True):
    from objectives import FitConfig, fit
    mean, sd = xtr.mean(0), xtr.std(0)
    sd[sd == 0] = 1
    ztr, zte = (xtr - mean) / sd, (xte - mean) / sd
    if eigen:  # CYCLOPS: eigengenes holding 85% of the variance, at most 8
        _, s, vt = np.linalg.svd(ztr, full_matrices=False)
        k = int(np.clip(np.searchsorted(np.cumsum(s ** 2) / (s ** 2).sum(), 0.85) + 1, 2, 8))
        ztr, zte = ztr @ vt[:k].T, zte @ vt[:k].T
    model, diag = fit(ztr, FitConfig(objective=objective, seed=cfg.seed, epochs=cfg.cyclops_epochs,
                                     batch_size=64))
    return model.predict(ztr), model.predict(zte), dict(collapsed=diag.get("collapsed_R_above_0_999"),
                                                         features=ztr.shape[1])


def slides(tr, te, cfg):
    genes = _clock_cols(tr.x.columns, SLIDES_PANEL)
    a, b, d = _cyclops_fit(tr.x[genes].to_numpy(float), te.x[genes].to_numpy(float), "cyclops_uniformity", cfg, eigen=False)
    d["genes"] = len(genes)
    return a, b, d


def cyclops(tr, te, cfg, ref: Reference, genes=None):
    genes = genes or [g for g in ref.top(cfg.n_cyclers) if g in set(tr.x.columns)]
    a, b, d = _cyclops_fit(tr.x[genes].to_numpy(float), te.x[genes].to_numpy(float), "cyclops_plain", cfg)
    d["genes"] = len(genes)
    return a, b, d


def cyclops_centred(tr, te, cfg, ref):
    """CYCLOPS with each person's mean removed first (matched to the hybrid's within-person centring)."""
    genes = [g for g in ref.top(cfg.n_cyclers) if g in set(tr.x.columns)]
    xtr = centre_within(tr.x[genes].to_numpy(float), tr.subject)
    xte = centre_within(te.x[genes].to_numpy(float), te.subject)
    a, b, d = _cyclops_fit(xtr, xte, "cyclops_plain", cfg)
    d["genes"] = len(genes)
    return a, b, d


def penn(tr, te, cfg):
    from penn2024 import PENN, PennConfig
    model = PENN(PennConfig(seed=cfg.seed)).fit(tr.x.to_numpy(float))
    return model.predict(tr.x.to_numpy(float)), model.predict(te.x.to_numpy(float)), dict(genes=len(model.cols))


def chiral(tr, te, cfg, chiral_r, rscript="Rscript"):
    from muscle_pilot import chiral_phases
    x = pd.concat([tr.x, te.x])
    x.index = [f"s{i}" for i in range(len(x))]
    genes = _clock_cols(x.columns, CHIRAL_CRG)
    theta, iters = chiral_phases(x, genes, cfg.seed, chiral_r, rscript)
    return theta[:len(tr.x)], theta[len(tr.x):], dict(genes=len(genes), iterations=iters)


def frozen(tr, te, ref: Reference, genes):
    a, b = ref.a[genes].to_numpy(), ref.b[genes].to_numpy()
    xtr, xte = tr.x[genes].to_numpy(float), te.x[genes].to_numpy(float)
    kappa = fit_kappa(xtr, tr.subject, a, b)
    th_tr, _ = anchored_phases(xtr, tr.subject, a, b, kappa)
    th_te, _ = anchored_phases(xte, te.subject, a, b, kappa)
    return th_tr, th_te, dict(genes=len(genes), kappa=kappa)


def frozen_ref(tr, te, cfg, ref):
    genes = [g for g in ref.top(cfg.n_genes, exclude=HELD_OUT_CLOCK) if g in set(tr.x.columns)]
    return frozen(tr, te, ref, genes)


def seed_genes(tr, ref):
    return [g for g in sorted(HELD_OUT_CLOCK) if g in set(tr.x.columns) and g in ref.a.index]


def seed_only(tr, te, cfg, ref):
    return frozen(tr, te, ref, seed_genes(tr, ref))


def hybrid(tr, te, cfg, ref, *, seed="reference", permute_rng=None, iterations=None, shrink=None):
    """Seeded cosine EM. Times are never used. Returns phases and the final gene list."""
    iterations = cfg.iterations if iterations is None else iterations
    shrink = cfg.shrink if shrink is None else shrink
    x_all = tr.x
    expressed = x_all.columns[x_all.mean(axis=0) >= x_all.mean(axis=0).quantile(cfg.min_mean_quantile)]
    candidates = [g for g in expressed if g not in HELD_OUT_CLOCK]
    xc = centre_within(x_all[candidates].to_numpy(float), tr.subject)
    if seed == "reference":
        theta = seed_only(tr, tr, cfg, ref)[0]
    elif seed == "pca":
        theta = clock_pca(tr, tr, cfg)[0]
    else:
        raise ValueError(seed)
    if permute_rng is not None:
        theta = permute_rng.permutation(theta)
    trace = []
    for it in range(iterations):
        a, b, r2 = cosinor_fit(xc, theta, tr.subject)
        top = np.argsort(-r2)[:cfg.n_genes]
        genes = [candidates[i] for i in top]
        a, b = a[top], b[top]
        if shrink > 0:
            ra = ref.a.reindex(genes).to_numpy()
            rb = ref.b.reindex(genes).to_numpy()
            has = np.isfinite(ra) & np.isfinite(rb)
            a = np.where(has, (a + shrink * np.nan_to_num(ra)) / (1 + shrink), a)
            b = np.where(has, (b + shrink * np.nan_to_num(rb)) / (1 + shrink), b)
        new, _ = anchored_phases(tr.x[genes].to_numpy(float), tr.subject, a, b)
        trace.append(float(np.mean(np.abs(np.angle(np.exp(1j * (new - theta)))))) * H)
        theta = new
    th_te, _ = anchored_phases(te.x[genes].to_numpy(float), te.subject, a, b)
    return theta, th_te, dict(genes=len(genes), gene_list=genes, step_change_hours=trace,
                              clock_in_readout=int(np.isin(genes, list(HELD_OUT_CLOCK)).sum()))


# ----------------------------------------------------------------------------- synthetic data
def synthetic(seed=7, n_people=(24, 22, 14), n_genes=600, n_rhythmic=150, noise=0.35, chronotype_sd=1.0,
              platform_scale=(1.0, 1.0, 0.7)):
    """Three timed 'studies' (dev, transfer, reference) of people sampled every 3-4 h over ~27 h.
    People differ in mesor and in internal phase (chronotype, hours); the reference study's platform
    compresses amplitudes. Clock genes are among the rhythmic ones."""
    rng = np.random.default_rng(seed)
    genes = [f"G{i:04d}" for i in range(n_genes)]
    clock = sorted(HELD_OUT_CLOCK)[:16]
    genes[:len(clock)] = clock
    peak = rng.uniform(0, 24, n_genes)
    amp = np.where(np.arange(n_genes) < n_rhythmic, rng.uniform(0.15, 0.6, n_genes), 0.0)
    base = rng.normal(7, 1.5, n_genes)
    out = {}
    for name, n_p, step, scale in zip(("dev", "transfer", "reference"), n_people, (3, 4, 4), platform_scale):
        rows, subj, hrs = [], [], []
        for p in range(n_p):
            level = base + rng.normal(0, 0.4, n_genes)
            shift = rng.normal(0, chronotype_sd)
            start = rng.uniform(0, 24)
            for t in np.arange(start, start + 27, step):
                h = t % 24
                rows.append(level + scale * amp * np.cos(2 * np.pi * (h - shift - peak) / 24) + rng.normal(0, noise, n_genes))
                subj.append(f"{name}{p:02d}")
                hrs.append(h)
        x = pd.DataFrame(np.array(rows), columns=genes)
        out[name] = Study(name, x, np.array(subj), np.array(hrs, float), np.array(["control"] * len(rows)))
    return out
