"""PENN as described in Ansary Ogholbake & Cheng 2024 (Neural Comput Appl 36:20653),
"Gene expression clock". PyTorch reimplementation; no official 2024 code exists.

Paper steps and how they are implemented here (deviations marked DEV):

1. z-score every gene across samples (Eq. 1).
2. PyMDE 2-D embedding (paper: PyMDE 0.1.18, local-structure preserving,
   i.e. ``pymde.preserve_neighbors``), normalise to the unit circle, rough phase
   = atan2. DEV: PyMDE defaults; the paper gives no MDE settings.
3. CosinorPy single-component fit of every gene to the rough phase; keep genes
   with amplitude >= a (a = 1 on z-scores) and p <= epsilon, epsilon chosen per
   dataset in [1e-12, 1e-5] "to select approximately 200 genes". Here the
   threshold is picked label-free from that grid as the one whose count is
   closest to 200. The cosinor fit is the same OLS model as CosinorPy n=1
   (F-test p value) written in numpy. DEV: if fewer than 20 genes pass,
   the top 200 by p among amplitude-passing genes (then all genes) are used,
   and this is recorded.
4. DNN 512-256-128-64-32-2, linear hidden layers (paper ablation: no activation
   best), 2-unit output normalised onto the unit circle. Greedy layer-wise
   shallow-AE pre-training, 20 epochs per layer, MSE.
5. Preliminary phase -> cosinor initialisation of L_g, A_g, phi_g.
6. Fine-tune the whole stack for 300 full-batch epochs on Eq. 4,
   mean_i mean_g (x_gi - L_g - A_g cos(phi_i + phi_g))^2 with D-Adapt SGD.
   DEV: squared error; the extracted Eq. 4 text loses the exponent, and the
   2023 public code uses squared error. Period fixed at 24 h (Eq. 3 has no
   omega; the 2023 code learned one).

Differences from the 2023 public repository (aramansary/PENN @0223b8f): that
code uses 4 PCA eigengenes instead of screened genes, an 8-4-2 encoder, a softmax
decoder with reconstruction loss plus lambda=0.1 cosine loss, a learnable period
per eigengene, SGD lr 0.5, batch 12, 1000 epochs, and no pre-training.

PENN is inductive: the trained encoder can phase new samples, so held-out mice
are scored truly out of sample (screening and training on the other mice only).
"""

from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np
from scipy import stats

P_GRID = (1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5)


@dataclass
class PennConfig:
    amplitude_threshold: float = 1.0
    target_genes: int = 200
    hidden: tuple = (512, 256, 128, 64, 32)
    pretrain_epochs: int = 20
    finetune_epochs: int = 300
    optimizer: str = "dadapt_sgd"
    seed: int = 0
    mde_neighbors: int | None = None
    center_code: bool = False  # DEV switch (off = paper): centre the 2-D code before the unit circle


def cosinor(x, theta):
    """OLS y = M + b cos + c sin for every column; returns mesor, amplitude, acrophase, p (F-test)."""
    n = len(theta)
    d = np.column_stack([np.ones(n), np.cos(theta), np.sin(theta)])
    beta, *_ = np.linalg.lstsq(d, x, rcond=None)
    resid = x - d @ beta
    rss = np.sum(resid ** 2, 0)
    tss = np.sum((x - x.mean(0)) ** 2, 0)
    f = ((tss - rss) / 2) / np.maximum(rss / (n - 3), 1e-300)
    p = stats.f.sf(f, 2, n - 3)
    amp = np.hypot(beta[1], beta[2])
    acro = np.arctan2(-beta[2], beta[1])  # y = M + A cos(theta + acro)
    return beta[0], amp, acro, p


def rough_phase_mde(z, seed, tries=5):
    """PyMDE can fail with a NaN line search on small cohorts. DEV: retry with the next
    seeds; if every try fails, use the first two PCs. The route taken is returned."""
    import pymde
    import torch
    for k in range(tries):
        pymde.seed(seed + k)
        torch.manual_seed(seed + k)
        try:
            emb = pymde.preserve_neighbors(torch.tensor(z, dtype=torch.float64), embedding_dim=2,
                                           verbose=False).embed(verbose=False).numpy()
        except Exception:
            continue
        if np.isfinite(emb).all():
            emb = emb - emb.mean(0)
            return np.arctan2(emb[:, 0], emb[:, 1]), f"mde(seed+{k})"
    _, _, vt = np.linalg.svd(z - z.mean(0), full_matrices=False)
    p = z @ vt[:2].T
    return np.arctan2(p[:, 0], p[:, 1]), "pca_fallback"


def screen(z, theta, cfg):
    _, amp, _, p = cosinor(z, theta)
    passing = {t: np.flatnonzero((amp >= cfg.amplitude_threshold) & (p <= t)) for t in P_GRID}
    t = min(P_GRID, key=lambda t: (abs(len(passing[t]) - cfg.target_genes), t))
    chosen, note = passing[t], f"amp>={cfg.amplitude_threshold}, p<={t:g}"
    if len(chosen) < 20:
        pool = np.flatnonzero(amp >= cfg.amplitude_threshold)
        pool = pool if len(pool) >= 20 else np.arange(z.shape[1])
        chosen = pool[np.argsort(p[pool])[:cfg.target_genes]]
        note = f"fallback: top {len(chosen)} by p ({'amp-passing' if len(pool) < z.shape[1] else 'all genes'})"
    return np.sort(chosen), note


def _optimizer(params, name):
    import torch
    if name == "dadapt_sgd":
        try:
            from dadaptation import DAdaptSGD
            return DAdaptSGD(params, lr=1.0), name
        except ImportError:
            pass
    return torch.optim.Adam(params, lr=1e-3), "adam(fallback)"


def _unit(h):
    import torch
    return h / torch.clamp(torch.linalg.norm(h, dim=1, keepdim=True), min=1e-8)


class PENN:
    def __init__(self, cfg: PennConfig):
        self.cfg = cfg

    def fit(self, x):
        import torch
        cfg = self.cfg
        torch.manual_seed(cfg.seed)
        np.random.seed(cfg.seed)
        self.mean, self.sd = x.mean(0), x.std(0)
        self.sd[self.sd == 0] = 1
        z = (x - self.mean) / self.sd
        theta0, self.rough_route = rough_phase_mde(z, cfg.seed)
        self.cols, self.screen_note = screen(z, theta0, cfg)
        xs = torch.tensor(z[:, self.cols], dtype=torch.float32)
        sizes = (xs.shape[1],) + tuple(cfg.hidden) + (2,)
        layers, h = [], xs
        self.optimizer_used = None
        for a, b in zip(sizes[:-1], sizes[1:]):  # greedy layer-wise shallow AEs
            enc, dec = torch.nn.Linear(a, b), torch.nn.Linear(b, a)
            opt, self.optimizer_used = _optimizer(list(enc.parameters()) + list(dec.parameters()), cfg.optimizer)
            for _ in range(cfg.pretrain_epochs):
                opt.zero_grad()
                code = enc(h)
                if b == 2:
                    code = _unit(code - code.mean(0) if cfg.center_code else code)
                loss = torch.mean((dec(code) - h) ** 2)
                loss.backward()
                opt.step()
            layers.append(enc)
            with torch.no_grad():
                h = enc(h)
        self.net = torch.nn.Sequential(*layers)
        self.code_mean = None
        with torch.no_grad():
            pre = self._phase_t(xs).numpy()
        mes, amp, acro, _ = cosinor(xs.numpy(), pre)
        self.L = torch.nn.Parameter(torch.tensor(mes, dtype=torch.float32))
        self.A = torch.nn.Parameter(torch.tensor(amp, dtype=torch.float32))
        self.phi = torch.nn.Parameter(torch.tensor(acro, dtype=torch.float32))
        opt, _ = _optimizer(list(self.net.parameters()) + [self.L, self.A, self.phi], cfg.optimizer)
        self.trace = []
        for epoch in range(cfg.finetune_epochs):  # full batch, Eq. 4
            opt.zero_grad()
            ph = self._phase_t(xs)
            fit = self.L + self.A * torch.cos(ph[:, None] + self.phi)
            loss = torch.mean((xs - fit) ** 2)
            loss.backward()
            opt.step()
            if epoch % 25 == 0 or epoch == cfg.finetune_epochs - 1:
                self.trace.append((epoch, float(loss.detach())))
        if cfg.center_code:
            with torch.no_grad():
                self.code_mean = self.net(xs).mean(0)
        return self

    def _phase_t(self, xs):
        import torch
        code = self.net(xs)
        if self.cfg.center_code:
            code = code - (code.mean(0) if self.code_mean is None else self.code_mean)
        u = _unit(code)
        return torch.atan2(u[:, 0], u[:, 1])

    def predict(self, x):
        import torch
        z = ((x - self.mean) / self.sd)[:, self.cols]
        with torch.no_grad():
            return self._phase_t(torch.tensor(z, dtype=torch.float32)).numpy() % (2 * np.pi)

    def diagnostics(self, genes):
        return dict(penn_rough_phase=self.rough_route, penn_n_genes=len(self.cols), penn_screen=self.screen_note, penn_optimizer=self.optimizer_used,
                    penn_final_loss=self.trace[-1][1], penn_loss_trace=";".join(f"{e}:{v:.4g}" for e, v in self.trace),
                    penn_genes=",".join(np.asarray(genes)[self.cols][:300]), penn_config=str(asdict(self.cfg)))
