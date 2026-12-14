"""Single-cell pilot on GSE145197: the frozen slides pipeline against a reference-anchored count model.

Proposal pilot 1 (``extensions/NEW_METHODS_PROPOSAL.md``). Mouse hepatocytes, 10 mice at ZT0/6/12/18,
every QC-passing cell (the earlier liver runs capped each mouse at 500 cells). Leave one mouse out;
everything learned is learned on the training mice only.

Arms
``slides``       Frozen slides pipeline: log-normalised clock panel, KNN minibulks (k = 50, within
                 mouse), CYCLOPS with the uniformity loss (``objectives.FitConfig`` defaults), trained
                 on the training mice's pools. Per-mouse phase = circular mean of its pools. Per-cell
                 phase = the trained encoder applied to each single cell.
``nb_ref``       Negative-binomial count model per cell with a uniform phase prior on a 96-point grid
                 (the scRitmo likelihood): log mu = log depth + m_g + k*(a_g cos t + b_g sin t). Gene
                 rhythms a_g, b_g (phase AND amplitude, k = 1) are FIXED from the independent Atger bulk
                 liver reference (top ``--n-ref`` genes by partial R^2, the clock panel and every
                 HELD_OUT_CLOCK name removed, zonation markers removed). m_g and dispersion are fitted by
                 EM on the training mice's cells with phases integrated out, without labels. Phase is
                 read in ZT directly.
``nb_ref_zon``   ``nb_ref`` plus a per-gene zonation term beta_g * z (z from landmark genes).
``scritmo_ref``  Official scRitmo (``scritmo.ml.Scritmo``, phases fixed to Atger, mesor, amplitude and
                 dispersion learned on the training mice's cells, then ``predict`` on the held-out
                 mouse). Runs only if ``import scritmo.ml`` works (see README for the env).
``scritmo_zhang`` Official scRitmo with its packaged Zhang core-clock reference, as published.

Scores (``summary.tsv``, ``paired.tsv``, ``decision.tsv``)
* per-mouse error: circular mean of the held-out mouse's cell phases vs its ZT, after rotation and
  reflection learned on the training mice (``registered``) and, for reference arms, with no
  registration at all (``absolute``);
* per-cell error: each held-out cell's phase vs its mouse's ZT (registered), averaged per mouse;
* calibration (count-model arms): cells simulated from the fitted model at the held-out mouse's own
  depths and zonation, with uniform true phases; coverage of the 50% and 90% highest-posterior-density sets;
* desynchrony: sigma_bio = sqrt(sigma_data^2 - sigma_tech^2), sigma_tech from cells simulated at one phase;
* robustness: Spearman rho of the per-cell signed residual with log depth and with zonation;
* spacing: ``half_cycle`` scenario (ZT0 and ZT6 mice only), gap between ZT6 and ZT0 predictions.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
TIMED = REPO / "extensions/timed_objectives"
for p in (str(TIMED), str(REPO / "slides_reproduction")):
    if p not in sys.path:
        sys.path.insert(0, p)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import special, stats  # noqa: E402

import cells  # noqa: E402
from clockfree import HELD_OUT_CLOCK  # noqa: E402
from features import pool  # noqa: E402
from objectives import FitConfig, fit  # noqa: E402

GRID = np.linspace(0, 2 * np.pi, 96, endpoint=False)
H = 12 / np.pi  # radians -> hours
# Zonation landmarks (Halpern et al. 2017; Droin et al. 2021 use a longer list). Markers with Atger partial
# R^2 >= 0.3 are dropped at run time so that z does not carry time.
CENTRAL = ["GLUL", "CYP2E1", "OAT", "LECT2", "RHBG", "CYP1A2", "AXIN2", "SLC1A2"]
PORTAL = ["CYP2F2", "HAL", "SDS", "ASS1", "HSD17B13", "PCK1", "ALDOB", "CPS1"]
ARMS = ("slides", "nb_ref", "nb_ref_zon", "scritmo_ref", "scritmo_zhang")
KAPPAS = (1.0,)  # amplitude fixed to the reference; --fit-amplitude scans (0.5 ... 1.5)


# ----------------------------------------------------------------------------- circular helpers
def wrap_h(d):
    return (d + 12) % 24 - 12


def circ_mean(theta, w=None):
    v = np.average(np.exp(1j * theta), weights=w)
    return np.angle(v) % (2 * np.pi), abs(v)


def circ_sd_hours(theta):
    r = abs(np.mean(np.exp(1j * theta)))
    return float(np.sqrt(-2 * np.log(max(r, 1e-12))) * H)


def orient(theta_tr, hours_tr):
    truth = np.exp(1j * hours_tr / H)
    pos, neg = truth @ np.exp(-1j * theta_tr), truth @ np.exp(1j * theta_tr)
    return (1, np.angle(pos)) if abs(pos) >= abs(neg) else (-1, np.angle(neg))


def to_hours(theta, sign, rot):
    return ((rot + sign * theta) * H) % 24


# ----------------------------------------------------------------------------- data
def load(args):
    if args.source == "synthetic":
        import clockfree
        data, wide, _ = clockfree.synthetic_inputs(seed=7, ref_noise_hours=1.0)
        ref = wide.set_index("gene")
        central, portal = [f"AXIS{i}" for i in range(0, 5)], [f"AXIS{i}" for i in range(5, 10)]
        return data, ref, central, portal
    data = cells.read_droin(args.archive, cap=args.cap)
    ref = pd.read_csv(args.reference, sep="\t").set_index("gene")
    rhythmic = set(ref.index[ref.partial_r2 >= 0.3])
    central = [g for g in CENTRAL if g not in rhythmic]
    portal = [g for g in PORTAL if g not in rhythmic]
    return data, ref, central, portal


def zonation(data, central, portal):
    """Per-cell coordinate: mean log-normalised pericentral minus periportal landmarks, standardised.
    Label-free and fold-independent (no time information is used)."""
    rows = np.arange(len(data.mouse))
    parts = []
    for genes, sign in ((central, 1.0), (portal, -1.0)):
        cols = data.gene_index(genes)
        if len(cols):
            parts.append(sign * data.log_normalized(rows, cols).mean(axis=1))
    z = np.sum(parts, axis=0) if parts else np.zeros(len(rows))
    return (z - z.mean()) / (z.std() if z.std() > 0 else 1.0)


def reference_genes(data, ref, train_rows, n_ref, exclude, min_detected=0.05):
    """Top Atger genes by partial R^2, present and detected in >= 5% of training cells; label-free."""
    lookup = {g: i for i, g in enumerate(data.genes)}
    detected = np.asarray((data.counts[train_rows] > 0).mean(axis=0)).ravel()
    out = []
    for g in ref.sort_values("partial_r2", ascending=False).index:
        if g in exclude or g not in lookup or detected[lookup[g]] < min_detected:
            continue
        out.append(g)
        if len(out) == n_ref:
            break
    return out


# ----------------------------------------------------------------------------- count model
class NBRef:
    """Fixed-rhythm NB model over a phase grid. a, b: reference ln-scale cos/sin coefficients.

    The mesor (and zonation slope) are learned with the phases integrated out (EM on the marginal
    likelihood, as scRitmo does with Adam), not from cohort means: a cohort mean is biased whenever the
    training cells' phases are not uniform, which is what pushes bunched times 12 h apart."""

    def __init__(self, a, b, use_z):
        self.a, self.b, self.use_z = np.asarray(a, float), np.asarray(b, float), use_z
        self.amp = np.hypot(self.a, self.b)

    def _design(self, z, n):
        return np.column_stack([np.ones(n), z]) if self.use_z else np.ones((n, 1))

    def _rhythm(self, kappa):
        return kappa * (np.outer(np.cos(GRID), self.a) + np.outer(np.sin(GRID), self.b))  # X x G

    def _base(self, s, design):
        return np.log(s)[:, None] + design @ self.coef  # n x G

    def _loglik(self, y, s, design, kappa, chunk=400):
        base = self._base(s, design)
        rhythm = self._rhythm(kappa)
        r = 1.0 / self.disp
        out = np.empty((len(y), len(GRID)))
        for i in range(0, len(y), chunk):
            lm = base[i:i + chunk, None, :] + rhythm[None]  # c x X x G
            yy = y[i:i + chunk, None, :]
            out[i:i + chunk] = (yy * lm - (r + yy) * np.log(r + np.exp(lm))).sum(-1)
        return out

    def _weights(self, y, s, design, kappa):
        ll = self._loglik(y, s, design, kappa)
        total = special.logsumexp(ll, axis=1)
        return np.exp(ll - total[:, None]), float(total.sum())

    def _m_step(self, y, s, design, w, kappa):
        er = w @ np.exp(self._rhythm(kappa))                 # n x G: E[exp(rhythm)] under each cell's posterior
        emu = np.exp(self._base(s, design)) * er
        self.coef[0] += np.log((y.sum(0) + 1e-3) / (emu.sum(0) + 1e-3))
        if self.use_z:
            emu = np.exp(self._base(s, design)) * er
            z = design[:, 1]
            self.coef[1] += np.clip((z @ (y - emu)) / ((z ** 2) @ emu + 1e-6), -1, 1)
        emu = np.exp(self._base(s, design)) * er
        self.disp = np.clip(((y - emu) ** 2 - emu).sum(0) / (emu ** 2).sum(0), 1e-3, 20.0)

    def fit(self, y, s, z, rng, max_cells=4000, iters=8):
        n, g = y.shape
        sub = rng.choice(n, min(n, max_cells), replace=False)
        y, s, z = y[sub], s[sub], z[sub]
        design = self._design(z, len(y))
        self.coef = np.zeros((design.shape[1], g))
        self.coef[0] = np.log((y.sum(0) + 0.5) / s.sum()) - np.log(special.i0(self.amp))
        self.disp = np.full(g, 0.5)
        w = np.full((len(y), len(GRID)), 1 / len(GRID))
        for _ in range(iters):  # EM at the reference amplitude
            self._m_step(y, s, design, w, 1.0)
            w, _ = self._weights(y, s, design, 1.0)
        best = None
        start = (self.coef.copy(), self.disp.copy())
        for k in KAPPAS:  # one shared amplitude scale, by marginal likelihood after a short EM
            self.coef, self.disp = start[0].copy(), start[1].copy()
            wk = w
            for _ in range(3):
                self._m_step(y, s, design, wk, k)
                wk, tot = self._weights(y, s, design, k)
            if best is None or tot > best[0]:
                best = (tot, k, self.coef.copy(), self.disp.copy())
        _, self.kappa, self.coef, self.disp = best
        self.marginal_loglik = best[0]
        return self

    def posterior(self, y, s, z):
        ll = self._loglik(y, s, self._design(z, len(y)), self.kappa)
        ll -= ll.max(axis=1, keepdims=True)
        p = np.exp(ll)
        return p / p.sum(axis=1, keepdims=True)

    def simulate(self, theta, s, z, rng):
        lm = self._base(s, self._design(z, len(s))) + self.kappa * (
            np.outer(np.cos(theta), self.a) + np.outer(np.sin(theta), self.b))
        r = 1.0 / self.disp
        return rng.negative_binomial(r[None, :], r / (r + np.exp(lm)))


def summarise_posterior(p):
    v = p @ np.exp(1j * GRID)
    mode = GRID[np.argmax(p, axis=1)]
    sd = np.sqrt(-2 * np.log(np.clip(np.abs(v), 1e-12, 1)))
    return mode, np.angle(v) % (2 * np.pi), sd


def credible_cover(p, truth, levels=(0.5, 0.9)):
    """Fraction of cells whose true phase lies in the highest-posterior-density set holding each level.
    The density at the true phase is interpolated on the circular grid, and the truth counts as covered
    when the posterior mass on grid points denser than it is below the level (no rounding to grid cells,
    which would over-cover by up to one grid step)."""
    n_x = p.shape[1]
    pos = (truth % (2 * np.pi)) / (2 * np.pi) * n_x
    lo = np.floor(pos).astype(int) % n_x
    hi = (lo + 1) % n_x
    w = pos - np.floor(pos)
    rows = np.arange(len(p))
    d_true = (1 - w) * p[rows, lo] + w * p[rows, hi]
    mass_above = np.where(p > d_true[:, None], p, 0.0).sum(axis=1)
    return {lev: float((mass_above < lev).mean()) for lev in levels}


# ----------------------------------------------------------------------------- scRitmo (optional)
def scritmo_available():
    try:
        import scritmo.ml  # noqa: F401
        return True
    except Exception as err:  # noqa: BLE001
        print(f"scRitmo not importable ({err}); scritmo_* arms skipped", file=sys.stderr, flush=True)
        return False


def scritmo_fit(y_tr, s_tr, genes, phase, amp, n_epochs, seed):
    """Official scRitmo, phases fixed to the reference; mesor, amplitude and dispersion learned on the
    training cells by its marginal likelihood. Returns predict(y, s) -> (MAP phase, posterior SD)."""
    import anndata
    import torch
    from scipy import sparse as sp
    import scritmo
    import scritmo.ml as cr
    torch.manual_seed(seed)

    def adata(y):
        ad = anndata.AnnData(sp.csr_matrix(y.astype(np.float32)))
        ad.var_names = list(genes)
        return ad

    a0 = np.log((y_tr.sum(0) + 0.5) / s_tr.sum())
    params = scritmo.Beta(pd.DataFrame(dict(a_0=a0, a_1=amp * np.cos(phase), b_1=amp * np.sin(phase)), index=list(genes)))
    params.get_amp(inplace=True)
    model = cr.Scritmo(fix_phase=True, n_theta=48)
    model.fit(adata(y_tr), params, layer=None, counts=s_tr.astype(np.float32), n_epochs=n_epochs)

    def predict(y, s):
        pred = model.predict(adata(y), layer=None, counts=s.astype(np.float32), n_theta=96)
        return pred.phase.to_numpy(float) % (2 * np.pi), pred.phase_std.to_numpy(float)
    return predict


# ----------------------------------------------------------------------------- one scenario
def run_scenario(data, ref, z, central, portal, scenario, arms, args, use_scritmo):
    zt_of = data.mice.set_index("mouse").zt
    cell_zt = zt_of.loc[data.mouse].to_numpy(float)
    rows = np.arange(len(data.mouse)) if scenario == "balanced" else np.flatnonzero(np.isin(cell_zt, (0, 6)))
    mouse = data.mouse[rows]
    mice = [m for m in data.mice.mouse if m in set(mouse)]
    hours = zt_of.loc[mice].to_numpy(float)
    depth = data.depth[rows].astype(float)
    zz = z[rows]
    exclude = set(HELD_OUT_CLOCK) | set(cells.clock_panel()) | set(central) | set(portal)
    clock_cols = data.gene_index(cells.clock_panel())
    per_mouse, per_cell, calib = [], [], []

    if "slides" in arms:
        x_clock = data.log_normalized(rows, clock_cols)
        pooled = pool(x_clock, mouse, "knn", args.k, args.seed)
    if "scritmo_zhang" in arms and not Path(args.zhang).exists():
        print(f"{args.zhang} missing (run fetch_scritmo.sh); scritmo_zhang skipped", file=sys.stderr, flush=True)
        arms = [a for a in arms if a != "scritmo_zhang"]
    if "scritmo_zhang" in arms and use_scritmo:
        zhang = pd.read_csv(args.zhang, index_col=0)
        zhang.index = zhang.index.str.upper().str.replace("^BMAL1$", "ARNTL", regex=True)

    for held in mice:
        tr_m, te_m = mouse != held, mouse == held
        rng = np.random.default_rng(np.random.SeedSequence([args.seed, sum(map(ord, held)), len(rows)]))
        train_mice = [m for m in mice if m != held]
        train_hours = zt_of.loc[train_mice].to_numpy(float)
        ref_genes = reference_genes(data, ref, rows[tr_m], args.n_ref, exclude)
        ref_cols = data.gene_index(ref_genes)
        y_all = data.counts[rows][:, ref_cols].toarray().astype(float)
        a, b = ref.loc[ref_genes, "a_ln"].to_numpy(float), ref.loc[ref_genes, "b_ln"].to_numpy(float)
        for arm in arms:
            t0 = time.time()
            theta_cells, sd_cells, model = None, None, None
            if arm == "slides":
                cfg = FitConfig(objective="cyclops_uniformity", seed=args.seed, epochs=args.slides_epochs)
                pm, _ = fit(pooled[tr_m], cfg)
                pool_theta = pm.predict(pooled)
                cell_theta = pm.predict(x_clock)
                means = {m: circ_mean(pool_theta[(mouse == m) & np.isfinite(pool_theta)])[0] for m in mice}
                theta_cells = cell_theta[te_m]
                mouse_theta = means[held]
                train_theta = np.array([means[m] for m in train_mice])
            elif arm in ("nb_ref", "nb_ref_zon"):
                model = NBRef(a, b, use_z=(arm == "nb_ref_zon")).fit(y_all[tr_m], depth[tr_m], zz[tr_m], rng)
                p_te = model.posterior(y_all[te_m], depth[te_m], zz[te_m])
                theta_cells, _, sd_cells = summarise_posterior(p_te)
                mouse_theta = circ_mean(theta_cells)[0]
                # training-mouse means for registration (posterior on a subsample of each training mouse)
                train_theta = []
                for m in train_mice:
                    idx = np.flatnonzero(mouse == m)
                    idx = idx if len(idx) <= 600 else rng.choice(idx, 600, replace=False)
                    train_theta.append(circ_mean(summarise_posterior(model.posterior(y_all[idx], depth[idx], zz[idx]))[0])[0])
                train_theta = np.array(train_theta)
            elif arm.startswith("scritmo") and use_scritmo:
                if arm == "scritmo_ref":
                    genes, cols = ref_genes, ref_cols
                    phase, amp = np.arctan2(b, a) % (2 * np.pi), np.hypot(a, b)
                    y = y_all
                else:
                    genes = [g for g in zhang.index if g in set(data.genes)]
                    cols = data.gene_index(genes)
                    phase, amp = zhang.loc[genes, "phase"].to_numpy(float), zhang.loc[genes, "amp"].to_numpy(float)
                    y = data.counts[rows][:, cols].toarray().astype(float)
                tr_idx = np.flatnonzero(tr_m)
                if len(tr_idx) > args.scritmo_max_train:
                    tr_idx = np.sort(rng.choice(tr_idx, args.scritmo_max_train, replace=False))
                predict = scritmo_fit(y[tr_idx], depth[tr_idx], genes, phase, amp, args.scritmo_epochs, args.seed)
                theta_cells, sd_cells = predict(y[te_m], depth[te_m])
                mouse_theta = circ_mean(theta_cells)[0]
                train_theta = []
                for m in train_mice:
                    idx = np.flatnonzero(mouse == m)
                    idx = idx if len(idx) <= 600 else rng.choice(idx, 600, replace=False)
                    train_theta.append(circ_mean(predict(y[idx], depth[idx])[0])[0])
                train_theta = np.array(train_theta)
            else:
                continue
            reference_based = arm != "slides"
            sign, rot = orient(train_theta, train_hours)
            zt = float(zt_of[held])
            pred_reg = to_hours(mouse_theta, sign, rot)
            pred_abs = (mouse_theta * H) % 24 if reference_based else np.nan
            ok = np.isfinite(theta_cells)
            cell_h = to_hours(theta_cells[ok], sign, rot)
            cell_res = wrap_h(cell_h - zt)
            row = dict(scenario=scenario, arm=arm, mouse=held, zt=zt, cells=int(te_m.sum()), genes=len(ref_genes) if arm.startswith("nb") else np.nan,
                       pred_registered=pred_reg, err_registered=abs(wrap_h(pred_reg - zt)),
                       pred_absolute=pred_abs, err_absolute=abs(wrap_h(pred_abs - zt)) if reference_based else np.nan,
                       cell_err_mean=float(np.abs(cell_res).mean()), cell_err_median=float(np.median(np.abs(cell_res))),
                       sigma_data_hours=circ_sd_hours(theta_cells[ok]),
                       rho_depth=float(stats.spearmanr(cell_res, np.log(depth[te_m][ok])).statistic),
                       rho_zonation=float(stats.spearmanr(cell_res, zz[te_m][ok]).statistic),
                       kappa=getattr(model, "kappa", np.nan), seconds=round(time.time() - t0, 1))
            if model is not None:  # simulation: calibration and technical spread at the held-out mouse's depths
                n_sim = min(args.n_sim, int(te_m.sum()))
                pick = rng.choice(np.flatnonzero(te_m), n_sim, replace=False)
                truth = rng.uniform(0, 2 * np.pi, n_sim)
                p_sim = model.posterior(model.simulate(truth, depth[pick], zz[pick], rng), depth[pick], zz[pick])
                cover = credible_cover(p_sim, truth)
                fixed = np.full(n_sim, mouse_theta)
                tech = summarise_posterior(model.posterior(model.simulate(fixed, depth[pick], zz[pick], rng), depth[pick], zz[pick]))[0]
                sim_err = np.abs(wrap_h((summarise_posterior(p_sim)[0] - truth) * H))
                row.update(cover50=cover[0.5], cover90=cover[0.9], sigma_tech_hours=circ_sd_hours(tech),
                           sim_cell_err_mean=float(sim_err.mean()))
                row["sigma_bio_hours"] = float(np.sqrt(max(row["sigma_data_hours"] ** 2 - row["sigma_tech_hours"] ** 2, 0)))
            per_mouse.append(row)
            per_cell.append(pd.DataFrame(dict(scenario=scenario, arm=arm, mouse=held, zt=zt, cell_hour=cell_h,
                                              residual=cell_res, log_depth=np.log(depth[te_m][ok]), zonation=zz[te_m][ok],
                                              posterior_sd_hours=(sd_cells[ok] * H) if sd_cells is not None else np.nan)))
            print(f"{scenario} {arm} {held} ZT{zt:.0f}: mouse {pred_reg:.1f}h (err {row['err_registered']:.2f}), "
                  f"cells {row['cell_err_mean']:.2f}h, {row['seconds']}s", flush=True)
    return pd.DataFrame(per_mouse), pd.concat(per_cell)


# ----------------------------------------------------------------------------- summaries and the stop rule
def bootstrap_diff(d, seed, draws=9999):
    rng = np.random.default_rng(np.random.SeedSequence([seed, 5]))
    boot = np.array([rng.choice(d, len(d)).mean() for _ in range(draws)])
    return float(d.mean()), float(np.quantile(boot, 0.025)), float(np.quantile(boot, 0.975))


def summarise(pm, seed):
    rows, paired = [], []
    for (sc, arm), g in pm.groupby(["scenario", "arm"], sort=False):
        r = dict(scenario=sc, arm=arm, mice=len(g), mouse_mae_registered=g.err_registered.mean(),
                 mouse_mae_absolute=g.err_absolute.mean(), cell_mae=g.cell_err_mean.mean(),
                 cell_median=g.cell_err_median.mean(), median_rho_depth=g.rho_depth.median(),
                 median_rho_zonation=g.rho_zonation.median(), sigma_data_hours=g.sigma_data_hours.median())
        for c in ("cover50", "cover90", "sigma_tech_hours", "sigma_bio_hours", "sim_cell_err_mean", "kappa"):
            if c in g:
                r[c] = g[c].median() if c.startswith("sigma") or c == "kappa" else g[c].mean()
        if sc == "half_cycle":
            col = "pred_absolute" if g.pred_absolute.notna().all() else "pred_registered"
            th = g[col].to_numpy() / H
            m0, _ = circ_mean(th[g.zt.to_numpy() == 0])
            m6, _ = circ_mean(th[g.zt.to_numpy() == 6])
            r.update(gap_zt0_zt6_hours=float(wrap_h((m6 - m0) * H)), R_mouse_predictions=float(abs(np.mean(np.exp(1j * th)))),
                     gap_readout=col)
        rows.append(r)
    for sc, g in pm.groupby("scenario", sort=False):
        if "slides" not in set(g.arm):
            continue
        base = g[g.arm == "slides"].set_index("mouse")
        for arm, ga in g[g.arm != "slides"].groupby("arm", sort=False):
            ga = ga.set_index("mouse").loc[base.index]
            for metric, col in (("mouse_registered", "err_registered"), ("cell_mean", "cell_err_mean")):
                d = (ga[col] - base[col]).dropna().to_numpy()
                if len(d) == 0:
                    continue
                m, lo, hi = bootstrap_diff(d, seed)
                paired.append(dict(scenario=sc, arm=arm, reference="slides", metric=metric, slides=base[col].mean(),
                                   arm_value=ga[col].mean(), mean_difference_hours=m, ci_low=lo, ci_high=hi,
                                   mice_better=int((d < 0).sum()), mice=len(d)))
    return pd.DataFrame(rows), pd.DataFrame(paired)


def decide(summary, paired, primary="nb_ref_zon"):
    """Stop rule fixed in README.md before the first real run. Balanced design unless stated."""
    s = summary.set_index(["scenario", "arm"])
    if ("balanced", primary) not in s.index:
        return pd.DataFrame(), f"primary arm {primary} did not run"
    b = s.loc[("balanced", primary)]
    pc = paired[(paired.scenario == "balanced") & (paired.arm == primary) & (paired.metric == "cell_mean")]
    hc = s.loc[("half_cycle", primary)] if ("half_cycle", primary) in s.index else None
    checks = [
        ("per-mouse error (absolute) <= 1.6 h", b.mouse_mae_absolute <= 1.6, b.mouse_mae_absolute),
        ("per-cell error better than slides, CI excludes 0", bool(len(pc) and pc.ci_high.iloc[0] < 0),
         pc.mean_difference_hours.iloc[0] if len(pc) else np.nan),
        ("90% coverage within 85-95%", 0.85 <= b.cover90 <= 0.95, b.cover90),
        ("|rho| with depth < 0.1", abs(b.median_rho_depth) < 0.1, b.median_rho_depth),
        ("|rho| with zonation < 0.1", abs(b.median_rho_zonation) < 0.1, b.median_rho_zonation),
        ("half-cycle gap 6 +/- 1.5 h", hc is not None and 4.5 <= hc.gap_zt0_zt6_hours <= 7.5,
         hc.gap_zt0_zt6_hours if hc is not None else np.nan),
    ]
    d = pd.DataFrame([dict(check=c, passes=bool(ok), value=v) for c, ok, v in checks])
    hard_stop = (abs(b.median_rho_depth) >= 0.2 or abs(b.median_rho_zonation) >= 0.2 or abs(b.cover90 - 0.9) > 0.10)
    if d.passes.all():
        verdict = "CONTINUE: apply the desynchrony split to a within-study malignant vs normal contrast"
    elif hard_stop:
        verdict = ("STOP: per-cell phase is driven by depth/zonation or miscalibrated; single-cell disruption "
                   "claims cannot be tested with this assay")
    else:
        verdict = "PARTIAL: report which checks failed; no single-cell disruption claim yet"
    return d, verdict


def sha256(path):
    try:
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()
    except OSError:
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=("droin", "synthetic"), default="droin")
    ap.add_argument("--archive", type=Path, default=REPO / "slides_reproduction/data/GSE145197/GSE145197_RAW.tar")
    ap.add_argument("--reference", type=Path, default=TIMED / "atger_rhythmic_reference.tsv")
    ap.add_argument("--zhang", type=Path, default=HERE / "ccg_zhang_context.csv",
                    help="scRitmo's packaged Zhang core-clock table (fetch_scritmo.sh)")
    ap.add_argument("--cap", type=int, default=100000, help="cells per mouse (earlier runs used 500)")
    ap.add_argument("--arms", nargs="*", default=list(ARMS), choices=list(ARMS))
    ap.add_argument("--scenarios", nargs="*", default=["balanced", "half_cycle"], choices=["balanced", "half_cycle"])
    ap.add_argument("--n-ref", type=int, default=100)
    ap.add_argument("--k", type=int, default=50)
    ap.add_argument("--slides-epochs", type=int, default=200)
    ap.add_argument("--n-sim", type=int, default=1000)
    ap.add_argument("--scritmo-epochs", type=int, default=300)
    ap.add_argument("--scritmo-max-train", type=int, default=8000)
    ap.add_argument("--fit-amplitude", action="store_true",
                    help="scan a shared amplitude scale by marginal likelihood (off: on bunched designs it "
                         "trades amplitude for spacing and pushes ZT0 and ZT6 apart)")
    ap.add_argument("--seed", type=int, default=20261203)
    ap.add_argument("--out", type=Path, default=HERE / "results/droin_sc_v1")
    args = ap.parse_args()
    global KAPPAS
    if args.fit_amplitude:
        KAPPAS = (0.5, 0.75, 1.0, 1.25, 1.5)

    data, ref, central, portal = load(args)
    print(f"{data.source}: {len(data.mouse)} cells, {len(data.genes)} genes; zonation markers "
          f"{central} / {portal}", flush=True)
    z = zonation(data, central, portal)
    use_scritmo = any(a.startswith("scritmo") for a in args.arms) and scritmo_available()
    pms, pcs = [], []
    for sc in args.scenarios:
        pm, pc = run_scenario(data, ref, z, central, portal, sc, args.arms, args, use_scritmo)
        pms.append(pm)
        pcs.append(pc)
    pm, pc = pd.concat(pms), pd.concat(pcs)
    summary, paired = summarise(pm, args.seed)
    decision, verdict = decide(summary, paired)
    args.out.mkdir(parents=True, exist_ok=True)
    pm.to_csv(args.out / "per_mouse.tsv", sep="\t", index=False, float_format="%.4g")
    pc.to_csv(args.out / "per_cell.tsv.gz", sep="\t", index=False, float_format="%.4g")
    summary.to_csv(args.out / "summary.tsv", sep="\t", index=False, float_format="%.4g")
    paired.to_csv(args.out / "paired.tsv", sep="\t", index=False, float_format="%.4g")
    decision.to_csv(args.out / "decision.tsv", sep="\t", index=False, float_format="%.4g")
    r = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True)
    code = [HERE / "sc_pilot.py", TIMED / "cells.py", TIMED / "features.py", TIMED / "objectives.py"]
    (args.out / "run_config.json").write_text(json.dumps(dict(
        command=sys.argv, args={k: str(v) for k, v in vars(args).items()},
        git_commit=r.stdout.strip() if r.returncode == 0 else None,
        code_sha256={str(p.relative_to(REPO)): sha256(p) for p in code},
        data_sha256={p.name: sha256(p) for p in (args.archive, args.reference, args.zhang) if Path(p).exists()} if args.source == "droin" else {},
        source=data.source, cells=int(len(data.mouse)), cells_per_mouse=data.mice.to_dict("records"),
        zonation_markers=dict(central=central, portal=portal), scritmo_ran=use_scritmo, verdict=verdict,
        python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__), indent=1))
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(summary.round(2).to_string(index=False))
        print(paired.round(2).to_string(index=False))
        print(decision.to_string(index=False))
    print(f"DECISION: {verdict}")


if __name__ == "__main__":
    main()
