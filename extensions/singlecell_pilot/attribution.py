"""Attribution of the single-cell gain on GSE145197, one factor at a time, and a shuffled-reference null.

Design, arms and stop rule: ``ATTRIBUTION.md`` (fixed before the first real run). Reuses the data
loader, gene selection, count model and scoring of ``sc_pilot.py``; leave one mouse out on the balanced
design (10 mice), everything learned on the training mice only.

Modes
``arms``    every attribution arm, one process      -> per_mouse.tsv, summary.tsv, paired.tsv
``null``    shuffled-reference draws for one task   -> null_<task>.tsv
``decide``  apply the stop rule to what is on disk   -> null_summary.tsv, decision.tsv
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import special  # noqa: E402

import sc_pilot as sp  # noqa: E402  (also puts timed_objectives and slides_reproduction on sys.path)
import cells  # noqa: E402
from clockfree import HELD_OUT_CLOCK  # noqa: E402
from features import pool  # noqa: E402
from objectives import FitConfig, fit  # noqa: E402

GRID, H = sp.GRID, sp.H
ARMS = ("slides", "nb_ref", "nb_clock", "nb_top10", "slides_ref", "nb_pseudobulk", "gauss_pseudobulk",
        "nb_fitamp", "nb_cohortmean", "nb_ref_s2", "nb_ref_s3")
AMP_SCAN = (0.5, 0.75, 1.0, 1.25, 1.5)


# ----------------------------------------------------------------------------- models
class NBArm(sp.NBRef):
    """``sc_pilot.NBRef`` without zonation, with the amplitude scan, EM and cell cap as arguments.
    ``em=False`` keeps the cohort-mean mesor (uniform-phase mean, the EM starting point)."""

    def __init__(self, a, b):
        super().__init__(a, b, use_z=False)

    def fit(self, y, s, rng, kappas=(1.0,), em=True, max_cells=4000, iters=8):
        n, g = y.shape
        sub = rng.choice(n, min(n, max_cells), replace=False)
        y, s = y[sub], s[sub]
        design = np.ones((len(y), 1))
        self.coef = np.zeros((1, g))
        self.coef[0] = np.log((y.sum(0) + 0.5) / s.sum()) - np.log(special.i0(self.amp))
        self.disp = np.full(g, 0.5)
        w = np.full((len(y), len(GRID)), 1 / len(GRID))
        if not em:  # dispersion by moments around the cohort-mean mesor, phases uniform
            emu = np.exp(self._base(s, design)) * (w @ np.exp(self._rhythm(1.0)))
            self.disp = np.clip(((y - emu) ** 2 - emu).sum(0) / (emu ** 2).sum(0), 1e-3, 20.0)
            self.kappa, self.marginal_loglik = 1.0, np.nan
            return self
        for _ in range(iters):
            self._m_step(y, s, design, w, 1.0)
            w, _ = self._weights(y, s, design, 1.0)
        start, best = (self.coef.copy(), self.disp.copy()), None
        for k in kappas:
            self.coef, self.disp = start[0].copy(), start[1].copy()
            wk = w
            for _ in range(3):
                self._m_step(y, s, design, wk, k)
                wk, tot = self._weights(y, s, design, k)
            if best is None or tot > best[0]:
                best = (tot, k, self.coef.copy(), self.disp.copy())
        self.marginal_loglik, self.kappa, self.coef, self.disp = best
        return self

    def post(self, y, s):
        return self.posterior(y, s, np.zeros(len(y)))


class GaussRef:
    """Gaussian on ln(CP10k + 1) with rhythms fixed to the reference (amplitude 1). Mesor and per-gene
    variance by EM over a uniform phase prior; variances shrunk halfway to their median (few samples)."""

    def __init__(self, a, b):
        self.r = np.outer(np.cos(GRID), a) + np.outer(np.sin(GRID), b)  # X x G

    def _ll(self, x):
        d = x[:, None, :] - self.m[None, None, :] - self.r[None]
        return -0.5 * ((d ** 2) / self.var + np.log(self.var)).sum(-1)

    def fit(self, x, iters=11):  # the NB arm's EM budget (8 + 3 steps); longer runs drift on 9 samples
        self.m, self.var = x.mean(0), np.full(x.shape[1], max(np.median(x.var(0)), 1e-2))
        for _ in range(iters):
            ll = self._ll(x)
            w = np.exp(ll - special.logsumexp(ll, axis=1, keepdims=True))
            self.m = (x - w @ self.r).mean(0)
            d2 = (w[:, :, None] * (x[:, None, :] - self.m - self.r[None]) ** 2).sum(1).mean(0)
            v = np.maximum(d2, 1e-3)
            self.var = 0.5 * v + 0.5 * np.median(v)
        self.kappa = 1.0
        return self

    def post(self, x):
        ll = self._ll(x)
        return np.exp(ll - special.logsumexp(ll, axis=1, keepdims=True))


def post_mean(p):
    return np.angle(p @ np.exp(1j * GRID)) % (2 * np.pi)


# ----------------------------------------------------------------------------- data
def load(args):
    data, ref, central, portal = sp.load(args)
    if args.source == "synthetic":  # the synthetic wide reference has no clock genes; add the simulated ones
        import anchored
        ref = pd.concat([ref, anchored.synthetic_reference().set_index("gene")])
    return data, ref, central, portal


def clock_genes(data, ref, train_rows, min_detected=0.01):
    """Clock-panel genes present in the reference, detected in >= 1% of training cells (the loader's
    own threshold; several clock genes are sparse in 10x hepatocytes)."""
    lookup = {g: i for i, g in enumerate(data.genes)}
    det = np.asarray((data.counts[train_rows] > 0).mean(axis=0)).ravel()
    panel = [g for g in cells.clock_panel() if g in ref.index and g in lookup and det[lookup[g]] >= min_detected]
    return sorted(panel, key=lambda g: -ref.loc[g, "partial_r2"])


class Fold:
    """Everything shared by the arms of one held-out mouse."""

    def __init__(self, data, ref, rows, mouse, held, exclude, args):
        self.data, self.ref, self.rows, self.mouse, self.held, self.args = data, ref, rows, mouse, held, args
        self.tr, self.te = mouse != held, mouse == held
        self.genes100 = sp.reference_genes(data, ref, rows[self.tr], args.n_ref, exclude)
        self.y100 = data.counts[rows][:, data.gene_index(self.genes100)].toarray().astype(float)
        self.depth = data.depth[rows].astype(float)

    def rng(self, extra=0):  # same stream as sc_pilot's fold rng when extra == 0
        return np.random.default_rng(np.random.SeedSequence([self.args.seed + extra, sum(map(ord, self.held)), len(self.rows)]))

    def ab(self, genes, phase_override=None):
        a, b = self.ref.loc[genes, "a_ln"].to_numpy(float), self.ref.loc[genes, "b_ln"].to_numpy(float)
        if phase_override is not None:
            amp = np.hypot(a, b)
            ph = np.array([phase_override[g] for g in genes])
            a, b = amp * np.cos(ph), amp * np.sin(ph)
        return a, b


def run_nb_cells(fold, genes, y, rng, mice, a, b, kappas=(1.0,), em=True):
    model = NBArm(a, b).fit(y[fold.tr], fold.depth[fold.tr], rng, kappas=kappas, em=em)
    theta_cells = sp.summarise_posterior(model.post(y[fold.te], fold.depth[fold.te]))[0]
    train_theta = []
    for m in mice:
        if m == fold.held:
            continue
        idx = np.flatnonzero(fold.mouse == m)
        idx = idx if len(idx) <= 600 else rng.choice(idx, 600, replace=False)
        train_theta.append(sp.circ_mean(sp.summarise_posterior(model.post(y[idx], fold.depth[idx]))[0])[0])
    return theta_cells, sp.circ_mean(theta_cells)[0], np.array(train_theta), model.kappa


def pseudobulk(fold, mice, y):
    yb = np.array([y[fold.mouse == m].sum(0) for m in mice])
    sb = np.array([fold.depth[fold.mouse == m].sum() for m in mice])
    return yb, sb


def score(fold, arm, mice, zt_of, theta_cells, mouse_theta, train_theta, reference_based, kappa, n_genes, t0):
    train_hours = zt_of.loc[[m for m in mice if m != fold.held]].to_numpy(float)
    sign, rot = sp.orient(train_theta, train_hours)
    zt = float(zt_of[fold.held])
    pred_reg = sp.to_hours(mouse_theta, sign, rot)
    pred_abs = (mouse_theta * H) % 24 if reference_based else np.nan
    cell_err = np.nan
    if theta_cells is not None:
        ok = np.isfinite(theta_cells)
        cell_err = float(np.abs(sp.wrap_h(sp.to_hours(theta_cells[ok], sign, rot) - zt)).mean())
    return dict(arm=arm, mouse=fold.held, zt=zt, cells=int(fold.te.sum()), genes=n_genes,
                pred_registered=pred_reg, err_registered=abs(sp.wrap_h(pred_reg - zt)),
                pred_absolute=pred_abs, err_absolute=abs(sp.wrap_h(pred_abs - zt)) if reference_based else np.nan,
                cell_err_mean=cell_err, kappa=kappa, orient_sign=sign, seconds=round(time.time() - t0, 1))


def run_arm(arm, fold, mice, zt_of, x_clock_pooled=None, x_clock=None, phase_override=None):
    t0, args, data = time.time(), fold.args, fold.data
    if arm == "slides":
        cfg = FitConfig(objective="cyclops_uniformity", seed=args.seed, epochs=args.slides_epochs)
        pm, _ = fit(x_clock_pooled[fold.tr], cfg)
        pool_theta = pm.predict(x_clock_pooled)
        means = {m: sp.circ_mean(pool_theta[(fold.mouse == m) & np.isfinite(pool_theta)])[0] for m in mice}
        return score(fold, arm, mice, zt_of, pm.predict(x_clock)[fold.te], means[fold.held],
                     np.array([means[m] for m in mice if m != fold.held]), False, np.nan, len(cells.clock_panel()), t0)
    if arm == "slides_ref":
        x = data.log_normalized(fold.rows, data.gene_index(fold.genes100))
        pooled = pool(x, fold.mouse, "knn", args.k, args.seed)
        cfg = FitConfig(objective="cyclops_uniformity", seed=args.seed, epochs=args.slides_epochs)
        pm, _ = fit(pooled[fold.tr], cfg)
        pool_theta = pm.predict(pooled)
        means = {m: sp.circ_mean(pool_theta[(fold.mouse == m) & np.isfinite(pool_theta)])[0] for m in mice}
        return score(fold, arm, mice, zt_of, pm.predict(x)[fold.te], means[fold.held],
                     np.array([means[m] for m in mice if m != fold.held]), False, np.nan, len(fold.genes100), t0)
    if arm in ("nb_ref", "nb_ref_s2", "nb_ref_s3", "nb_fitamp", "nb_cohortmean", "null"):
        extra = {"nb_ref_s2": 1, "nb_ref_s3": 2}.get(arm, 0)
        a, b = fold.ab(fold.genes100, phase_override)
        out = run_nb_cells(fold, fold.genes100, fold.y100, fold.rng(extra), mice, a, b,
                           kappas=AMP_SCAN if arm == "nb_fitamp" else (1.0,), em=arm != "nb_cohortmean")
        return score(fold, arm, mice, zt_of, *out[:3], True, out[3], len(fold.genes100), t0)
    if arm in ("nb_clock", "nb_top10"):
        genes = (clock_genes(data, fold.ref, fold.rows[fold.tr]) if arm == "nb_clock" else fold.genes100[:10])
        y = data.counts[fold.rows][:, data.gene_index(genes)].toarray().astype(float)
        a, b = fold.ab(genes)
        out = run_nb_cells(fold, genes, y, fold.rng(), mice, a, b)
        r = score(fold, arm, mice, zt_of, *out[:3], True, out[3], len(genes), t0)
        r["gene_list"] = ",".join(genes)
        return r
    if arm in ("nb_pseudobulk", "gauss_pseudobulk"):
        yb, sb = pseudobulk(fold, mice, fold.y100)
        held_i = mice.index(fold.held)
        tr_i = [i for i in range(len(mice)) if i != held_i]
        a, b = fold.ab(fold.genes100)
        if arm == "nb_pseudobulk":
            model = NBArm(a, b).fit(yb[tr_i], sb[tr_i], fold.rng())
            th = post_mean(model.post(yb, sb))
        else:
            xb = np.log1p(1e4 * yb / sb[:, None])
            model = GaussRef(a, b).fit(xb[tr_i])
            th = post_mean(model.post(xb))
        return score(fold, arm, mice, zt_of, None, th[held_i], th[tr_i], True, model.kappa, len(fold.genes100), t0)
    raise ValueError(arm)


# ----------------------------------------------------------------------------- modes
def prepare(args):
    data, ref, central, portal = load(args)
    zt_of = data.mice.set_index("mouse").zt
    rows = np.arange(len(data.mouse))
    mouse = data.mouse[rows]
    mice = [m for m in data.mice.mouse if m in set(mouse)]
    exclude = set(HELD_OUT_CLOCK) | set(cells.clock_panel()) | set(central) | set(portal)
    return data, ref, zt_of, rows, mouse, mice, exclude


def mode_arms(args):
    data, ref, zt_of, rows, mouse, mice, exclude = prepare(args)
    x_clock = data.log_normalized(rows, data.gene_index(cells.clock_panel()))
    x_clock_pooled = pool(x_clock, mouse, "knn", args.k, args.seed) if "slides" in args.arms else None
    out = []
    for held in mice:
        fold = Fold(data, ref, rows, mouse, held, exclude, args)
        for arm in args.arms:
            r = run_arm(arm, fold, mice, zt_of, x_clock_pooled, x_clock)
            out.append(r)
            print(f"{arm:16s} {held} ZT{r['zt']:02.0f}: abs {r['err_absolute']:.2f} reg {r['err_registered']:.2f} "
                  f"cells {r['cell_err_mean']:.2f} genes {r['genes']} ({r['seconds']}s)", flush=True)
    pm = pd.DataFrame(out)
    summary, paired = summarise(pm, args.seed)
    args.out.mkdir(parents=True, exist_ok=True)
    pm.to_csv(args.out / "per_mouse.tsv", sep="\t", index=False, float_format="%.4g")
    summary.to_csv(args.out / "summary.tsv", sep="\t", index=False, float_format="%.4g")
    paired.to_csv(args.out / "paired.tsv", sep="\t", index=False, float_format="%.4g")
    write_config(args, data, "run_config_arms.json")
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(summary.round(2).to_string(index=False))
        print(paired.round(2).to_string(index=False))


def mode_null(args):
    task = args.task if args.task is not None else int(os.environ.get("SLURM_ARRAY_TASK_ID", 0))
    data, ref, zt_of, rows, mouse, mice, exclude = prepare(args)
    folds = [Fold(data, ref, rows, mouse, held, exclude, args) for held in mice]
    genes = sorted(set().union(*[f.genes100 for f in folds]))
    out = []
    for draw in range(task * args.draws_per_task, (task + 1) * args.draws_per_task):
        rng = np.random.default_rng(np.random.SeedSequence([args.seed, 777, draw]))
        phase = dict(zip(genes, rng.uniform(0, 2 * np.pi, len(genes))))  # one shuffled reference per draw
        t0 = time.time()
        for fold in folds:
            r = run_arm("null", fold, mice, zt_of, phase_override=phase)
            r["draw"] = draw
            out.append(r)
        d = pd.DataFrame([r for r in out if r["draw"] == draw])
        print(f"draw {draw}: abs {d.err_absolute.mean():.2f} reg {d.err_registered.mean():.2f} "
              f"cells {d.cell_err_mean.mean():.2f} ({time.time() - t0:.0f}s)", flush=True)
    args.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(out).to_csv(args.out / f"null_{task:02d}.tsv", sep="\t", index=False, float_format="%.4g")
    write_config(args, data, f"run_config_null_{task:02d}.json")


def summarise(pm, seed):
    rows, paired = [], []
    for arm, g in pm.groupby("arm", sort=False):
        th = (g.pred_absolute if g.pred_absolute.notna().all() else g.pred_registered).to_numpy() / H
        zt = g.zt.to_numpy()
        gap = np.nan
        if (zt == 0).any() and (zt == 6).any():
            gap = float(sp.wrap_h((sp.circ_mean(th[zt == 6])[0] - sp.circ_mean(th[zt == 0])[0]) * H))
        rows.append(dict(arm=arm, mice=len(g), genes_median=g.genes.median(), mouse_mae_absolute=g.err_absolute.mean(),
                         mouse_mae_registered=g.err_registered.mean(), cell_mae=g.cell_err_mean.mean(),
                         gap_zt6_minus_zt0=gap, kappa_median=g.kappa.median(), seconds_total=g.seconds.sum()))
    for refarm in ("nb_ref", "slides"):
        if refarm not in set(pm.arm):
            continue
        base = pm[pm.arm == refarm].set_index("mouse")
        for arm, ga in pm[pm.arm != refarm].groupby("arm", sort=False):
            ga = ga.set_index("mouse").loc[base.index]
            for metric in ("err_absolute", "err_registered", "cell_err_mean"):
                d = (ga[metric] - base[metric]).dropna().to_numpy()
                if len(d) == 0:
                    continue
                m, lo, hi = sp.bootstrap_diff(d, seed)
                paired.append(dict(reference=refarm, arm=arm, metric=metric, reference_value=base[metric].mean(),
                                   arm_value=ga[metric].mean(), mean_difference_hours=m, ci_low=lo, ci_high=hi,
                                   mice_better=int((d < 0).sum()), mice=len(d),
                                   factor_matters=bool((lo > 0 or hi < 0) and abs(m) >= 0.25)))
    return pd.DataFrame(rows), pd.DataFrame(paired)


def mode_decide(args):
    pm = pd.read_csv(args.out / "per_mouse.tsv", sep="\t")
    files = sorted(args.out.glob("null_[0-9]*.tsv"))
    null = pd.concat([pd.read_csv(f, sep="\t") for f in files]) if files else pd.DataFrame()
    obs = pm[pm.arm == "nb_ref"]
    checks = []
    if len(null):
        per_draw = null.groupby("draw").agg(err_absolute=("err_absolute", "mean"), err_registered=("err_registered", "mean"),
                                            cell_err_mean=("cell_err_mean", "mean")).reset_index()
        per_draw.to_csv(args.out / "null_draws.tsv", sep="\t", index=False, float_format="%.4g")
        ns = []
        for metric in ("err_absolute", "err_registered", "cell_err_mean"):
            o = obs[metric].mean()
            v = per_draw[metric].to_numpy()
            p = (1 + (v <= o).sum()) / (1 + len(v))
            ns.append(dict(metric=metric, observed=o, null_median=np.median(v), null_q05=np.quantile(v, 0.05),
                           null_q95=np.quantile(v, 0.95), null_min=v.min(), draws=len(v), p_empirical=p))
        ns = pd.DataFrame(ns).set_index("metric")
        ns.reset_index().to_csv(args.out / "null_summary.tsv", sep="\t", index=False, float_format="%.4g")
        for metric in ("err_absolute", "err_registered"):
            r = ns.loc[metric]
            checks.append((f"N1 null median {metric} > 4 h", r.null_median > 4, r.null_median))
            checks.append((f"N1 observed nb_ref {metric} below null 5th pct (p <= 0.05)",
                           r.observed < r.null_q05 and r.p_empirical <= 0.05, r.p_empirical))
        n_draws = int(ns.draws.iloc[0])
    else:
        checks.append(("N1 null draws present", False, 0))
        n_draws = 0
    paired = pd.read_csv(args.out / "paired.tsv", sep="\t")
    pc = paired[(paired.reference == "slides") & (paired.arm == "nb_ref") & (paired.metric == "cell_err_mean")]
    checks.append(("N2 nb_ref per-mouse absolute <= 1.6 h (no clock genes)", obs.err_absolute.mean() <= 1.6,
                   obs.err_absolute.mean()))
    checks.append(("N2 nb_ref per-cell better than slides, CI < 0", bool(len(pc) and pc.ci_high.iloc[0] < 0),
                   pc.mean_difference_hours.iloc[0] if len(pc) else np.nan))
    d = pd.DataFrame([dict(check=c, passes=bool(ok), value=v) for c, ok, v in checks])
    if n_draws < 100:
        verdict = f"INCOMPLETE: {n_draws} of 100 null draws on disk"
    elif d.passes.all():
        verdict = "CONTINUE: the gain needs the reference phases and no clock genes; update the consolidated report"
    else:
        verdict = "STOP: " + "; ".join(d.check[~d.passes])
    d.to_csv(args.out / "decision.tsv", sep="\t", index=False, float_format="%.4g")
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        if len(null):
            print(ns.round(3).to_string())
        print(d.to_string(index=False))
    print(f"DECISION: {verdict}")


def write_config(args, data, name):
    r = subprocess.run(["git", "-C", str(sp.REPO), "rev-parse", "HEAD"], capture_output=True, text=True)
    code = [HERE / "attribution.py", HERE / "sc_pilot.py", sp.TIMED / "cells.py", sp.TIMED / "features.py",
            sp.TIMED / "objectives.py"]
    (args.out / name).write_text(json.dumps(dict(
        command=sys.argv, args={k: str(v) for k, v in vars(args).items()},
        git_commit=r.stdout.strip() if r.returncode == 0 else None,
        code_sha256={str(p.relative_to(sp.REPO)): sp.sha256(p) for p in code},
        data_sha256={p.name: sp.sha256(p) for p in (args.archive, args.reference)} if args.source == "droin" else {},
        source=data.source, cells=int(len(data.mouse)), python=platform.python_version(),
        numpy=np.__version__, pandas=pd.__version__), indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", choices=("arms", "null", "decide"), required=True)
    ap.add_argument("--source", choices=("droin", "synthetic"), default="droin")
    ap.add_argument("--archive", type=Path, default=sp.REPO / "slides_reproduction/data/GSE145197/GSE145197_RAW.tar")
    ap.add_argument("--reference", type=Path, default=sp.TIMED / "atger_rhythmic_reference.tsv")
    ap.add_argument("--cap", type=int, default=100000)
    ap.add_argument("--arms", nargs="*", default=list(ARMS), choices=list(ARMS))
    ap.add_argument("--n-ref", type=int, default=100)
    ap.add_argument("--k", type=int, default=50)
    ap.add_argument("--slides-epochs", type=int, default=200)
    ap.add_argument("--task", type=int, default=None, help="null task index (default: SLURM_ARRAY_TASK_ID)")
    ap.add_argument("--draws-per-task", type=int, default=10)
    ap.add_argument("--seed", type=int, default=20261203)
    ap.add_argument("--out", type=Path, default=HERE / "results/droin_attr_v1")
    args = ap.parse_args()
    {"arms": mode_arms, "null": mode_null, "decide": mode_decide}[args.mode](args)


if __name__ == "__main__":
    main()
