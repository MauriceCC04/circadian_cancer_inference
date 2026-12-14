"""One sample per person: the tumour-like setting. Design and stop rule: SINGLE.md.

Each person contributes one blood draw, picked at random, and no method may remove a person's own mean.
Expression is centred on the training people's mean (cross-validation) or, for the transfer study, on that
study's own cohort mean (as a tumour cohort would be centred on itself). Every arm then sees one sample
per person in training and in testing. 20 random draws of one sample per person; a person's error is
averaged over draws, then over people.

python extensions/blood_benchmark/single.py --source synthetic --out /tmp/bb_single
python extensions/blood_benchmark/single.py --source geo --out extensions/blood_benchmark/results/single_v1
"""
from __future__ import annotations

import argparse
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import methods as M  # noqa: E402
import run_blood as R  # noqa: E402

ARMS = ("clock_pca", "slides", "cyclops", "frozen_ref", "seed_only", "hybrid", "hybrid_noshrink",
        "hybrid_pcaseed", "hybrid_datadriven")
OPTIONAL = ("penn",)
STOCHASTIC = {"slides", "cyclops", "penn"}
COMPARATORS = ("cyclops", "slides")  # stop rule S1


# ----------------------------------------------------------------------------- data
def one_per_person(study: M.Study, rng) -> M.Study:
    idx = np.array([rng.choice(np.flatnonzero(study.subject == p)) for p in sorted(set(study.subject))])
    mask = np.zeros(len(study.subject), bool)
    mask[idx] = True
    return study.subset(mask)


def align_cohort(te: M.Study, tr: M.Study) -> M.Study:
    """Transfer study: centre on its own cohort mean, then put it on the training mean (no person means)."""
    x = te.x - te.x.mean(axis=0) + tr.x.mean(axis=0)
    return M.Study(te.name, x, te.subject, te.hour, te.condition, te.meta)


# ----------------------------------------------------------------------------- mesor-free primitives
def fixed_phases(xc, a, b, kappa=1.0):
    """Phase per sample given fixed cosines, data already centred; each sample on its own."""
    r = kappa * (np.outer(np.cos(M.GRID), a) + np.outer(np.sin(M.GRID), b))
    score = 2 * np.asarray(xc, float) @ r.T - (r ** 2).sum(1)[None, :]
    idx = score.argmax(1)
    sse = float(((xc - r[idx]) ** 2).sum())
    return M.GRID[idx], sse


def fit_kappa(xc, a, b, grid=np.round(np.arange(0.25, 2.01, 0.25), 2)):
    return min((fixed_phases(xc, a, b, k)[1], k) for k in grid)[1]


def cosinor(xc, theta):
    d = np.column_stack([np.cos(theta), np.sin(theta)])
    coef, *_ = np.linalg.lstsq(d, xc, rcond=None)
    resid = xc - d @ coef
    r2 = 1 - (resid ** 2).sum(0) / np.maximum((xc ** 2).sum(0), 1e-12)
    return coef[0], coef[1], r2


def _centred(tr, te, genes):
    mu = tr.x[genes].mean(axis=0)
    return (tr.x[genes] - mu).to_numpy(float), (te.x[genes] - mu).to_numpy(float)


# ----------------------------------------------------------------------------- arms
def clock_pca(tr, te, cfg):
    genes = M._clock_cols(tr.x.columns, sorted(M.HELD_OUT_CLOCK))
    xtr, xte = _centred(tr, te, genes)
    sd = xtr.std(0)
    sd[sd == 0] = 1
    _, _, vt = np.linalg.svd(xtr / sd, full_matrices=False)
    ang = lambda z: np.arctan2(*((z / sd) @ vt[:2].T)[:, ::-1].T) % (2 * np.pi)  # noqa: E731
    return ang(xtr), ang(xte), dict(genes=len(genes))


def frozen(tr, te, ref, genes):
    a, b = ref.a[genes].to_numpy(), ref.b[genes].to_numpy()
    xtr, xte = _centred(tr, te, genes)
    kappa = fit_kappa(xtr, a, b)
    return fixed_phases(xtr, a, b, kappa)[0], fixed_phases(xte, a, b, kappa)[0], dict(genes=len(genes), kappa=kappa)


def frozen_ref(tr, te, cfg, ref):
    genes = [g for g in ref.top(cfg.n_genes, exclude=M.HELD_OUT_CLOCK) if g in set(tr.x.columns)]
    return frozen(tr, te, ref, genes)


def seed_only(tr, te, cfg, ref):
    return frozen(tr, te, ref, M.seed_genes(tr, ref))


def hybrid(tr, te, cfg, ref, *, seed="reference", shrink=None):
    """The blood_v1 hybrid with every person-mean step replaced by the training cohort mean."""
    shrink = cfg.shrink if shrink is None else shrink
    mean = tr.x.mean(axis=0)
    expressed = tr.x.columns[mean >= mean.quantile(cfg.min_mean_quantile)]
    candidates = [g for g in expressed if g not in M.HELD_OUT_CLOCK]
    xc, _ = _centred(tr, tr, candidates)
    theta = (seed_only(tr, tr, cfg, ref) if seed == "reference" else clock_pca(tr, tr, cfg))[0]
    trace = []
    for _ in range(cfg.iterations):
        a, b, r2 = cosinor(xc, theta)
        top = np.argsort(-r2)[:cfg.n_genes]
        genes = [candidates[i] for i in top]
        a, b = a[top], b[top]
        if shrink > 0:
            ra, rb = ref.a.reindex(genes).to_numpy(), ref.b.reindex(genes).to_numpy()
            has = np.isfinite(ra) & np.isfinite(rb)
            a = np.where(has, (a + shrink * np.nan_to_num(ra)) / (1 + shrink), a)
            b = np.where(has, (b + shrink * np.nan_to_num(rb)) / (1 + shrink), b)
        new = fixed_phases(xc[:, top], a, b)[0]
        trace.append(float(np.mean(np.abs(np.angle(np.exp(1j * (new - theta)))))) * M.H)
        theta = new
    _, xte = _centred(tr, te, genes)
    return theta, fixed_phases(xte, a, b)[0], dict(genes=len(genes), gene_list=genes, step_change_hours=trace)


def run_arm(arm, tr, te, cfg, ref):
    if arm == "clock_pca":
        return clock_pca(tr, te, cfg)
    if arm == "slides":  # trained on one sample per person; scaling from training samples only
        return M.slides(tr, te, cfg)
    if arm == "cyclops":  # published-style CYCLOPS never used person means
        return M.cyclops(tr, te, cfg, ref)
    if arm == "penn":
        return M.penn(tr, te, cfg)
    if arm == "frozen_ref":
        return frozen_ref(tr, te, cfg, ref)
    if arm == "seed_only":
        return seed_only(tr, te, cfg, ref)
    if arm == "hybrid":
        return hybrid(tr, te, cfg, ref)
    if arm == "hybrid_noshrink":
        return hybrid(tr, te, cfg, ref, shrink=0.0)
    if arm == "hybrid_pcaseed":
        return hybrid(tr, te, cfg, ref, seed="pca")
    if arm == "hybrid_datadriven":
        return hybrid(tr, te, cfg, ref, seed="pca", shrink=0.0)
    raise ValueError(arm)


# ----------------------------------------------------------------------------- evaluation
def draws(dev, transfer, n, seed):
    for d in range(n):
        rng = np.random.default_rng(np.random.SeedSequence([seed, 4242, d]))
        yield d, one_per_person(dev, rng), (one_per_person(transfer, rng) if transfer is not None else None)


def evaluate(arms, dev, transfer, ref, cfg, args):
    rows, fits = [], []
    folds = R.folds_by_person(dev.subject, args.folds, args.seed)  # same people in each fold across draws
    for d, dv, tx in draws(dev, transfer, args.draws, args.seed):
        for arm in arms:
            c = M.Config(**{**vars(cfg), "seed": d + 1 if arm in STOCHASTIC else cfg.seed})
            for fi, held in enumerate(folds):
                m = np.isin(dv.subject, list(held))
                tr, te = dv.subset(~m), dv.subset(m)
                t0 = time.time()
                th_tr, th_te, diag = run_arm(arm, tr, te, c, ref)
                rows.append(R.score(arm, f"cv{fi}", tr, te, th_tr, th_te, diag, time.time() - t0, d).assign(draw=d))
                if arm == "hybrid":
                    fits.append((d, tr, te, th_tr, th_te))
            if tx is not None:
                txa = align_cohort(tx, dv)
                t0 = time.time()
                th_tr, th_te, diag = run_arm(arm, dv, txa, c, ref)
                rows.append(R.score(arm, "transfer", dv, txa, th_tr, th_te, diag, time.time() - t0, d).assign(draw=d))
        done = pd.concat(rows)
        cur = done[(done.draw == d) & done.split.str.startswith("cv")].groupby("arm").err.mean()
        print(f"draw {d}: " + ", ".join(f"{a} {cur[a]:.2f}" for a in arms), flush=True)
    return pd.concat(rows), fits


def nulls(fits, dev, ref, cfg, args):
    """S2: training draw times permuted before calibration (fitted phases kept), over all draws and folds.
    Information: shuffled-reference phases, everything refitted, on the first 5 draws."""
    out = []
    for p in range(args.permutations):
        rng = np.random.default_rng(np.random.SeedSequence([args.seed, 778, p]))
        errs = []
        for d, tr, te, th_tr, th_te in fits:
            sign, rot = M.calibrate(th_tr, rng.permutation(tr.hour))
            errs.append(pd.DataFrame(dict(subject=te.subject, err=np.abs(M.wrap_h(M.to_hours(th_te, sign, rot) - te.hour)))))
        out.append(dict(kind="time_permutation", draw=p, cv_error=pd.concat(errs).groupby("subject").err.mean().mean()))
    folds = R.folds_by_person(dev.subject, args.folds, args.seed)
    for s in range(args.null_draws):
        r = R.shuffled_reference(ref, np.random.default_rng(np.random.SeedSequence([args.seed, 777, s])))
        errs = []
        for d, dv, _ in draws(dev, None, min(args.draws, 5), args.seed):
            for held in folds:
                m = np.isin(dv.subject, list(held))
                tr, te = dv.subset(~m), dv.subset(m)
                th_tr, th_te, _ = hybrid(tr, te, cfg, r)
                errs.append(R.score("hybrid_shuffled_ref", "cv", tr, te, th_tr, th_te, {}, 0, s))
        e = pd.concat(errs).groupby("subject").err.mean().mean()
        out.append(dict(kind="shuffled_reference", draw=s, cv_error=e))
        print(f"shuffled-reference draw {s}: {e:.2f} h", flush=True)
    return pd.DataFrame(out)


def summarise(per_sample, seed):
    per_person = (per_sample.assign(cv=per_sample.split.str.startswith("cv"))
                  .groupby(["arm", "cv", "subject"]).err.mean().reset_index())
    per_draw = (per_sample.assign(cv=per_sample.split.str.startswith("cv"))
                .groupby(["arm", "cv", "draw"]).err.mean().reset_index())
    rows = []
    for (arm, cv), g in per_person.groupby(["arm", "cv"]):
        dd = per_draw[(per_draw.arm == arm) & (per_draw.cv == cv)].err
        rows.append(dict(arm=arm, split="cv" if cv else "transfer", people=g.subject.nunique(),
                         error_hours=g.err.mean(), draw_min=dd.min(), draw_max=dd.max(), draws=len(dd)))
    paired = []
    for cv in (True, False):
        p = per_person[per_person.cv == cv].pivot(index="subject", columns="arm", values="err")
        if "hybrid" not in p:
            continue
        for arm in p.columns.drop("hybrid"):
            d = (p["hybrid"] - p[arm]).dropna().to_numpy()
            m, lo, hi = R.person_bootstrap(d, seed)
            paired.append(dict(split="cv" if cv else "transfer", reference=arm, hybrid=p["hybrid"].mean(),
                               reference_error=p[arm].mean(), difference_hours=m, ci_low=lo, ci_high=hi,
                               people_better=int((d < 0).sum()), people=len(d)))
    return pd.DataFrame(rows), pd.DataFrame(paired)


def decide(summary, paired, null, margin=0.5):
    s = summary.set_index(["arm", "split"])
    pc = paired.set_index(["split", "reference"])
    checks = []
    for ref in COMPARATORS:
        if ("cv", ref) in pc.index:
            r = pc.loc[("cv", ref)]
            checks.append((f"S1 hybrid beats {ref} by >= {margin} h, CI < 0",
                           r.difference_hours <= -margin and r.ci_high < 0, r.difference_hours))
        else:
            checks.append((f"S1 {ref} ran", False, np.nan))
    obs = s.loc[("hybrid", "cv")].error_hours
    tp = null[null.kind == "time_permutation"] if len(null) else null
    p = (1 + (tp.cv_error <= obs).sum()) / (1 + len(tp)) if len(tp) else np.nan
    checks.append(("S2 hybrid beats the time-permutation null, p <= 0.05", bool(p <= 0.05), p))
    if ("hybrid", "transfer") in s.index:
        tx = s.loc[("hybrid", "transfer")].error_hours
        checks.append((f"S3 transfer error <= CV error + {margin} h", tx <= obs + margin, tx - obs))
    else:
        checks.append(("S3 transfer ran", False, np.nan))
    d = pd.DataFrame([dict(check=c, passes=bool(ok), value=v) for c, ok, v in checks])
    info = []
    sr = null[null.kind == "shuffled_reference"] if len(null) else null
    if len(sr):
        info.append(f"shuffled reference ({len(sr)} draws, first 5 data draws): median {sr.cv_error.median():.2f} h, "
                    f"range {sr.cv_error.min():.2f}-{sr.cv_error.max():.2f}; hybrid {obs:.2f} h")
    for ref in ("clock_pca", "frozen_ref", "seed_only", "hybrid_noshrink", "hybrid_pcaseed", "hybrid_datadriven", "penn"):
        if ("cv", ref) in pc.index:
            r = pc.loc[("cv", ref)]
            info.append(f"{ref}: hybrid - {ref} = {r.difference_hours:+.2f} h [{r.ci_low:+.2f}, {r.ci_high:+.2f}]")
    verdict = ("SUPPORTED: the hybrid beats CYCLOPS with one sample per person; next, an independent "
               "one-sample-per-person timed human set" if d.passes.all()
               else "STOP: " + "; ".join(d.check[~d.passes]))
    return d, verdict, info


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=("synthetic", "geo"), default="geo")
    ap.add_argument("--data", type=Path, default=HERE.parents[1] / "slides_reproduction/data/blood")
    ap.add_argument("--arms", nargs="*", default=list(ARMS))
    ap.add_argument("--draws", type=int, default=20)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--null-draws", type=int, default=20)
    ap.add_argument("--permutations", type=int, default=999)
    ap.add_argument("--cyclops-epochs", type=int, default=300)
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    if args.source == "synthetic":
        st = M.synthetic()
        dev, transfer, refstudy, data_files = st["dev"], st["transfer"], st["reference"], []
    else:
        import loaders
        dev, transfer, refstudy, data_files = loaders.pilot(args.data)
    ref = M.Reference.fit(refstudy)
    cfg = M.Config(cyclops_epochs=args.cyclops_epochs)
    per_sample, fits = evaluate(args.arms, dev, transfer, ref, cfg, args)
    null = nulls(fits, dev, ref, cfg, args)
    summary, paired = summarise(per_sample, args.seed)
    decision, verdict, info = decide(summary, paired, null)
    per_sample.to_csv(args.out / "per_sample.tsv.gz", sep="\t", index=False)
    summary.to_csv(args.out / "summary.tsv", sep="\t", index=False)
    paired.to_csv(args.out / "paired.tsv", sep="\t", index=False)
    null.to_csv(args.out / "null.tsv", sep="\t", index=False)
    decision.to_csv(args.out / "decision.tsv", sep="\t", index=False)
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=HERE, capture_output=True, text=True).stdout.strip()
    except OSError:
        commit = None
    code = [HERE / f for f in ("single.py", "run_blood.py", "methods.py", "loaders.py")]
    json.dump(dict(command=sys.argv, git_commit=commit, args={k: str(v) for k, v in vars(args).items()},
                   config=vars(cfg), python=platform.python_version(), seconds=round(time.time() - t0, 1),
                   code_sha256={p.name: R.sha256(p) for p in code},
                   data_sha256={Path(p).name: R.sha256(p) for p in data_files},
                   samples=dict(dev=int(len(dev.subject)), transfer=int(len(transfer.subject)) if transfer is not None else 0,
                                dev_people=int(len(set(dev.subject))),
                                transfer_people=int(len(set(transfer.subject))) if transfer is not None else 0),
                   verdict=verdict, info=info), open(args.out / "run_config.json", "w"), indent=2)
    print(summary.round(3).to_string(index=False))
    print(paired.round(3).to_string(index=False))
    print(decision.to_string(index=False))
    print("\n".join(info))
    print("VERDICT:", verdict)


if __name__ == "__main__":
    main()
