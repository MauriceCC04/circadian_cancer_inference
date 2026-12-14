"""Blood benchmark runner: held-out people within the development study (5 folds by person), transfer
to a second study, and the shuffled-seed null for the hybrid. Design and stop rule: README.md.

python extensions/blood_benchmark/run_blood.py --source synthetic --out /tmp/bb_syn
python extensions/blood_benchmark/run_blood.py --source geo --out extensions/blood_benchmark/results/blood_v1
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
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import methods as M  # noqa: E402

CORE = ("clock_pca", "slides", "cyclops", "frozen_ref", "seed_only", "hybrid", "hybrid_1iter", "hybrid_noshrink",
        "hybrid_pcaseed", "hybrid_datadriven", "cyclops_hybrid_genes", "cyclops_centred")
OPTIONAL = ("penn", "chiral")


def folds_by_person(subject, k, seed):
    people = np.array(sorted(set(subject)))
    rng = np.random.default_rng(np.random.SeedSequence([seed, 31]))
    order = rng.permutation(people)
    return [set(order[i::k]) for i in range(k)]


def run_arm(arm, tr, te, cfg, ref, args, cache):
    if arm == "clock_pca":
        return M.clock_pca(tr, te, cfg)
    if arm == "slides":
        return M.slides(tr, te, cfg)
    if arm == "cyclops":
        return M.cyclops(tr, te, cfg, ref)
    if arm == "frozen_ref":
        return M.frozen_ref(tr, te, cfg, ref)
    if arm == "seed_only":
        return M.seed_only(tr, te, cfg, ref)
    if arm == "hybrid":
        out = M.hybrid(tr, te, cfg, ref)
        cache["hybrid_genes"] = out[2]["gene_list"]
        return out
    if arm == "hybrid_1iter":
        return M.hybrid(tr, te, cfg, ref, iterations=1)
    if arm == "hybrid_noshrink":
        return M.hybrid(tr, te, cfg, ref, shrink=0.0)
    if arm == "hybrid_pcaseed":
        return M.hybrid(tr, te, cfg, ref, seed="pca")
    if arm == "hybrid_datadriven":  # no external timing at all: clock-PCA seed, no shrinkage
        return M.hybrid(tr, te, cfg, ref, seed="pca", shrink=0.0)
    if arm == "cyclops_hybrid_genes":
        genes = cache.get("hybrid_genes") or M.hybrid(tr, te, cfg, ref)[2]["gene_list"]
        return M.cyclops(tr, te, cfg, ref, genes=genes)
    if arm == "cyclops_centred":
        return M.cyclops_centred(tr, te, cfg, ref)
    if arm == "penn":
        return M.penn(tr, te, cfg)
    if arm == "chiral":
        return M.chiral(tr, te, cfg, args.chiral_r, args.rscript)
    raise ValueError(arm)


def score(arm, split, tr, te, th_tr, th_te, diag, seconds, seed):
    ok = np.isfinite(th_tr)
    sign, rot = M.calibrate(th_tr[ok], tr.hour[ok])
    pred = M.to_hours(th_te, sign, rot)
    err = np.abs(M.wrap_h(pred - te.hour))
    return pd.DataFrame(dict(arm=arm, split=split, seed=seed, subject=te.subject, hour=te.hour, pred=pred,
                             err=err, sign=sign, genes=diag.get("genes"), seconds=seconds))


def evaluate(arms, dev, transfer, ref, cfg, args, seeds):
    rows = []
    folds = folds_by_person(dev.subject, args.folds, args.seed)
    for arm in arms:
        for s in (seeds if arm in M_STOCHASTIC else seeds[:1]):
            c = M.Config(**{**vars(cfg), "seed": s})
            for fi, held in enumerate(folds):
                cache = {}
                te_mask = np.isin(dev.subject, list(held))
                tr, te = dev.subset(~te_mask), dev.subset(te_mask)
                t0 = time.time()
                th_tr, th_te, diag = run_arm(arm, tr, te, c, ref, args, cache)
                rows.append(score(arm, f"cv{fi}", tr, te, th_tr, th_te, diag, time.time() - t0, s))
            if transfer is not None:
                t0 = time.time()
                th_tr, th_te, diag = run_arm(arm, dev, transfer, c, ref, args, {})
                rows.append(score(arm, "transfer", dev, transfer, th_tr, th_te, diag, time.time() - t0, s))
            d = pd.concat([r for r in rows if r.arm.iloc[0] == arm and r.seed.iloc[0] == s])
            cv = d[d.split.str.startswith("cv")]
            per = cv.groupby("subject").err.mean()
            tx = d[d.split == "transfer"].groupby("subject").err.mean()
            print(f"{arm:22s} seed {s}: CV {per.mean():.2f} h ({len(per)} people)"
                  + (f", transfer {tx.mean():.2f} h ({len(tx)} people)" if len(tx) else ""), flush=True)
    return pd.concat(rows)


M_STOCHASTIC = {"slides", "cyclops", "cyclops_hybrid_genes", "cyclops_centred", "penn", "chiral"}


def shuffled_reference(ref, rng):
    amp = np.hypot(ref.a, ref.b)
    ph = rng.uniform(0, 2 * np.pi, len(amp))
    return M.Reference(pd.Series(amp * np.cos(ph), ref.a.index), pd.Series(amp * np.sin(ph), ref.a.index), ref.r2,
                       ref.source + " (phases shuffled)")


def null_draws(dev, ref, cfg, args, per_sample):
    """H2: time-permutation null. The hybrid's fitted phases are kept; the training times used for the
    calibration are permuted across training samples, so the held-out error reflects chance alignment.
    Also (information, not a stop check) the shuffled-reference null: every reference gene keeps its
    amplitude but gets a random phase, and seed, screen, shrinkage and fit are all rerun."""
    folds = folds_by_person(dev.subject, args.folds, args.seed)
    perm = []
    fits = []
    for held in folds:
        te_mask = np.isin(dev.subject, list(held))
        tr, te = dev.subset(~te_mask), dev.subset(te_mask)
        th_tr, th_te, _ = M.hybrid(tr, te, cfg, ref)
        fits.append((tr, te, th_tr, th_te))
    for d in range(args.permutations):
        rng = np.random.default_rng(np.random.SeedSequence([args.seed, 778, d]))
        errs = []
        for tr, te, th_tr, th_te in fits:
            sign, rot = M.calibrate(th_tr, rng.permutation(tr.hour))
            errs.append(pd.DataFrame(dict(subject=te.subject, err=np.abs(M.wrap_h(M.to_hours(th_te, sign, rot) - te.hour)))))
        perm.append(dict(kind="time_permutation", draw=d, cv_error=pd.concat(errs).groupby("subject").err.mean().mean()))
    for d in range(args.null_draws):
        rng = np.random.default_rng(np.random.SeedSequence([args.seed, 777, d]))
        r = shuffled_reference(ref, rng)
        errs = []
        for held in folds:
            te_mask = np.isin(dev.subject, list(held))
            tr, te = dev.subset(~te_mask), dev.subset(te_mask)
            th_tr, th_te, _ = M.hybrid(tr, te, cfg, r)
            errs.append(score("hybrid_shuffled_ref", "cv", tr, te, th_tr, th_te, {}, 0, d))
        e = pd.concat(errs).groupby("subject").err.mean().mean()
        perm.append(dict(kind="shuffled_reference", draw=d, cv_error=e))
        print(f"shuffled-reference draw {d}: {e:.2f} h", flush=True)
    return pd.DataFrame(perm)


def person_bootstrap(diff, seed, draws=9999):
    rng = np.random.default_rng(np.random.SeedSequence([seed, 5]))
    boot = np.array([rng.choice(diff, len(diff)).mean() for _ in range(draws)])
    return float(diff.mean()), float(np.quantile(boot, 0.025)), float(np.quantile(boot, 0.975))


def summarise(per_sample, seed):
    first = per_sample.groupby("arm").seed.transform("min") == per_sample.seed
    per_person = (per_sample.assign(cv=per_sample.split.str.startswith("cv"))
                  .groupby(["arm", "seed", "cv", "subject"]).err.mean().reset_index())
    rows = []
    for (arm, cv), g in per_person.groupby(["arm", "cv"]):
        by_seed = g.groupby("seed").err.mean()
        rows.append(dict(arm=arm, split="cv" if cv else "transfer", people=g.subject.nunique(),
                         error_hours=by_seed.iloc[0], seed_min=by_seed.min(), seed_max=by_seed.max(),
                         seeds=len(by_seed)))
    summary = pd.DataFrame(rows)
    paired = []
    prim = per_person[per_person.seed == per_person.groupby("arm").seed.transform("min")]
    for cv in (True, False):
        p = prim[prim.cv == cv].pivot(index="subject", columns="arm", values="err")
        if "hybrid" not in p:
            continue
        for arm in p.columns:
            if arm == "hybrid":
                continue
            d = (p["hybrid"] - p[arm]).dropna().to_numpy()
            if len(d) < 3:
                continue
            m, lo, hi = person_bootstrap(d, seed)
            paired.append(dict(split="cv" if cv else "transfer", reference=arm, hybrid=p["hybrid"].mean(),
                               reference_error=p[arm].mean(), difference_hours=m, ci_low=lo, ci_high=hi,
                               people_better=int((d < 0).sum()), people=len(d)))
    del first
    return summary, pd.DataFrame(paired)


def decide(summary, paired, null, margin=0.5):
    s = summary.set_index(["arm", "split"])
    pc = paired.set_index(["split", "reference"])
    checks = []
    for ref in ("cyclops", "cyclops_centred", "slides"):
        if ("cv", ref) in pc.index:
            r = pc.loc[("cv", ref)]
            checks.append((f"H1 hybrid beats {ref} by >= {margin} h, CI < 0", r.difference_hours <= -margin and r.ci_high < 0,
                           r.difference_hours))
        else:
            checks.append((f"H1 {ref} ran", False, np.nan))
    obs = s.loc[("hybrid", "cv")].error_hours
    tp = null[null.kind == "time_permutation"] if len(null) else null
    if len(tp):
        p = (1 + (tp.cv_error <= obs).sum()) / (1 + len(tp))
        checks.append(("H2 hybrid beats the time-permutation null, p <= 0.05", p <= 0.05, p))
    else:
        checks.append(("H2 permutations present", False, np.nan))
    if ("hybrid", "transfer") in s.index:
        tx = s.loc[("hybrid", "transfer")].error_hours
        checks.append((f"H4 transfer error <= CV error + {margin} h", tx <= obs + margin, tx - obs))
    else:
        checks.append(("H4 transfer ran", False, np.nan))
    d = pd.DataFrame([dict(check=c, passes=bool(ok), value=v) for c, ok, v in checks])
    info = []
    sr = null[null.kind == "shuffled_reference"] if len(null) else null
    if len(sr):
        info.append(f"shuffled reference ({len(sr)} draws): median {sr.cv_error.median():.2f} h, range "
                    f"{sr.cv_error.min():.2f}-{sr.cv_error.max():.2f}; hybrid {obs:.2f} h")
    for ref in ("frozen_ref", "seed_only", "hybrid_1iter", "hybrid_noshrink", "hybrid_pcaseed", "hybrid_datadriven",
                "cyclops_hybrid_genes",
                "penn", "chiral", "clock_pca"):
        if ("cv", ref) in pc.index:
            r = pc.loc[("cv", ref)]
            info.append(f"{ref}: hybrid - {ref} = {r.difference_hours:+.2f} h [{r.ci_low:+.2f}, {r.ci_high:+.2f}]")
    verdict = ("CONTINUE to the full benchmark (GSE56931 reversed roles, GSE113883, perturbed arms)" if d.passes.all()
               else "STOP: " + "; ".join(d.check[~d.passes]))
    return d, verdict, info


def sha256(path):
    try:
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()
    except OSError:
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=("synthetic", "geo"), default="geo")
    ap.add_argument("--data", type=Path, default=HERE.parents[1] / "slides_reproduction/data/blood")
    ap.add_argument("--arms", nargs="*", default=list(CORE))
    ap.add_argument("--seeds", nargs="*", type=int, default=[1, 2, 3])
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--null-draws", type=int, default=20, help="shuffled-reference draws (information)")
    ap.add_argument("--permutations", type=int, default=999, help="time permutations (H2)")
    ap.add_argument("--chiral-r", type=Path, default=HERE.parents[1] / "slides_reproduction/data/human_timed/CHIRAL.R")
    ap.add_argument("--rscript", default="Rscript")
    ap.add_argument("--cyclops-epochs", type=int, default=300)
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    cfg = M.Config(cyclops_epochs=args.cyclops_epochs)
    if args.source == "synthetic":
        st = M.synthetic()
        dev, transfer, refstudy = st["dev"], st["transfer"], st["reference"]
        data_files = []
    else:
        import loaders
        dev, transfer, refstudy, data_files = loaders.pilot(args.data)
    ref = M.Reference.fit(refstudy, cfg.min_mean_quantile)
    print(f"dev {dev.name}: {dev.subject.size} samples, {len(set(dev.subject))} people; transfer "
          f"{transfer.name}: {len(set(transfer.subject))} people; reference {ref.source}; genes {dev.x.shape[1]}", flush=True)
    per_sample = evaluate(args.arms, dev, transfer, ref, cfg, args, args.seeds)
    null = null_draws(dev, ref, cfg, args, per_sample)
    summary, paired = summarise(per_sample, args.seed)
    decision, verdict, info = decide(summary, paired, null)
    args.out.mkdir(parents=True, exist_ok=True)
    per_sample.to_csv(args.out / "per_sample.tsv.gz", sep="\t", index=False, float_format="%.4g")
    summary.to_csv(args.out / "summary.tsv", sep="\t", index=False, float_format="%.4g")
    paired.to_csv(args.out / "paired.tsv", sep="\t", index=False, float_format="%.4g")
    null.to_csv(args.out / "null.tsv", sep="\t", index=False, float_format="%.4g")
    decision.to_csv(args.out / "decision.tsv", sep="\t", index=False, float_format="%.4g")
    r = subprocess.run(["git", "-C", str(HERE), "rev-parse", "HEAD"], capture_output=True, text=True)
    code = [HERE / f for f in ("run_blood.py", "methods.py", "loaders.py")]
    (args.out / "run_config.json").write_text(json.dumps(dict(
        command=sys.argv, args={k: str(v) for k, v in vars(args).items()}, config=vars(cfg),
        git_commit=r.stdout.strip() if r.returncode == 0 else None,
        code_sha256={p.name: sha256(p) for p in code}, data_sha256={Path(p).name: sha256(p) for p in data_files},
        dev=dev.name, transfer=transfer.name, reference=ref.source, verdict=verdict, info=info,
        python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__), indent=1))
    with pd.option_context("display.width", 220, "display.max_columns", 20):
        print(summary.round(2).to_string(index=False))
        print(paired.round(2).to_string(index=False))
        print(decision.to_string(index=False))
    print("\n".join(info))
    print(f"DECISION: {verdict}")


if __name__ == "__main__":
    main()
