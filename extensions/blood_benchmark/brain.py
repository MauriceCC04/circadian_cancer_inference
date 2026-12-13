"""Many people, one timed sample each: human prefrontal cortex with recorded time of death (GSE71620).
Design and stop rule: BRAIN.md.

Each donor gives one sample per brain area, so every sample is a separate person, as with tumours.
Donors are split into 5 folds, and held-out donors are scored by absolute clock-time error (hours) of
the time of death. Training sets are subsampled to 20, 40, 80 donors or all training donors, which gives
a learning curve. No step uses a person's own mean; genes are centred on the training donors' mean.

python extensions/blood_benchmark/brain.py --source synthetic --out /tmp/brain_syn
python extensions/blood_benchmark/brain.py --check
python extensions/blood_benchmark/brain.py --source geo --region BA11 --out extensions/blood_benchmark/results/brain_v1_BA11
"""
from __future__ import annotations

import argparse
import json
import platform
import re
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
import single as S  # noqa: E402

DATA = HERE.parents[1] / "slides_reproduction/data/brain"
ARMS = ("supervised_ref", "hybrid_datadriven", "cyclops_seed", "cyclops_supgenes", "clock_pca")
OPTIONAL = ("penn",)
STOCHASTIC = {"cyclops_seed", "cyclops_supgenes", "penn"}
SIZES = (20, 40, 80, 0)  # 0 = all training donors of the fold


# ----------------------------------------------------------------------------- data
def _find(chars, *patterns):
    for k in chars:
        if any(re.search(p, k) for p in patterns):
            return k
    return None


def load_gse71620(data=DATA, region="BA11"):
    """One sample per donor for the chosen area. Time of death is the published zeitgeber-style hour
    (about -6 to 17.4), taken mod 24. Samples without a time of death are dropped and listed."""
    import loaders as L
    platforms = sorted(Path(data).glob("GPL*_family.soft.gz"))
    if len(platforms) != 1:
        raise ValueError(f"expected exactly one GPL*_family.soft.gz in {data}, found {[p.name for p in platforms]}")
    titles, chars, x, note = L.expression(data / "GSE71620_series_matrix.txt.gz", platforms[0])
    note["platform_file"] = platforms[0].name
    keys = sorted({k for c in chars.values() for k in c})
    tod_key = _find(keys, r"\btod\b", r"time of death", r"death.*time", r"zt")
    region_key = _find(keys, r"region", r"brain area", r"tissue", r"brodmann")
    if tod_key is None or region_key is None:
        raise ValueError(f"cannot find time-of-death / region keys among {keys}")
    rows = []
    for gsm in x.index:
        c = chars[gsm]
        v = c.get(tod_key, "")
        try:
            tod = float(v) % 24
        except ValueError:
            tod = np.nan
        rows.append(dict(gsm=gsm, region=c.get(region_key, ""), tod=tod, title=titles[gsm]))
    meta = pd.DataFrame(rows).set_index("gsm")
    in_region = meta.region.str.contains(region, case=False) | meta.title.str.contains(region, case=False)
    timed = np.isfinite(meta.tod.to_numpy(float))
    keep = in_region.to_numpy() & timed
    note = dict(note, tod_key=tod_key, region_key=region_key, region=region,
                region_samples=int(in_region.sum()), untimed_dropped=int((in_region.to_numpy() & ~timed).sum()))
    meta, xr = meta.loc[keep], x.loc[keep]
    subject = np.array([f"donor_{g}" for g in meta.index])  # one sample per donor within a region
    return M.Study(f"GSE71620_{region}", xr, subject, meta.tod.to_numpy(float), np.array(["control"] * len(meta)), note)


def synthetic(seed=11, n=146, n_genes=800, n_rhythmic=120, noise=0.45, person_sd=0.35, tod_sd=1.0):
    """One sample per person, many people, a noisy answer key (recorded time vs internal time)."""
    rng = np.random.default_rng(seed)
    genes = [f"G{i:04d}" for i in range(n_genes)]
    clock = sorted(M.HELD_OUT_CLOCK)[:16]
    genes[:len(clock)] = clock
    peak = rng.uniform(0, 24, n_genes)
    amp = np.where(np.arange(n_genes) < n_rhythmic, rng.uniform(0.1, 0.5, n_genes), 0.0)
    base = rng.normal(6, 1.5, n_genes)
    internal = rng.uniform(0, 24, n)
    recorded = (internal + rng.normal(0, tod_sd, n)) % 24
    x = (base + rng.normal(0, person_sd, (n, n_genes)) + amp * np.cos(2 * np.pi * (internal[:, None] - peak) / 24)
         + rng.normal(0, noise, (n, n_genes)))
    return M.Study("synthetic_brain", pd.DataFrame(x, columns=genes), np.array([f"p{i:03d}" for i in range(n)]),
                   recorded, np.array(["control"] * n), dict(note="synthetic"))


# ----------------------------------------------------------------------------- arms
def supervised_cosines(tr, genes_all, n_genes):
    """Training donors' recorded times -> per-gene cosine; keep the n most rhythmic (partial R^2)."""
    xc, _ = S._centred(tr, tr, genes_all)
    a, b, r2 = S.cosinor(xc, tr.hour / M.H)
    top = np.argsort(-r2)[:n_genes]
    return [genes_all[i] for i in top], a[top], b[top]


def _expressed(tr, cfg):
    mean = tr.x.mean(axis=0)
    return list(tr.x.columns[mean >= mean.quantile(cfg.min_mean_quantile)])


def supervised_ref(tr, te, cfg):
    genes, a, b = supervised_cosines(tr, _expressed(tr, cfg), cfg.n_genes)
    xtr, xte = S._centred(tr, te, genes)
    kappa = S.fit_kappa(xtr, a, b)
    return S.fixed_phases(xtr, a, b, kappa)[0], S.fixed_phases(xte, a, b, kappa)[0], dict(genes=len(genes), kappa=kappa)


def run_arm(arm, tr, te, cfg):
    if arm == "supervised_ref":
        return supervised_ref(tr, te, cfg)
    if arm == "hybrid_datadriven":  # no times: clock-gene PCA seed, data-driven screen and cosine refit
        return S.hybrid(tr, te, cfg, None, seed="pca", shrink=0.0)
    if arm == "cyclops_seed":  # CYCLOPS on the clock-gene seed list, no times
        return M.cyclops(tr, te, cfg, None, genes=M._clock_cols(tr.x.columns, sorted(M.HELD_OUT_CLOCK)))
    if arm == "cyclops_supgenes":  # CYCLOPS on the 200 genes chosen with training times (isolates the model)
        return M.cyclops(tr, te, cfg, None, genes=supervised_cosines(tr, _expressed(tr, cfg), cfg.n_cyclers)[0])
    if arm == "clock_pca":
        return S.clock_pca(tr, te, cfg)
    if arm == "penn":
        return M.penn(tr, te, cfg)
    raise ValueError(arm)


# ----------------------------------------------------------------------------- evaluation
def evaluate(arms, st, cfg, args):
    rows = []
    folds = R.folds_by_person(st.subject, args.folds, args.seed)
    for size in args.sizes:
        reps = 1 if size == 0 else args.reps
        for rep in range(reps):
            for fi, held in enumerate(folds):
                te_mask = np.isin(st.subject, list(held))
                tr_all, te = st.subset(~te_mask), st.subset(te_mask)
                if size and size < len(tr_all.subject):
                    rng = np.random.default_rng(np.random.SeedSequence([args.seed, 91, size, rep, fi]))
                    pick = np.zeros(len(tr_all.subject), bool)
                    pick[rng.choice(len(pick), size, replace=False)] = True
                    tr = tr_all.subset(pick)
                else:
                    tr = tr_all
                for arm in arms:
                    seeds = args.seeds if (arm in STOCHASTIC and size == 0) else [rep + 1]
                    for s in seeds:
                        c = M.Config(**{**vars(cfg), "seed": s})
                        t0 = time.time()
                        th_tr, th_te, diag = run_arm(arm, tr, te, c)
                        rows.append(R.score(arm, f"cv{fi}", tr, te, th_tr, th_te, diag, time.time() - t0, s)
                                    .assign(size=size or len(tr.subject), size_label=size or "all", rep=rep))
        done = pd.concat(rows)
        cur = done[done.size_label == (size or "all")].groupby("arm").err.mean()
        print(f"training size {size or 'all'}: " + ", ".join(f"{a} {cur[a]:.2f}" for a in arms), flush=True)
    return pd.concat(rows)


def time_permutation(st, cfg, args, arm):
    """Null for the full-size arm: training times permuted, then everything that uses times is refitted
    (for supervised_ref the gene choice and cosines; for every arm the calibration)."""
    folds = R.folds_by_person(st.subject, args.folds, args.seed)
    out = []
    for p in range(args.permutations):
        rng = np.random.default_rng(np.random.SeedSequence([args.seed, 778, p]))
        errs = []
        for held in folds:
            m = np.isin(st.subject, list(held))
            tr, te = st.subset(~m), st.subset(m)
            trp = M.Study(tr.name, tr.x, tr.subject, rng.permutation(tr.hour), tr.condition, tr.meta)
            th_tr, th_te, _ = run_arm(arm, trp, te, cfg)
            errs.append(R.score(arm, "cv", trp, te, th_tr, th_te, {}, 0, p))
        out.append(dict(arm=arm, draw=p, cv_error=pd.concat(errs).err.mean()))
    return pd.DataFrame(out)


def summarise(per_sample, seed, candidate="supervised_ref"):
    per_person = per_sample.groupby(["arm", "size_label", "subject"]).err.mean().reset_index()
    summary = (per_sample.groupby(["arm", "size_label"]).agg(train_donors=("size", "median"))
               .join(per_person.groupby(["arm", "size_label"]).agg(error_hours=("err", "mean"), donors=("subject", "nunique")))
               .reset_index())
    paired = []
    for size, g in per_person.groupby("size_label"):
        p = g.pivot(index="subject", columns="arm", values="err")
        for ref_arm in p.columns.drop(candidate, errors="ignore"):
            if candidate not in p:
                continue
            d = (p[candidate] - p[ref_arm]).dropna().to_numpy()
            m, lo, hi = R.person_bootstrap(d, seed)
            paired.append(dict(size_label=size, reference=ref_arm, candidate=p[candidate].mean(),
                               reference_error=p[ref_arm].mean(), difference_hours=m, ci_low=lo, ci_high=hi,
                               donors_better=int((d < 0).sum()), donors=len(d)))
    return summary, pd.DataFrame(paired)


def decide(summary, paired, null, margin=0.5, candidate="supervised_ref"):
    pc = paired[paired.size_label.astype(str) == "all"].set_index("reference")
    s = summary[summary.size_label.astype(str) == "all"].set_index("arm")
    checks = []
    for ref in ("cyclops_seed", "cyclops_supgenes", "clock_pca"):
        if ref in pc.index:
            r = pc.loc[ref]
            checks.append((f"B1 {candidate} beats {ref} by >= {margin} h, CI < 0",
                           r.difference_hours <= -margin and r.ci_high < 0, r.difference_hours))
        else:
            checks.append((f"B1 {ref} ran", False, np.nan))
    obs = s.loc[candidate].error_hours
    nl = null[null.arm == candidate]
    p = (1 + (nl.cv_error <= obs).sum()) / (1 + len(nl)) if len(nl) else np.nan
    checks.append((f"B2 {candidate} beats the time-permutation null, p <= 0.01", bool(p <= 0.01), p))
    checks.append((f"B3 {candidate} error <= 4.0 h", obs <= 4.0, obs))
    d = pd.DataFrame([dict(check=c, passes=bool(ok), value=v) for c, ok, v in checks])
    info = []
    curve = summary.pivot(index="size_label", columns="arm", values="error_hours")
    info.append("learning curve (error h by training donors):\n" + curve.round(2).to_string())
    if "hybrid_datadriven" in pc.index:
        r = pc.loc["hybrid_datadriven"]
        info.append(f"D1 data-driven screen at full size: {candidate} - hybrid_datadriven = {r.difference_hours:+.2f} h "
                    f"[{r.ci_low:+.2f}, {r.ci_high:+.2f}]; the screen 'catches up' if this CI includes values > -0.5")
    verdict = ("SUPPORTED: supervised reference rhythms beat CYCLOPS and clock PCA with one sample per person"
               if d.passes.all() else "STOP: " + "; ".join(d.check[~d.passes]))
    return d, verdict, info


def check(data=DATA):
    import loaders as L
    titles, table = L.hd.read_series_matrix(data / "GSE71620_series_matrix.txt.gz")
    chars = {g: L.characteristics(g) for g in titles}
    keys = sorted({k for c in chars.values() for k in c})
    print(f"{len(titles)} samples; table {None if table is None else table.shape}")
    for k in keys:
        vals = [c[k] for c in chars.values() if k in c]
        print(f"  {k!r}: n={len(vals)}, distinct={len(set(vals))}, e.g. {vals[:3]}")
    for region in ("BA11", "BA47"):
        st = load_gse71620(data, region)
        print(f"\n{region}: {st.x.shape[0]} donors x {st.x.shape[1]} genes; note {st.meta}")
        print("  hours (rounded) counts:", pd.Series(np.round(st.hour).astype(int) % 24).value_counts().sort_index().to_dict())
        print("  clock genes present:", [g for g in sorted(M.HELD_OUT_CLOCK) if g in st.x.columns])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=("synthetic", "geo"), default="geo")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--data", type=Path, default=DATA)
    ap.add_argument("--region", default="BA11")
    ap.add_argument("--arms", nargs="*", default=list(ARMS))
    ap.add_argument("--sizes", nargs="*", type=int, default=list(SIZES))
    ap.add_argument("--reps", type=int, default=5)
    ap.add_argument("--seeds", nargs="*", type=int, default=[1, 2, 3])
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--permutations", type=int, default=199)
    ap.add_argument("--cyclops-epochs", type=int, default=300)
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    if args.check:
        return check(args.data)
    args.out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    st = synthetic() if args.source == "synthetic" else load_gse71620(args.data, args.region)
    cfg = M.Config(cyclops_epochs=args.cyclops_epochs)
    per_sample = evaluate(args.arms, st, cfg, args)
    null = time_permutation(st, cfg, args, "supervised_ref")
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
    files = ([args.data / "GSE71620_series_matrix.txt.gz"] + sorted(args.data.glob("GPL*_family.soft.gz"))
             if args.source == "geo" else [])
    json.dump(dict(command=sys.argv, git_commit=commit, args={k: str(v) for k, v in vars(args).items()},
                   config=vars(cfg), python=platform.python_version(), seconds=round(time.time() - t0, 1),
                   code_sha256={p.name: R.sha256(p) for p in (HERE / "brain.py", HERE / "single.py", HERE / "methods.py")},
                   data_sha256={p.name: R.sha256(p) for p in files}, donors=int(len(st.subject)),
                   note={k: str(v) for k, v in st.meta.items()}, verdict=verdict, info=info),
              open(args.out / "run_config.json", "w"), indent=2)
    print(summary.round(3).to_string(index=False))
    print(paired.round(3).to_string(index=False))
    print(decision.to_string(index=False))
    print("\n".join(info))
    print("VERDICT:", verdict)


if __name__ == "__main__":
    main()
