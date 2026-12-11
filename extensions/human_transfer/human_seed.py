"""Clock-seeded discovery (``timed_objectives/donorscreen.py``, arm ``clock_seed``) on timed human tissue.

On GSE145197 mouse liver, seeding the rough order with the slides' clock panel, screening 100
non-clock genes PENN-style (cosine fit to that order) and reading held-out mice from those genes
alone gave 1.8 h against 3.1 h for the slides' pipeline (``results/droin_clockseed_v1``). That was
10 mice at 4 times. This runs the same training function, unchanged, on independent human series
with recorded biopsy times and more subjects (``human_data.py``): epidermis and dermis (20 men x 4
times) and skeletal muscle (10 men x 6 times). Each biopsy plays the role of a donor pseudobulk.

Per tissue, leave one subject out. Inside each fold, on the training subjects only:

``clock_panel``         PCA phase of the clock panel, cosine model of the panel genes, read held-out
                        samples from the panel (``donorscreen`` arm of the same name).
``clock_seed``          PCA phase of the clock panel seeds the order; the 100 best-fitting NON-clock
                        genes (all ``HELD_OUT_CLOCK`` names removed before screening) are kept, and
                        held-out samples are read from those alone.
``clock_seed_iterate``  as ``clock_seed``, re-reading and rescreening until phases settle.
``slides``              baseline: the frozen slides objective (``cyclops_uniformity``, lambda 0.1,
                        T 2, lr 0.003, 3 restarts) on the standardised clock panel. Epochs are raised
                        from 200 to 2,000 because a fold has only 60-80 samples (200 epochs would be
                        200 gradient steps). Seed 20261203.

Each arm runs on ``raw`` log expression and on ``centred`` expression (every gene centred within
subject, held-out subject included). Centring removes person-level baselines but uses the fact that a
subject's samples span the day; it is not available for a single biopsy such as a TCGA sample, so
``raw`` is the arm that speaks to breast.

Scoring as in ``donorscreen``: rotation and reflection are learned from the training subjects'
biopsy times only; held-out samples are scored by absolute circular error in hours. The null
permutes biopsy times within every subject and repeats the registration. Paired comparison with the
slides baseline: per-subject mean error difference, bootstrap 95% CI over subjects. Independent
check of the learned genes: the share that are rhythmic (fixed-effects cosinor partial R^2 >= 0.3)
in a different tissue's timed series with different people (muscle for skin, epidermis for muscle),
against the same share among all candidates.
"""
from __future__ import annotations

import argparse
import json
import platform
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TIMED = HERE.parent / "timed_objectives"
for p in (str(HERE), str(TIMED), str(HERE.parents[1] / "slides_reproduction")):
    if p not in sys.path:
        sys.path.insert(0, p)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import human_data  # noqa: E402
import human_transfer  # noqa: E402
from cells import clock_panel  # noqa: E402
from clockfree import HELD_OUT_CLOCK, read_lsq  # noqa: E402
from donorscreen import ARMS, DEFAULTS, train_fold  # noqa: E402
from objectives import FitConfig, fit  # noqa: E402

SEED_ARMS = ("clock_panel", "clock_seed", "clock_seed_iterate")
INPUTS = ("raw", "centred")
CHECK_TISSUE = dict(epidermis="muscle", dermis="muscle", muscle="epidermis")


def centre_within(x, subject):
    out = x.copy()
    for s in np.unique(subject):
        out[subject == s] -= out[subject == s].mean(axis=0)
    return out


def orient(theta_tr, hours_tr):
    """Sign and rotation mapping training phases onto training biopsy times (``benchmark.register``)."""
    truth = np.exp(1j * hours_tr * np.pi / 12)
    pos, neg = truth @ np.exp(-1j * theta_tr), truth @ np.exp(1j * theta_tr)
    return (1, np.angle(pos)) if abs(pos) >= abs(neg) else (-1, np.angle(neg))


def to_hours(theta, sign, rot):
    return ((rot + sign * theta) * 12 / np.pi) % 24


def circ_err(pred_h, hours):
    return np.abs((pred_h - hours + 12) % 24 - 12)


def run_tissue(t: human_data.Timed, inp, arms, seed, slides_epochs, min_expression_quantile):
    genes = np.asarray(t.x.columns)
    x_all = t.x.to_numpy(float)
    means = x_all.mean(axis=0)
    expressed = means >= np.quantile(means, min_expression_quantile)
    if inp == "centred":
        x_all = centre_within(x_all, t.subject)
    is_clock = np.isin(genes, list(HELD_OUT_CLOCK))
    cand = np.flatnonzero(expressed & ~is_clock)
    panel = np.flatnonzero(np.isin(genes, clock_panel()) & expressed)
    subjects = sorted(set(t.subject))
    folds, selected = [], []
    for arm in arms:
        for held in subjects:
            tr, te = t.subject != held, t.subject == held
            x_tr = x_all[tr]
            if arm == "slides":
                cfg = FitConfig(objective="cyclops_uniformity", seed=seed, epochs=slides_epochs)
                model, _ = fit(x_tr[:, panel], cfg)
                theta_tr, theta_te = model.predict(x_tr[:, panel]), model.predict(x_all[te][:, panel])
                cols, iters = panel, 0
            else:
                cfg = {**DEFAULTS, **ARMS[arm]}
                rng = np.random.default_rng(np.random.SeedSequence([seed, 47, sum(map(ord, arm + held))]))
                dummy = (np.ones(len(x_tr)), None, None, None)  # donor statistics unused for these arms
                cols, lvl, a, b, theta_tr, diag = train_fold(x_tr, dummy, cand, panel, cfg, rng)
                theta_te = read_lsq(x_all[te][:, cols], lvl, a, b)
                iters = diag["iterations"]
                selected += [dict(tissue=t.tissue, input=inp, arm=arm, held_out=held, rank=r, gene=g,
                                  amplitude=float(np.hypot(aa, bb)))
                             for r, (g, aa, bb) in enumerate(zip(genes[cols], a, b))]
            folds.append(dict(arm=arm, held=held, tr=tr, te=te, theta_tr=theta_tr, theta_te=theta_te,
                              n_genes=len(cols), iterations=iters,
                              clock_in_readout=int(np.isin(genes[cols], list(HELD_OUT_CLOCK)).sum())))
    return folds, selected, genes[cand]


def score(t, folds, permutations, seed):
    rng = np.random.default_rng(np.random.SeedSequence([seed, 92]))
    draws = [t.hour]
    for _ in range(permutations):
        h = t.hour.copy()
        for s in np.unique(t.subject):
            idx = np.flatnonzero(t.subject == s)
            h[idx] = rng.permutation(h[idx])
        draws.append(h)
    per_sample, summary = [], []
    for arm in dict.fromkeys(f["arm"] for f in folds):
        fa = [f for f in folds if f["arm"] == arm]
        maes = []
        for d, hours in enumerate(draws):
            errs = []
            for f in fa:
                sign, rot = orient(f["theta_tr"], hours[f["tr"]])
                pred = to_hours(f["theta_te"], sign, rot)
                errs.append(circ_err(pred, hours[f["te"]]))
                if d == 0:
                    per_sample.append(pd.DataFrame(dict(arm=arm, subject=f["held"], sample=t.x.index[f["te"]],
                                                        hour=hours[f["te"]], inferred_hour=pred,
                                                        abs_error_hours=errs[-1])))
            maes.append(np.concatenate(errs).mean())
        maes = np.array(maes)
        summary.append(dict(arm=arm, subjects=len(fa), mae_hours=float(maes[0]),
                            null_median_mae_hours=float(np.median(maes[1:])) if permutations else np.nan,
                            permutation_p=float((1 + np.sum(maes[1:] <= maes[0])) / (1 + permutations)) if permutations else np.nan,
                            median_n_genes=float(np.median([f["n_genes"] for f in fa])),
                            max_clock_genes_in_readout=int(max(f["clock_in_readout"] for f in fa)),
                            median_iterations=float(np.median([f["iterations"] for f in fa]))))
    return pd.DataFrame(summary), pd.concat(per_sample)


def paired_vs_slides(per_sample, seed, draws=9999):
    per_subject = per_sample.groupby(["arm", "subject"]).abs_error_hours.mean().unstack(0)
    if "slides" not in per_subject:
        return pd.DataFrame()
    rng = np.random.default_rng(np.random.SeedSequence([seed, 5]))
    rows = []
    for arm in per_subject.columns.drop("slides"):
        d = (per_subject[arm] - per_subject["slides"]).dropna().to_numpy()
        boot = np.array([rng.choice(d, len(d)).mean() for _ in range(draws)])
        rows.append(dict(arm=arm, slides_mae_hours=float(per_subject["slides"].mean()), arm_mae_hours=float(per_subject[arm].mean()),
                         mean_difference_hours=float(d.mean()), ci_low=float(np.quantile(boot, 0.025)),
                         ci_high=float(np.quantile(boot, 0.975)), subjects_better=int(np.sum(d < 0)), subjects=len(d)))
    return pd.DataFrame(rows)


def enrichment(selected, candidates, check: human_data.Timed, min_r2=0.3):
    genes = [g for g in check.x.columns]
    ref = human_transfer.harmonic_reference(check, genes)
    rhythmic = set(ref.index[ref.partial_r2 >= min_r2])
    known = set(genes)
    cand = [g for g in candidates if g in known]
    rows = []
    for arm, g in selected.groupby("arm"):
        sel = [x for x in g.gene.unique() if x in known]
        per_fold = g.groupby("held_out").gene.apply(set)
        rows.append(dict(arm=arm, check_tissue=check.tissue, distinct_selected=g.gene.nunique(),
                         selected_in_check=len(sel), share_selected_rhythmic_in_check=float(np.mean([x in rhythmic for x in sel])) if sel else np.nan,
                         share_candidates_rhythmic_in_check=float(np.mean([x in rhythmic for x in cand])) if cand else np.nan,
                         genes_in_every_fold=len(set.intersection(*per_fold))))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=("geo", "synthetic"), default="geo")
    ap.add_argument("--data", type=Path, default=human_data.DATA)
    ap.add_argument("--skip", nargs="*", default=[], choices=("epidermis", "dermis", "muscle"))
    ap.add_argument("--arms", nargs="*", default=list(SEED_ARMS) + ["slides"])
    ap.add_argument("--inputs", nargs="*", default=list(INPUTS))
    ap.add_argument("--slides-epochs", type=int, default=2000)
    ap.add_argument("--min-expression-quantile", type=float, default=0.25)
    ap.add_argument("--permutations", type=int, default=999)
    ap.add_argument("--seed", type=int, default=20261203)
    ap.add_argument("--out", type=Path, default=HERE / "results/human_seed_v1")
    args = ap.parse_args()
    sets = human_data.synthetic() if args.source == "synthetic" else human_data.load_all(args.data, args.skip)
    for s in args.skip:
        sets.pop(s, None)
    summaries, per, paired, sel_all, enrich = [], [], [], [], []
    for tissue, t in sets.items():
        for inp in args.inputs:
            folds, selected, candidates = run_tissue(t, inp, args.arms, args.seed, args.slides_epochs,
                                                     args.min_expression_quantile)
            s, p = score(t, folds, args.permutations, args.seed)
            key = dict(tissue=tissue, input=inp)
            summaries.append(s.assign(**key))
            per.append(p.assign(**key))
            paired.append(paired_vs_slides(p, args.seed).assign(**key))
            selected = pd.DataFrame(selected)
            sel_all.append(selected)
            check = CHECK_TISSUE.get(tissue)
            if not selected.empty and check in sets:
                enrich.append(enrichment(selected, candidates, sets[check]).assign(**key))
            print(s.assign(**key).round(2).to_string(index=False), flush=True)
    args.out.mkdir(parents=True, exist_ok=True)
    lead = ["tissue", "input"]
    for name, frames in dict(summary=summaries, per_sample=per, vs_slides=paired, enrichment=enrich).items():
        if frames:
            df = pd.concat(frames)
            df[lead + [c for c in df if c not in lead]].to_csv(args.out / f"{name}.tsv", sep="\t", index=False, float_format="%.4g")
    if sel_all:
        pd.concat(sel_all).to_csv(args.out / "selected_genes.tsv.gz", sep="\t", index=False, float_format="%.4g")
    (args.out / "run_config.json").write_text(json.dumps(dict(
        command=sys.argv, args={k: str(v) for k, v in vars(args).items()},
        datasets=[t.summary() for t in sets.values()], load_warnings=human_data.LOAD_WARNINGS,
        donorscreen_defaults=DEFAULTS, donorscreen_arms={a: ARMS[a] for a in args.arms if a in ARMS},
        python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__), indent=1))
    with pd.option_context("display.width", 200):
        for name in ("vs_slides", "enrichment"):
            f = args.out / f"{name}.tsv"
            if f.exists():
                print(pd.read_csv(f, sep="\t").round(2).to_string(index=False))


if __name__ == "__main__":
    main()
