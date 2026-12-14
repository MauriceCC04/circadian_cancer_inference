"""Does reference anchoring transfer across human tissues? Pilot on timed human biopsies.

In mouse liver (``extensions/timed_objectives``) only a timed reference recovered collection time:
fix each gene's 24 h rhythm from an independent timed series, estimate only gene levels and each
sample's phase, and read phase in clock hours with no labels, rotation or reflection. For breast
there is no timed human breast series, so a breast analysis would have to borrow the rhythms of
other tissues. This script measures what that borrowing costs, on human tissues whose biopsy times
are known (see ``human_data.py``):

``within``       reference from the target tissue itself, leave one subject out (best case).
``cross``        reference from one other tissue.
``leave_tissue`` reference pooled from the two other tissues (the situation breast is in).
``pooled``       reference pooled from all three, leave one subject out (common reference).

For a design whose reference shares people with the target (epidermis and dermis are the same 20
men), the target subject is removed from every reference tissue in its fold.

Reference fit, per gene: within-subject centred log expression on within-subject centred
cos/sin of clock time (a fixed-effects cosinor). ``partial_r2`` is the share of within-subject
variance it explains. Multi-tissue references average the per-tissue cosine/sine coefficients.

Panels: ``clock`` (clock genes with reference partial R^2 >= --min-r2, threshold fixed before any
run) and ``top30``/``top100`` (most rhythmic shared genes; for pooled references, ranked by the
smallest partial R^2 across source tissues among genes whose peaks agree within 3 h).

Estimators (from ``timed_objectives/anchored.py``, unchanged): ``projection`` and ``anchored``.
Gene levels are estimated from the target cohort without labels.

Readouts per sample, against the recorded biopsy time: absolute circular error (h); ``bias_hours``
(one constant offset, circular mean of inferred minus true; this is what a breast analysis cannot
calibrate); error after removing it; a permutation null that shuffles times within each subject;
and, for epidermis-dermis pairs from the same biopsy scored with one common reference, the
distribution of their phase difference (the analogue of tumour minus adjacent normal).
"""
from __future__ import annotations

import argparse
import itertools
import json
import platform
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "timed_objectives"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import human_data  # noqa: E402
from anchored import anchored, circ_err_hours, projection  # noqa: E402

CLOCK = ["ARNTL", "NPAS2", "CLOCK", "CRY1", "CRY2", "PER1", "PER2", "PER3", "NR1D1", "NR1D2", "DBP",
         "TEF", "HLF", "NFIL3", "BHLHE40", "BHLHE41", "CIART", "RORA", "RORC", "TIMELESS", "TIPIN"]
PANELS = ("clock", "top30", "top100")
ESTIMATORS = ("projection", "anchored")
W = 2 * np.pi / 24


def _demean(v, groups):
    out = np.asarray(v, float).copy()
    for g in np.unique(groups):
        out[groups == g] -= out[groups == g].mean(axis=0)
    return out


def harmonic_reference(t: human_data.Timed, genes, exclude=None):
    keep = np.ones(len(t.subject), bool) if exclude is None else t.subject != exclude
    y = _demean(t.x.loc[keep, genes].to_numpy(float), t.subject[keep])
    design = _demean(np.column_stack([np.cos(W * t.hour[keep]), np.sin(W * t.hour[keep])]), t.subject[keep])
    beta, *_ = np.linalg.lstsq(design, y, rcond=None)
    sse = np.sum((y - design @ beta) ** 2, axis=0)
    sst = np.sum(y ** 2, axis=0)
    r2 = 1 - np.divide(sse, sst, out=np.ones_like(sst), where=sst > 0)
    return pd.DataFrame(dict(a_ln=beta[0], b_ln=beta[1], amplitude_ln=np.hypot(beta[0], beta[1]),
                             peak_hours=(np.arctan2(beta[1], beta[0]) / W) % 24, partial_r2=r2), index=pd.Index(genes, name="gene"))


def combine(refs):
    """Average cosine/sine coefficients; R^2 is the weakest source; peak spread is the largest gap."""
    if len(refs) == 1:
        out = refs[0].copy()
        out["peak_spread_hours"] = 0.0
        return out
    a = np.mean([r.a_ln for r in refs], axis=0)
    b = np.mean([r.b_ln for r in refs], axis=0)
    peaks = np.array([r.peak_hours for r in refs])
    spread = np.max([np.abs((p - q + 12) % 24 - 12) for p, q in itertools.combinations(peaks, 2)], axis=0)
    return pd.DataFrame(dict(a_ln=a, b_ln=b, amplitude_ln=np.hypot(a, b), peak_hours=(np.arctan2(b, a) / W) % 24,
                             partial_r2=np.min([r.partial_r2 for r in refs], axis=0), peak_spread_hours=spread),
                        index=refs[0].index)


def choose_panel(ref, panel, min_r2):
    if panel == "clock":
        return [g for g in CLOCK if g in ref.index and ref.partial_r2[g] >= min_r2]
    n = int(panel[3:])
    ok = ref[ref.peak_spread_hours <= 3.0]
    return list(ok.sort_values("partial_r2", ascending=False).index[:n])


def score(target, ref, genes, estimator):
    x = target.x[genes].to_numpy(float)
    basis = ref.loc[genes, ["a_ln", "b_ln"]].to_numpy()
    weights = np.full(len(x), 1 / len(x))
    if estimator == "projection":
        theta, amp = projection(x, basis, weights)
        return theta, amp
    theta, _, _ = anchored(x, basis, weights)
    return theta, np.full(len(x), np.nan)


def designs(tissues):
    out = []
    for t in tissues:
        others = [o for o in tissues if o != t]
        out.append(("within", (t,), t))
        out += [("cross", (o,), t) for o in others]
        if len(others) >= 2:
            out.append(("leave_tissue", tuple(others), t))
        if len(tissues) >= 2:
            out.append(("pooled", tuple(tissues), t))
    return out


def run_design(sets, design, sources, target, universe, min_r2):
    tgt = sets[target]
    shared = [s for s in sources if set(sets[s].subject) & set(tgt.subject)]
    folds = sorted(set(tgt.subject)) if shared else [None]
    rows, genes_used = [], []
    for fold in folds:
        refs = [harmonic_reference(sets[s], universe, exclude=fold if s in shared else None) for s in sources]
        ref = combine(refs)
        for panel, est in itertools.product(PANELS, ESTIMATORS):
            genes = choose_panel(ref, panel, min_r2)
            if len(genes) < 3:
                continue
            theta, amp = score(tgt, ref, genes, est)
            pick = np.ones(len(theta), bool) if fold is None else tgt.subject == fold
            genes_used.append(dict(design=design, sources="+".join(sources), target=target, fold=fold or "all",
                                   panel=panel, estimator=est, n_genes=len(genes), genes=",".join(genes)))
            rows.append(pd.DataFrame(dict(
                design=design, sources="+".join(sources), target=target, panel=panel, estimator=est,
                sample=tgt.x.index[pick], subject=tgt.subject[pick], hour=tgt.hour[pick],
                inferred_hour=(theta[pick] / W) % 24, amplitude_vs_reference=amp[pick], n_genes=len(genes))))
    return pd.concat(rows) if rows else pd.DataFrame(), pd.DataFrame(genes_used)


def summarise(per_sample, permutations, seed):
    out = []
    rng = np.random.default_rng(seed)
    for key, g in per_sample.groupby(["design", "sources", "target", "panel", "estimator"], sort=False):
        pred, hours, subj = g.inferred_hour.to_numpy() * W, g.hour.to_numpy(), g.subject.to_numpy()
        err = circ_err_hours(pred, hours)
        diff = np.exp(1j * (pred - hours * W))
        bias = np.angle(diff.mean())
        err_off = circ_err_hours(pred - bias, hours)
        null = []
        for _ in range(permutations):
            shuffled = hours.copy()
            for s in np.unique(subj):
                idx = np.flatnonzero(subj == s)
                shuffled[idx] = rng.permutation(hours[idx])
            null.append(circ_err_hours(pred, shuffled).mean())
        null = np.array(null)
        per_subject_r = [abs(np.mean(diff[subj == s])) for s in np.unique(subj)]
        out.append(dict(zip(["design", "sources", "target", "panel", "estimator"], key),
                        samples=len(g), subjects=len(np.unique(subj)), median_n_genes=float(g.n_genes.median()),
                        mae_hours=float(err.mean()), median_ae_hours=float(np.median(err)),
                        bias_hours=float(bias / W), mae_after_bias_hours=float(err_off.mean()),
                        error_circular_sd_hours=float(np.sqrt(-2 * np.log(max(abs(diff.mean()), 1e-12))) / W),
                        median_subject_consistency_R=float(np.median(per_subject_r)),
                        null_median_mae_hours=float(np.median(null)) if permutations else np.nan,
                        permutation_p=float((1 + np.sum(null <= err.mean())) / (1 + permutations)) if permutations else np.nan,
                        median_amplitude_vs_reference=float(np.nanmedian(g.amplitude_vs_reference))
                        if g.amplitude_vs_reference.notna().any() else np.nan))
    return pd.DataFrame(out)


def pairs(per_sample, a="epidermis", b="dermis"):
    """Same biopsy, same moment, two tissues, one common reference: inferred phase difference b - a."""
    rows = []
    for key, g in per_sample.groupby(["design", "sources", "panel", "estimator"], sort=False):
        ga, gb = g[g.target == a], g[g.target == b]
        if ga.empty or gb.empty or key[0] == "within":
            continue
        m = ga.merge(gb, on=["subject", "hour"], suffixes=("_a", "_b"))
        if m.empty:
            continue
        d = np.exp(1j * W * (m.inferred_hour_b - m.inferred_hour_a).to_numpy())
        rows.append(dict(zip(["design", "sources", "panel", "estimator"], key), pairs=len(m),
                         mean_difference_hours=float(np.angle(d.mean()) / W),
                         circular_sd_hours=float(np.sqrt(-2 * np.log(max(abs(d.mean()), 1e-12))) / W),
                         median_abs_difference_hours=float(np.median(np.abs(np.angle(d)) / W)),
                         share_within_2h=float(np.mean(np.abs(np.angle(d)) / W <= 2))))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=("geo", "synthetic"), default="geo")
    ap.add_argument("--data", type=Path, default=human_data.DATA)
    ap.add_argument("--skip", nargs="*", default=[], choices=("epidermis", "dermis", "muscle"))
    ap.add_argument("--min-r2", type=float, default=0.3, help="reference partial R^2 a clock gene needs (fixed in advance)")
    ap.add_argument("--min-expression-quantile", type=float, default=0.25,
                    help="drop genes below this quantile of mean expression in any tissue")
    ap.add_argument("--permutations", type=int, default=999)
    ap.add_argument("--seed", type=int, default=20261211)
    ap.add_argument("--out", type=Path, default=HERE / "results/human_timed_v1")
    args = ap.parse_args()

    sets = human_data.synthetic() if args.source == "synthetic" else human_data.load_all(args.data, args.skip)
    for s in args.skip:
        sets.pop(s, None)
    universe = sorted(set.intersection(*(set(t.x.columns) for t in sets.values())))
    for t in sets.values():
        means = t.x[universe].mean()
        universe = [g for g in universe if means[g] >= means.quantile(args.min_expression_quantile)]
    print(pd.DataFrame([t.summary() for t in sets.values()]).to_string(index=False))
    print(f"{len(universe)} genes shared and expressed; clock genes among them: {[g for g in CLOCK if g in universe]}")

    per, used = [], []
    for design, sources, target in designs(list(sets)):
        p, u = run_design(sets, design, sources, target, universe, args.min_r2)
        per.append(p)
        used.append(u)
    per_sample, used = pd.concat(per), pd.concat(used)
    summary = summarise(per_sample, args.permutations, args.seed)
    pair = pairs(per_sample)
    full_refs = {t: harmonic_reference(sets[t], universe) for t in sets}

    args.out.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.out / "summary.tsv", sep="\t", index=False, float_format="%.4g")
    per_sample.to_csv(args.out / "per_sample.tsv", sep="\t", index=False, float_format="%.4g")
    pair.to_csv(args.out / "pairs.tsv", sep="\t", index=False, float_format="%.4g")
    used.to_csv(args.out / "genes_used.tsv", sep="\t", index=False)
    pd.concat({t: r.loc[[g for g in CLOCK if g in r.index]] for t, r in full_refs.items()}, names=["tissue"]) \
        .to_csv(args.out / "clock_reference_by_tissue.tsv", sep="\t", float_format="%.4g")
    (args.out / "run_config.json").write_text(json.dumps(dict(
        command=sys.argv, args={k: str(v) for k, v in vars(args).items()},
        datasets=[t.summary() for t in sets.values()], universe_genes=len(universe),
        load_warnings=human_data.LOAD_WARNINGS,
        python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__), indent=1))
    show = ["design", "sources", "target", "panel", "estimator", "median_n_genes", "mae_hours", "bias_hours",
            "mae_after_bias_hours", "permutation_p"]
    with pd.option_context("display.width", 200):
        print(summary[show].round(2).to_string(index=False))
        if not pair.empty:
            print(pair.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
