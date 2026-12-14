"""Slides baseline against CHIRAL on a design where spacing is identifiable: human muscle, 10 men x 6 times.

Why this dataset (see README.md): GSE108539 (Perrin et al. 2018) has one biopsy every 4 h for 24 h in
each of 10 men. With 6 collection times the cosine decoder's spacing is identifiable (mechanism 1 of
EXTENSIONS_REPORT.md), so learned and unsupervised methods get the fair test that 4-time liver and
skin cannot give. CHIRAL was the best of ten unsupervised methods in an independent bulk benchmark
(Purohit, Grant & Brooks, bioRxiv 2026).

Every arm is scored on the same leave-one-subject-out folds and with the same registration as
``human_transfer/human_seed.py``: rotation and reflection are learned from the training men's biopsy
times only, and held-out biopsies are scored by absolute circular error in hours. The null permutes
biopsy times within every man and repeats the registration.

Arms
``slides``        frozen slides objective (CYCLOPS + uniformity loss) on the standardised clock panel,
                  inductive, seed 20261203 (``human_seed.run_tissue``). ``slides_seedN``: other seeds.
``clock_panel``   PCA phase + cosine model of the clock panel, inductive (``human_seed``).
``clock_seed``    clock panel seeds the order, 100 non-clock genes read the held-out man (``human_seed``).
``chiral_crg``    official CHIRAL on its own 12 clock reference genes, all biopsies ordered jointly
                  without labels (transductive; relative order). ``chiral_crg_seedN``: other seeds.
``chiral_panel``  CHIRAL on the slides' clock panel: same genes as ``slides`` (matched features).
``slides_crg``, ``clock_panel_crg``  the slides model and the cosine panel on CHIRAL's 12 genes.

Designs: ``all`` (6 times), ``thin_a`` (12:00, 20:00, 04:00) and ``thin_b`` (16:00, 00:00, 08:00).
The thinned designs keep 3 equally spaced times per man, the same men and folds.

Run ``python extensions/muscle_pilot/muscle_pilot.py --help``. Outputs: ``summary.tsv``,
``per_sample.tsv``, ``paired.tsv`` (paired per-man differences against ``slides`` and against
``clock_panel``, bootstrap 95% CI), ``decision.tsv`` (the stop rule in README.md, evaluated) and
``run_config.json`` (command, git commit, SHA-256 of code, data and CHIRAL.R).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
for p in (str(REPO / "extensions/human_transfer"), str(REPO / "extensions/timed_objectives"),
          str(REPO / "slides_reproduction")):
    if p not in sys.path:
        sys.path.insert(0, p)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import human_data  # noqa: E402
import human_seed as hs  # noqa: E402
from cells import clock_panel  # noqa: E402
from clockfree import HELD_OUT_CLOCK  # noqa: E402

# CHIRAL's clock reference genes (Pkg/CHIRAL/Example/CRG.txt in naef-lab/CHIRAL).
CHIRAL_CRG = ["DBP", "PER3", "TEF", "NR1D2", "PER1", "PER2", "NPAS2", "ARNTL", "NR1D1", "CRY1", "CRY2", "CIART"]
DESIGNS = dict(all=None, thin_a=(12.0, 20.0, 4.0), thin_b=(16.0, 0.0, 8.0))
CHIRAL_COMMIT = "1f78a9a60b6d18facfedf5923d43bae9fa79f0b0"


def thin(t: human_data.Timed, hours):
    if hours is None:
        return t
    keep = np.isin(np.round(t.hour, 2) % 24, hours)
    return human_data.Timed(t.tissue, t.x[keep], t.subject[keep], t.hour[keep], t.source + f" (hours {hours})")


def chiral_phases(x: pd.DataFrame, genes, seed, chiral_r, rscript="Rscript"):
    """x: samples x genes (log). Returns phases (radians) in the row order of x, and CHIRAL's iterations."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        x.T.to_csv(tmp / "E.tsv", sep="\t")
        (tmp / "genes.txt").write_text("\n".join(genes) + "\n")
        subprocess.run([rscript, str(HERE / "chiral_phases.R"), str(chiral_r), str(tmp / "E.tsv"),
                        str(tmp / "genes.txt"), str(seed), str(tmp / "phi.tsv")], check=True)
        out = pd.read_csv(tmp / "phi.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
    return out.phi.reindex(x.index.astype(str)).to_numpy(float), int(out.iter.iloc[0])


def chiral_folds(t, inp, name, genes, seed, chiral_r, rscript):
    x = t.x.copy()
    x.index = x.index.astype(str)
    if inp == "centred":
        x = pd.DataFrame(hs.centre_within(x.to_numpy(float), t.subject), index=x.index, columns=x.columns)
    used = [g for g in genes if g in set(x.columns)]
    theta, iters = chiral_phases(x, used, seed, chiral_r, rscript)
    if np.isnan(theta).any():
        raise RuntimeError(f"CHIRAL dropped samples for {name}")
    folds = []
    for held in sorted(set(t.subject)):
        tr, te = t.subject != held, t.subject == held
        folds.append(dict(arm=name, held=held, tr=tr, te=te, theta_tr=theta[tr], theta_te=theta[te],
                          n_genes=len(used), iterations=iters,
                          clock_in_readout=int(np.isin(used, list(HELD_OUT_CLOCK)).sum())))
    return folds


def crg_arms(t, inp, args):
    """``slides_crg`` and ``clock_panel_crg``: the slides model and the cosine panel on CHIRAL's 12 genes,
    so that algorithm and gene set vary one at a time (2 x 3 grid with the arms above)."""
    original = hs.clock_panel
    hs.clock_panel = lambda: list(CHIRAL_CRG)
    try:
        folds = []
        for arm in ("slides", "clock_panel"):
            f, _, _ = hs.run_tissue(t, inp, [arm], args.slides_seeds[0] if arm == "slides" else args.seed,
                                    args.slides_epochs, args.min_expression_quantile)
            for x in f:
                x["arm"] = f"{arm}_crg"
            folds += f
    finally:
        hs.clock_panel = original
    return folds


def paired(per_sample, ref, seed, draws=9999):
    per_subject = per_sample.groupby(["arm", "subject"]).abs_error_hours.mean().unstack(0)
    rng = np.random.default_rng(np.random.SeedSequence([seed, 5]))
    rows = []
    for arm in per_subject.columns.drop(ref):
        d = (per_subject[arm] - per_subject[ref]).dropna().to_numpy()
        boot = np.array([rng.choice(d, len(d)).mean() for _ in range(draws)])
        rows.append(dict(reference=ref, arm=arm, reference_mae_hours=float(per_subject[ref].mean()),
                         arm_mae_hours=float(per_subject[arm].mean()), mean_difference_hours=float(d.mean()),
                         ci_low=float(np.quantile(boot, 0.025)), ci_high=float(np.quantile(boot, 0.975)),
                         subjects_better=int(np.sum(d < 0)), subjects=len(d)))
    return pd.DataFrame(rows)


def decide(paired_df, summary, margin=0.5, max_seed_range=0.5):
    """The stop rule fixed in README.md before the first real run (raw input, 6 times).

    A  candidate vs baseline: chiral_crg beats slides by more than ``margin`` h, CI excluding 0.
    B  architecture vs gene set: chiral_panel (same genes as slides and clock_panel) beats clock_panel
       by more than ``margin`` h, CI excluding 0.
    Each row also says whether the same holds on the 3-time designs (both thinned designs).
    A is reported as unstable if CHIRAL's MAE over its seeds (raw, 6 times) spans more than
    ``max_seed_range`` h."""
    p = paired_df[paired_df.input == "raw"]

    def test(arm, ref):
        rows = p[(p.arm == arm) & (p.reference == ref)]
        out = {}
        for design, r in rows.set_index("design").iterrows():
            out[design] = (r.mean_difference_hours, r.ci_low, r.ci_high,
                           bool(r.mean_difference_hours < -margin and r.ci_high < 0))
        return out

    rows = []
    for rule, arm, ref in (("A", "chiral_crg", "slides"), ("B", "chiral_panel", "clock_panel"),
                           ("info", "chiral_crg", "clock_panel_crg"), ("info", "clock_panel_crg", "clock_panel"),
                           ("info", "slides_crg", "slides"), ("info", "clock_seed", "clock_panel"),
                           ("info", "slides", "clock_panel")):
        res = test(arm, ref)
        if "all" not in res:
            continue
        d, lo, hi, ok = res["all"]
        thinned = [v[3] for k, v in res.items() if k != "all"]
        rows.append(dict(rule=rule, arm=arm, reference=ref, diff_6_times=d, ci_low=lo, ci_high=hi, passes_6_times=ok,
                         passes_both_3_time_designs=(all(thinned) if thinned else None)))
    d = pd.DataFrame(rows)
    a = d[d.rule == "A"].passes_6_times.any()
    ch = summary[(summary.input == "raw") & (summary.design == "all") & summary.arm.str.match(r"chiral_crg(_seed\d+)?$")]
    seed_range = float(ch.mae_hours.max() - ch.mae_hours.min()) if len(ch) else 0.0
    b = d[d.rule == "B"].passes_6_times.any()
    overall = ("A: CHIRAL beats the slides baseline -> continue (CHIRAL on skin pairs and TCGA)" if a else
               "A: CHIRAL does not beat the slides baseline by 0.5 h -> stop the CHIRAL line") + (
               f" (UNSTABLE: CHIRAL seeds span {seed_range:.2f} h)" if seed_range > max_seed_range else "") + "; " + (
               "B: with matched genes CHIRAL beats the cosine panel, so the algorithm adds" if b else
               "B: with matched genes CHIRAL does not beat the cosine panel, so the gene set, not the algorithm, drives it")
    return d, overall, ""


def sha256(path):
    try:
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()
    except OSError:
        return None


def git_commit():
    r = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True)
    dirty = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain", "extensions"], capture_output=True, text=True)
    return (r.stdout.strip() if r.returncode == 0 else None,
            bool(dirty.stdout.strip()) if dirty.returncode == 0 else None)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=("geo", "synthetic"), default="geo")
    ap.add_argument("--data", type=Path, default=human_data.DATA)
    ap.add_argument("--chiral-r", type=Path, default=human_data.DATA / "CHIRAL.R",
                    help=f"CHIRAL.R from naef-lab/CHIRAL at {CHIRAL_COMMIT[:7]} (fetch_extra.sh)")
    ap.add_argument("--rscript", default="Rscript")
    ap.add_argument("--designs", nargs="*", default=list(DESIGNS), choices=list(DESIGNS))
    ap.add_argument("--inputs", nargs="*", default=["raw", "centred"], choices=["raw", "centred"])
    ap.add_argument("--slides-seeds", nargs="*", type=int, default=[20261203, 1, 2])
    ap.add_argument("--chiral-seeds", nargs="*", type=int, default=[1, 2, 3])
    ap.add_argument("--slides-epochs", type=int, default=2000)
    ap.add_argument("--min-expression-quantile", type=float, default=0.25)
    ap.add_argument("--permutations", type=int, default=999)
    ap.add_argument("--seed", type=int, default=20261203)
    ap.add_argument("--out", type=Path, default=HERE / "results/muscle_v1")
    args = ap.parse_args()

    if args.source == "geo":
        sets = human_data._load_each(args.data, skip=("epidermis", "dermis"))
        if "muscle" not in sets:
            sys.exit("muscle did not load; see the warning above")
        muscle = sets["muscle"]
    else:
        muscle = human_data.synthetic(seed=11)["muscle"]
    print(muscle.summary(), flush=True)

    summaries, per, pairs = [], [], []
    for design in args.designs:
        t = thin(muscle, DESIGNS[design])
        for inp in args.inputs:
            folds = []
            for i, s in enumerate(args.slides_seeds):
                f, _, _ = hs.run_tissue(t, inp, ["slides"], s, args.slides_epochs, args.min_expression_quantile)
                for x in f:
                    x["arm"] = "slides" if i == 0 else f"slides_seed{s}"
                folds += f
            f, _, _ = hs.run_tissue(t, inp, ["clock_panel", "clock_seed"], args.seed, args.slides_epochs,
                                    args.min_expression_quantile)
            folds += f
            folds += crg_arms(t, inp, args)
            for name, genes in (("chiral_crg", CHIRAL_CRG), ("chiral_panel", clock_panel())):
                for i, s in enumerate(args.chiral_seeds):
                    if name == "chiral_panel" and i > 0:
                        continue
                    folds += chiral_folds(t, inp, name if i == 0 else f"{name}_seed{s}", genes, s, args.chiral_r, args.rscript)
            s_df, p_df = hs.score(t, folds, args.permutations, args.seed)
            key = dict(design=design, input=inp, samples=len(t.x))
            summaries.append(s_df.assign(**key))
            per.append(p_df.assign(**key))
            base = p_df[~p_df.arm.str.contains(r"_seed\d+$", regex=True)]
            for ref in ("slides", "clock_panel", "clock_panel_crg"):
                pairs.append(paired(base, ref, args.seed).assign(**key))
            print(s_df.assign(**key).round(2).to_string(index=False), flush=True)

    args.out.mkdir(parents=True, exist_ok=True)
    lead = ["design", "input"]
    for name, frames in dict(summary=summaries, per_sample=per, paired=pairs).items():
        df = pd.concat(frames)
        df[lead + [c for c in df if c not in lead]].to_csv(args.out / f"{name}.tsv", sep="\t", index=False, float_format="%.4g")
    paired_df = pd.concat(pairs)
    decision, overall, note = decide(paired_df, pd.concat(summaries))
    decision.to_csv(args.out / "decision.tsv", sep="\t", index=False, float_format="%.4g")
    commit, dirty = git_commit()
    code = [HERE / "muscle_pilot.py", HERE / "chiral_phases.R"] + [REPO / "extensions" / p for p in (
        "human_transfer/human_data.py", "human_transfer/human_seed.py", "timed_objectives/donorscreen.py",
        "timed_objectives/objectives.py", "timed_objectives/clockfree.py")]
    data_files = [args.data / n for n in ("GSE108539_norm_reads_count.txt.gz", "GSE108539_series_matrix.txt.gz",
                                          "hgnc_complete_set.txt")] if args.source == "geo" else []
    (args.out / "run_config.json").write_text(json.dumps(dict(
        command=sys.argv, args={k: str(v) for k, v in vars(args).items()}, git_commit=commit,
        git_dirty_extensions=dirty, code_sha256={str(p.relative_to(REPO)): sha256(p) for p in code},
        data_sha256={p.name: sha256(p) for p in data_files}, chiral_r_sha256=sha256(args.chiral_r),
        chiral_commit=CHIRAL_COMMIT, dataset=muscle.summary(), load_warnings=human_data.LOAD_WARNINGS,
        decision=overall, note=note, python=platform.python_version(), numpy=np.__version__,
        pandas=pd.__version__), indent=1))
    with pd.option_context("display.width", 200):
        print(paired_df[paired_df.input == "raw"].round(2).to_string(index=False))
        print(decision.round(2).to_string(index=False))
    print(f"DECISION: {overall}")


if __name__ == "__main__":
    main()
