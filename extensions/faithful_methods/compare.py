"""Faithful DCPR / PENN vs the frozen CYCLOPS reproduction on the same timed units.

Subcommands
  prepare   build the pooled units for each scenario (clock genes held out) -> units_<scenario>.npz
  run       PCA baseline, frozen CYCLOPS reproduction, CYCLOPS on PENN's genes, PENN-2024
  dcpr      score phases written by run_dcpr.py (transductive)
  collect   merge summary_*.tsv into summary.tsv

Inductive methods (PCA, CYCLOPS, PENN) are refit with each mouse held out and
the held-out mouse is phased by the trained model. DCPR's network is sized to
the number of samples, so it can only order a cohort jointly; for it the same
joint fit is used in every fold, and only the alignment (rotation + reflection)
is learned without the held-out mouse. That is a weaker, relative-order test,
and the summary marks it with ``scope``.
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

import units as U  # noqa: E402
from objectives import FitConfig, fit as cyclops_fit  # noqa: E402

METHODS = ("pca_angle", "cyclops_repro", "cyclops_on_penn_genes", "penn2024", "penn2024_centered")


def git_rev():
    try:
        return subprocess.check_output(["git", "-C", str(HERE), "rev-parse", "HEAD"], text=True).strip()
    except Exception:
        return "unknown"


def pca_angle(train, test):
    mu = train.mean(0)
    sd = train.std(0)
    sd[sd == 0] = 1
    _, _, vt = np.linalg.svd((train - mu) / sd, full_matrices=False)
    p = ((test - mu) / sd) @ vt[:2].T
    return np.arctan2(p[:, 1], p[:, 0]) % (2 * np.pi)


def run_method(method, u, train_mask, seed, cyclops_epochs, penn_cfg, cache):
    x = u["x"]
    if method == "pca_angle":
        return pca_angle(x[train_mask], x), {}
    if method == "cyclops_repro":  # frozen slides reconstruction on its intended input: the clock panel
        panel = np.isin(u["clock_genes"], U.cells.clock_panel())
        cx = u["clock_x"][:, panel]
        model, diag = cyclops_fit(cx[train_mask], FitConfig(objective="cyclops_uniformity", seed=seed,
                                                            epochs=cyclops_epochs, batch_size=64))
        return model.predict(cx), dict(collapsed=diag["collapsed_R_above_0_999"])
    from dataclasses import replace
    from penn2024 import PENN
    centered = method == "penn2024_centered"
    key = (tuple(np.flatnonzero(train_mask)), seed, centered)
    if key not in cache:
        cache[key] = PENN(replace(penn_cfg, center_code=centered)).fit(x[train_mask])
    penn = cache[key]
    if method in ("penn2024", "penn2024_centered"):
        return penn.predict(x), penn.diagnostics(u["genes"])
    if method == "cyclops_on_penn_genes":  # same genes as PENN, CYCLOPS objective: isolates the model
        model, diag = cyclops_fit(x[train_mask][:, penn.cols], FitConfig(objective="cyclops_uniformity", seed=seed,
                                                                         epochs=cyclops_epochs, batch_size=64))
        return model.predict(x[:, penn.cols]), dict(collapsed=diag["collapsed_R_above_0_999"])
    raise ValueError(method)


def cmd_prepare(a):
    data = U.load_data(a.source, a.archive)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    for s in a.scenarios:
        u = U.build_units(data, s, k=a.k)
        U.save_units(u, out / f"units_{s}.npz")
        print(s, u["x"].shape, "clock held out:", len(u["clock_genes"]))
    json.dump(dict(source=data.source, k=a.k, scenarios=a.scenarios, held_out_clock=U.HELD_OUT_CLOCK,
                   git=git_rev(), argv=sys.argv), open(out / "units_config.json", "w"), indent=1)


def cmd_run(a):
    from penn2024 import PennConfig
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rows, pm = [], []
    for s in a.scenarios:
        u = U.load_units(Path(a.units_dir) / f"units_{s}.npz")
        for seed in a.seeds:
            cache = {}
            cfg = PennConfig(seed=seed, finetune_epochs=a.penn_epochs, pretrain_epochs=a.penn_pretrain_epochs)
            for method in a.methods:
                t0 = time.time()
                folds = []
                for m in u["mice"]:
                    ph, _ = run_method(method, u, u["unit_mouse"] != m, seed, a.cyclops_epochs, cfg, cache)
                    folds.append(ph)
                full, diag = run_method(method, u, np.ones(len(u["x"]), bool), seed, a.cyclops_epochs, cfg, cache)
                res, per_mouse = U.score(folds, full, u, permutations=a.permutations, seed=seed)
                rows.append(dict(scenario=s, method=method, seed=seed, scope="held-out mouse, inductive",
                                 units=len(u["x"]), clock_genes_in_input=method == "cyclops_repro",
                                 **res, **diag, seconds=round(time.time() - t0, 1)))
                pm.append(per_mouse.assign(scenario=s, method=method, seed=seed))
                print(s, method, seed, {k: rows[-1][k] for k in ("lomo_mae_hours", "permutation_p",
                      "inferred_R_mouse_means", "true_R_collection_times", "clock_peak_error_hours") if k in rows[-1]},
                      flush=True)
    tag = a.tag or "run"
    pd.DataFrame(rows).to_csv(out / f"summary_{tag}.tsv", sep="\t", index=False)
    pd.concat(pm).to_csv(out / f"per_mouse_{tag}.tsv", sep="\t", index=False)
    json.dump(dict(vars(a), git=git_rev(), python=platform.python_version(), argv=sys.argv),
              open(out / f"run_config_{tag}.json", "w"), indent=1, default=str)


def cmd_dcpr(a):
    rows = []
    for d in a.runs:
        d = Path(d)
        cfg = json.load(open(d / "run_config.json"))
        u = U.load_units(cfg["units"])
        for fname, suffix in (("phases.tsv", ""), ("phases_preorder.tsv", "_preorder_only")):
            if not (d / fname).exists():
                continue
            ph = pd.read_csv(d / fname, sep="\t").phase_rad.to_numpy()
            res, _ = U.score([ph] * len(u["mice"]), ph, u, permutations=a.permutations, seed=cfg["seed"])
            rows.append(dict(scenario=u["scenario"], method=cfg["method"] + suffix, seed=cfg["seed"],
                             scope="joint (transductive) fit; alignment without held-out mouse",
                             units=len(ph), clock_genes_in_input=False, epochs=cfg["epochs"],
                             dcpr_model_genes=cfg["n_model_genes"], run_dir=str(d), **res))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out / f"summary_{a.tag or 'dcpr'}.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).to_string())


def cmd_collect(a):
    out = Path(a.out)
    df = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(out.glob("summary_*.tsv"))], ignore_index=True)
    df.to_csv(out / "summary.tsv", sep="\t", index=False)
    cols = ["lomo_mae_hours", "permutation_p", "inferred_R_mouse_means", "true_R_collection_times",
            "zt0_zt6_gap_hours", "clock_cosinor_r2", "clock_peak_error_hours"]
    cols = [c for c in cols if c in df]
    print(df.groupby(["scenario", "method"])[cols].agg(["mean", "std", "count"]).round(3).to_string())


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--source", choices=("droin", "synthetic"), default="droin")
    p.add_argument("--archive")
    p.add_argument("--k", type=int, default=50)
    p.add_argument("--scenarios", nargs="+", default=list(U.SCENARIOS))
    p.add_argument("--out", required=True)
    p = sub.add_parser("run")
    p.add_argument("--units-dir", required=True)
    p.add_argument("--scenarios", nargs="+", default=list(U.SCENARIOS))
    p.add_argument("--methods", nargs="+", default=list(METHODS), choices=METHODS)
    p.add_argument("--seeds", nargs="+", type=int, default=[0])
    p.add_argument("--cyclops-epochs", type=int, default=200)
    p.add_argument("--penn-epochs", type=int, default=300)
    p.add_argument("--penn-pretrain-epochs", type=int, default=20)
    p.add_argument("--permutations", type=int, default=999)
    p.add_argument("--tag")
    p.add_argument("--out", required=True)
    p = sub.add_parser("dcpr")
    p.add_argument("runs", nargs="+")
    p.add_argument("--permutations", type=int, default=999)
    p.add_argument("--tag")
    p.add_argument("--out", required=True)
    p = sub.add_parser("collect")
    p.add_argument("--out", required=True)
    a = ap.parse_args()
    dict(prepare=cmd_prepare, run=cmd_run, dcpr=cmd_dcpr, collect=cmd_collect)[a.cmd](a)


if __name__ == "__main__":
    main()
