"""Recalculate printed slide 23 tests; independent iid-uniform diagnostics only.

Run from any directory: python verify_slide23_nominal.py --out result.tsv
Requires numpy, pandas, scipy. An explicit output preserves the saved reference.
This script does not use or generate biological CYCLOPS phases.
"""

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta


def main(argv=None):
    folder = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=folder / "slide23_nominal_formula_check.tsv")
    parser.add_argument("--seed-base", type=int, default=20261203)
    parser.add_argument("--replicates", type=int, default=100000)
    args = parser.parse_args(argv)
    if args.replicates < 1:
        parser.error("--replicates must be positive")
    target = folder / "slide23_kuiper_targets.tsv"
    table = pd.read_csv(target, sep="\t")
    started = datetime.now(timezone.utc).isoformat()
    for i, row in table.iterrows():
        n = int(row.n_printed)
        v = float(row.kuiper_V_rounded)
        c = np.sqrt(n) + 0.155 + 0.24 / np.sqrt(n)
        lam = c * v
        table.loc[i, "lambda_from_rounded"] = lam
        table.loc[i, "bare_exponential_at_rounded"] = 2 * np.exp(-2 * lam**2)
        lo = 2 * np.exp(-2 * (c * (v + 0.00005)) ** 2)
        hi = 2 * np.exp(-2 * (c * (v - 0.00005)) ** 2)
        table.loc[i, "bare_exp_interval_V_rounding_low"] = lo
        table.loc[i, "bare_exp_interval_V_rounding_high"] = hi
        table.loc[i, "printed_compatible_with_bare_exponential_given_V_rounding"] = (
            lo <= float(row.p_printed) <= hi
        )
        j = np.arange(1, 1000, dtype=float)
        table.loc[i, "kuiper_stephens_scaled_asymptotic_tail"] = 2 * np.sum(
            (4 * j**2 * lam**2 - 1) * np.exp(-2 * j**2 * lam**2)
        )
        # All ten table values lie in this branch of Stephens/Paltani.
        # See Astropy official funcs source, accessed 2026-12-03:
        # https://docs.astropy.org/en/stable/_modules/astropy/stats/funcs.html
        # This bounded numerical check is not a general-purpose Kuiper FPP.
        assert 3 / n <= v <= (n - 1) / (2 * n)
        z = v * np.sqrt(n)
        e = np.exp(-2 * j**2 * z**2)
        finite_n = 2 * np.sum((4 * j**2 * z**2 - 1) * e)
        finite_n -= 8 * v / 3 * np.sum(j**2 * (4 * j**2 * z**2 - 3) * e)
        table.loc[i, "kuiper_finite_N_Stephens_Paltani_approx"] = finite_n

        if n in (734, 670):
            seed = args.seed_base + n
            rng = np.random.default_rng(seed)
            replicates = args.replicates
            exceed = 0
            ecdf_right = np.arange(1, n + 1) / n
            ecdf_left = np.arange(n) / n
            for start in range(0, replicates, 1000):
                values = np.sort(
                    rng.random((min(1000, replicates - start), n)), axis=1
                )
                null_v = np.max(ecdf_right - values, axis=1) + np.max(
                    values - ecdf_left, axis=1
                )
                exceed += int(np.sum(null_v >= v))
            table.loc[i, "uniform_iid_MC_B"] = replicates
            table.loc[i, "uniform_iid_MC_seed"] = seed
            table.loc[i, "uniform_iid_MC_p_plus1"] = (exceed + 1) / (replicates + 1)
            table.loc[i, "uniform_iid_MC_CI95_low"] = 0. if exceed == 0 else beta.ppf(
                0.025, exceed, replicates - exceed + 1
            )
            table.loc[i, "uniform_iid_MC_CI95_high"] = 1. if exceed == replicates else beta.ppf(
                0.975, exceed + 1, replicates - exceed
            )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out, sep="\t", index=False)
    record = {
        "evidence_kind": "printed_slide_data_and_independent_uniform_simulation",
        "started_utc": started, "finished_utc": datetime.now(timezone.utc).isoformat(),
        "target_sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "output_sha256": hashlib.sha256(args.out.read_bytes()).hexdigest(),
        "seed_base": args.seed_base, "replicates_per_simulated_population": args.replicates,
        "new_simulation_populations": ["lactocyte", "luminal_progenitor"],
        "all_printed_p_values_compatible_with_bare_exponential_given_rounding": bool(
            table.printed_compatible_with_bare_exponential_given_V_rounding.all()),
        "biological_Census_execution": False,
        "null": "independent uniform angles; no expression, model fitting, donors or KNN",
        "numpy_version": np.__version__, "pandas_version": pd.__version__,
    }
    args.out.with_suffix(".json").write_text(json.dumps(record, indent=2) + "\n")
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
