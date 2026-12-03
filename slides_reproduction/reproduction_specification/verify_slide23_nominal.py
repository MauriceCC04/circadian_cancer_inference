"""Recalculate printed slide 23 tests; independent iid-uniform diagnostics only.

Run from any directory: python verify_slide23_nominal.py
Requires numpy, pandas, scipy. Output is written beside this script.
This script does not use or generate biological CYCLOPS phases.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta


def main():
    folder = Path(__file__).resolve().parent
    table = pd.read_csv(folder / "slide23_kuiper_targets.tsv", sep="\t")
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
            seed = 20261203 + n
            rng = np.random.default_rng(seed)
            replicates = 100000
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
            table.loc[i, "uniform_iid_MC_CI95_low"] = beta.ppf(
                0.025, exceed, replicates - exceed + 1
            )
            table.loc[i, "uniform_iid_MC_CI95_high"] = beta.ppf(
                0.975, exceed + 1, replicates - exceed
            )
    table.to_csv(folder / "slide23_nominal_formula_check.tsv", sep="\t", index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
