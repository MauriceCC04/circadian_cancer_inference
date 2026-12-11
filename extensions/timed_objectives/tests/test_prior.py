import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import prior  # noqa: E402


def test_perfect_reference_recovers_time():
    d, w = prior.synthetic_setup(ref_noise_hours=0, ref_amp_scale=(1, 1))
    s, _ = prior.run(d, w, scenarios=("balanced",), sizes=(100,), lambdas=(np.inf,), permutations=19, shuffled=False)
    assert s.heldout_abs_mae_hours.iloc[0] < 0.5


def test_prior_rescues_miscalibrated_reference():
    d, w = prior.synthetic_setup()
    s, _ = prior.run(d, w, scenarios=("balanced",), sizes=(100,), lambdas=(np.inf, 0.03), permutations=19,
                     shuffled=False)
    fixed, soft = s.set_index("lam").heldout_abs_mae_hours.loc[["inf", "0.03"]]
    assert soft < 1.0 < fixed
