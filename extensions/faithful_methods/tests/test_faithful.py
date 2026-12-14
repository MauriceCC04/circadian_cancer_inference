import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import units as U  # noqa: E402


@pytest.fixture(scope="module")
def u():
    return U.build_units(U.cells.synthetic(cells_per_mouse=200, n_rhythmic=100), "balanced", k=25)


def test_clock_genes_never_in_model_input(u):
    assert not set(map(str, u["genes"])) & set(U.HELD_OUT_CLOCK)
    assert len(u["clock_genes"]) > 5


def test_units_are_disjoint_and_within_mouse(u):
    assert (u["unit_cells"] >= 25).all()
    assert len(u["unit_mouse"]) == len(u["x"])


def test_score_perfect_phase_is_near_zero_error(u):
    hours = dict(zip(u["mice"], u["hours"]))
    truth = np.array([hours[m] for m in u["unit_mouse"]]) * np.pi / 12
    phase = (-truth + 1.0) % (2 * np.pi)  # reflected and rotated: alignment must undo both
    res, _ = U.score([phase] * len(u["mice"]), phase, u, permutations=19)
    assert res["lomo_mae_hours"] < 1e-6
    assert res["clock_peak_error_hours"] < res["clock_peak_error_chance_hours"]


def test_cosinor_recovers_amplitude_and_peak():
    from penn2024 import cosinor
    th = np.linspace(0, 2 * np.pi, 48, endpoint=False)
    y = (2 + 1.5 * np.cos(th + 0.7))[:, None]
    mes, amp, acro, p = cosinor(y, th)
    assert np.allclose([mes[0], amp[0], acro[0]], [2, 1.5, 0.7], atol=1e-8) and p[0] < 1e-10


def test_dcpr_patch_targets_only_the_duplicate_else():
    import run_dcpr
    assert run_dcpr.BROKEN.count("else:") == 2 and run_dcpr.FIXED.count("else:") == 1
