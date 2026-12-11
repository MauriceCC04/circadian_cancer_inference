import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import clockfree  # noqa: E402


def test_recovers_time_without_clock_genes():
    data, wide, clock_ref = clockfree.synthetic_inputs()
    s, _ = clockfree.run(data, wide, clock_ref, scenarios=("balanced",), arms=("atger_noclock", "screen_iterate"),
                         units=("pseudobulk", "single"), permutations=19)
    assert (s.clock_genes_used == 0).all()
    assert (s.heldout_abs_mae_hours < 1.0).all()
    assert (s.clock_peak_error_hours < 1.0).all()


def test_poisson_read_inverts_model():
    level, a, b = np.full(50, 1.0), np.cos(np.linspace(0, 6, 50)), np.sin(np.linspace(0, 6, 50))
    theta = 2.0
    depth = np.array([1e6])
    counts = (depth / 1e4 * np.exp(level + a * np.cos(theta) + b * np.sin(theta)))[None, :]
    got = clockfree.read_poisson(counts, depth, level, a, b)[0]
    assert abs(np.angle(np.exp(1j * (got - theta)))) < 0.02
