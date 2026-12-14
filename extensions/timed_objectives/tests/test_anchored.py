import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

import anchored  # noqa: E402
import cells  # noqa: E402
from build_reference import harmonic_reference  # noqa: E402


def basis(peaks_h, amplitude=1.0):
    w = 2 * np.pi * np.asarray(peaks_h, float) / 24
    return amplitude * np.column_stack([np.cos(w), np.sin(w)])


class Estimators(unittest.TestCase):
    def setUp(self):
        self.b = basis([23, 13, 15, 19, 7, 10, 10, 22], np.array([1.6, 1.3, 1.1, .9, 2.1, 1.1, 2.2, .7])[:, None])
        self.level = np.linspace(-2, 3, 8)

    def data(self, hours, noise=0.0, seed=0):
        t = np.asarray(hours, float) * np.pi / 12
        x = self.level + np.column_stack([np.cos(t), np.sin(t)]) @ self.b.T
        return x + np.random.default_rng(seed).normal(0, noise, x.shape)

    def test_projection_gives_absolute_time_when_phases_are_balanced(self):
        hours = np.array([0, 0, 6, 6, 12, 12, 18, 18.])
        theta, amp = anchored.projection(self.data(hours), self.b, np.full(8, 1 / 8))
        np.testing.assert_allclose(anchored.circ_err_hours(theta, hours), 0, atol=1e-6)
        np.testing.assert_allclose(amp, 1, atol=1e-6)

    def test_projection_pushes_two_clusters_apart_but_anchored_keeps_the_gap(self):
        hours = np.array([0, 0, 0, 6, 6.])
        x, w = self.data(hours, noise=0.02), np.full(5, 0.2)
        theta, _ = anchored.projection(x, self.b, w)
        gap = abs(np.angle(np.exp(1j * (theta[0] - theta[4])))) * 12 / np.pi
        self.assertGreater(gap, 11.5)  # antipodal, although the truth is 6 h
        theta, _, _ = anchored.anchored(x, self.b, w)
        gap = abs(np.angle(np.exp(1j * (theta[0] - theta[4])))) * 12 / np.pi
        self.assertAlmostEqual(gap, 6, delta=0.5)

    def test_anchored_recovers_three_distinct_times_absolutely(self):
        hours = np.array([0, 0, 3, 6, 6.])
        theta, _, _ = anchored.anchored(self.data(hours, noise=0.02), self.b, np.full(5, 0.2))
        self.assertLess(anchored.circ_err_hours(theta, hours).max(), 0.5)


class EndToEnd(unittest.TestCase):
    def test_synthetic_pseudobulk_needs_no_registration(self):
        data = cells.synthetic(cells_per_mouse=80, n_noise=20, n_axis=10)
        ref = anchored.synthetic_reference()
        s, per_mouse = anchored.run_arm(data, ref, "balanced", "pseudobulk", "projection", permutations=99)
        self.assertLess(s["abs_mae_hours"], 1.0)
        self.assertEqual(len(per_mouse), 10)
        s, _ = anchored.run_arm(data, ref, "half_cycle", "pseudobulk", "anchored", permutations=9)
        self.assertAlmostEqual(s["zt0_zt6_gap_hours"], 6, delta=2)
        self.assertLess(min(s["abs_mae_hours"], s["mirror_solution_mae_hours"]), 1.5)

    def test_reference_builder(self):
        times = np.repeat(np.arange(0, 24, 2), 4)
        reps = np.tile(list("abcd"), 12)
        cols = [f"Exon_WT_ZT{t:02d}.{r}" for t, r in zip(times, reps)]
        y = (3 + 2 * np.cos(2 * np.pi * (times - 8) / 24)) / np.log(2)
        table = pd.DataFrame([y], columns=cols).assign(Gene_Symbol="Dbp")
        ref = harmonic_reference(table, ["DBP", "ARNTL"])
        self.assertEqual(list(ref.gene), ["DBP"])
        self.assertAlmostEqual(ref.peak_zt[0], 8, places=6)
        self.assertAlmostEqual(ref.amplitude_ln[0], 2, places=6)


if __name__ == "__main__":
    unittest.main()
