import argparse
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import attribution as at  # noqa: E402
import sc_pilot as sp  # noqa: E402


def synthetic_fold():
    args = argparse.Namespace(source="synthetic", archive=None, reference=None, cap=0, n_ref=100, k=50, seed=20261203)
    data, ref, zt_of, rows, mouse, mice, exclude = at.prepare(args)
    return at.Fold(data, ref, rows, mouse, mice[0], exclude, args), mice, zt_of.loc[mice].to_numpy(float)


class TestAttribution(unittest.TestCase):
    def test_pseudobulk_arms_order_mice(self):
        fold, mice, zt = synthetic_fold()
        yb, sb = at.pseudobulk(fold, mice, fold.y100)
        a, b = fold.ab(fold.genes100)
        nb = at.post_mean(at.NBArm(a, b).fit(yb, sb, np.random.default_rng(0)).post(yb, sb)) * sp.H
        xb = np.log1p(1e4 * yb / sb[:, None])
        ga = at.post_mean(at.GaussRef(a, b).fit(xb).post(xb)) * sp.H
        self.assertLess(np.abs(sp.wrap_h(nb - zt)).mean(), 1.0)
        self.assertLess(np.abs(sp.wrap_h(ga - zt)).mean(), 2.0)

    def test_shuffled_reference_keeps_amplitude(self):
        fold, _, _ = synthetic_fold()
        genes = fold.genes100
        phase = dict(zip(genes, np.random.default_rng(1).uniform(0, 2 * np.pi, len(genes))))
        a0, b0 = fold.ab(genes)
        a1, b1 = fold.ab(genes, phase)
        np.testing.assert_allclose(np.hypot(a0, b0), np.hypot(a1, b1))
        self.assertGreater(np.abs(np.angle(np.exp(1j * (np.arctan2(b1, a1) - np.arctan2(b0, a0))))).mean(), 1.0)


if __name__ == "__main__":
    unittest.main()
