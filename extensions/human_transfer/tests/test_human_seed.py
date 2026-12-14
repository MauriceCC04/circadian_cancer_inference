import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import human_data  # noqa: E402
import human_seed as hs  # noqa: E402


class TestHumanSeed(unittest.TestCase):
    def test_clock_seed_reads_time_without_clock_genes(self):
        t = human_data.synthetic(seed=5)["muscle"]
        folds, selected, cand = hs.run_tissue(t, "raw", ["clock_seed"], seed=1, slides_epochs=10,
                                              min_expression_quantile=0.0)
        self.assertTrue(all(f["clock_in_readout"] == 0 for f in folds))
        self.assertFalse(set(selected_gene["gene"] for selected_gene in selected) & hs.HELD_OUT_CLOCK)
        summary, per = hs.score(t, folds, permutations=19, seed=1)
        self.assertLess(summary.mae_hours.iloc[0], 1.5)
        self.assertEqual(summary.permutation_p.iloc[0], 0.05)

    def test_orientation_recovers_reflection_and_rotation(self):
        hours = np.array([0, 6, 12, 18, 3.0])
        theta = (-(hours * np.pi / 12) + 1.0) % (2 * np.pi)
        sign, rot = hs.orient(theta, hours)
        self.assertEqual(sign, -1)
        np.testing.assert_allclose(hs.circ_err(hs.to_hours(theta, sign, rot), hours), 0, atol=1e-9)


if __name__ == "__main__":
    unittest.main()
