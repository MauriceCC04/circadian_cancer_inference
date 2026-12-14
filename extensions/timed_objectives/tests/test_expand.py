import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

import anchored  # noqa: E402
import cells  # noqa: E402
import expand  # noqa: E402


def wide_reference(n, seed=7):
    peaks = cells.synthetic_rhythmic_peaks(seed, n)
    return pd.DataFrame(dict(gene=[f"RHY{i}" for i in range(n)], a_ln=0.8 * np.cos(2 * np.pi * peaks / 24),
                             b_ln=0.8 * np.sin(2 * np.pi * peaks / 24), amplitude_ln=0.8, peak_zt=peaks, partial_r2=1.0))


class Expand(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = cells.synthetic(cells_per_mouse=100, n_noise=80, n_axis=40, n_rhythmic=60)
        cls.clock = anchored.synthetic_reference()
        cls.wide = wide_reference(60)

    def test_extra_rhythmic_genes_leave_default_cells_unchanged(self):
        plain = cells.synthetic(cells_per_mouse=100, n_noise=80, n_axis=40)
        self.assertEqual((plain.counts != self.data.counts[:, :plain.counts.shape[1]]).nnz, 0)

    def test_harmonic_fit_recovers_coefficients(self):
        theta = np.linspace(0, 2 * np.pi, 9, endpoint=False)
        x = np.column_stack([2 + 0.5 * np.cos(theta) - 0.3 * np.sin(theta), np.full(9, 1.0)])
        level, a, b, r2 = expand.harmonic_fit(x, theta)
        np.testing.assert_allclose([level[0], a[0], b[0], r2[0]], [2, 0.5, -0.3, 1], atol=1e-9)
        self.assertEqual(r2[1], 0.0)  # constant gene: nothing to explain

    def test_anchor_expand_reads_time_from_genes_outside_the_anchor_panel(self):
        summary, folds, genes, per_mouse = expand.anchor_expand(
            self.data, self.clock, self.wide, sizes=(20,), min_count=5, permutations=99, random_sets=5)
        row = summary.set_index("variant").loc["learned_top20"]
        self.assertLess(row.heldout_abs_mae_hours, 1.5)
        self.assertFalse(set(genes.gene) & set(self.clock.gene))
        self.assertGreater(folds.share_rhythmic_in_reference.mean(), 0.9)
        self.assertGreater(folds.share_rhythmic_in_reference.mean(), folds.candidate_base_rate.mean())
        self.assertLess(folds.median_peak_gap_vs_reference_hours.mean(), 1.0)
        self.assertEqual(len(per_mouse), 10)

    def test_panel_size_runs_every_unit(self):
        table = expand.panel_size(self.data, self.clock, self.wide, sizes=(30,), k=10, permutations=9)
        self.assertEqual(set(table.panel), {"clock", "top30"})
        self.assertEqual(set(table.unit), set(anchored.UNITS))
        best = table[(table.panel == "top30") & (table.scenario == "balanced") & (table.unit == "pseudobulk")]
        self.assertLess(best.abs_mae_hours.min(), 1.0)


if __name__ == "__main__":
    unittest.main()
