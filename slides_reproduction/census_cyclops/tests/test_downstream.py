import unittest
import numpy as np
from census_cyclops.downstream import high_expression_windows, trajectories, phase_density, weighted_kuiper


class DownstreamTests(unittest.TestCase):
    def test_density_integrates_and_kuiper_rotation_invariant(self):
        a = np.arange(100) * 2*np.pi/100
        hist, kde = phase_density(a)
        self.assertAlmostEqual(1., hist.probability_mass.sum())
        self.assertAlmostEqual(1., kde.von_mises_density_per_radian.mean()*2*np.pi, places=10)
        self.assertAlmostEqual(.01, weighted_kuiper(a), places=10)
        self.assertAlmostEqual(weighted_kuiper(a), weighted_kuiper(a+1.93), places=10)
        self.assertAlmostEqual(1., weighted_kuiper(np.zeros(20)))

    def test_weighted_kuiper_matches_repeated_rows(self):
        a = np.array([.1,1.,2.,5.])
        repeats = np.array([1,2,3,4])
        self.assertAlmostEqual(weighted_kuiper(a,repeats), weighted_kuiper(np.repeat(a,repeats)))

    def test_rows_are_relative_not_amplitudes(self):
        a = (np.arange(36)+.5)*2*np.pi/36
        x = np.column_stack([3+np.cos(a), 30+10*np.cos(a), np.ones(36)])
        frame, row, status = trajectories(x,a,['A','B','constant'],smoothing_sigma_bins=0)
        np.testing.assert_allclose(row[0], row[1], atol=1e-14)
        self.assertTrue(np.isnan(row[2]).all())
        self.assertEqual('constant_profile_no_window',status[2])
        self.assertFalse(np.allclose(frame[frame.gene=='A'].mean_log1p_CP10K,
                                     frame[frame.gene=='B'].mean_log1p_CP10K))

    def test_all_21_genes_and_wraparound_segments(self):
        values = np.zeros((21,12))
        values[:,[10,11,0,1]] = 1.
        values[1] = np.nan
        genes=[f'g{i}' for i in range(21)]
        windows=high_expression_windows(values,genes,threshold=.75)
        self.assertEqual(set(genes),set(windows.gene))
        w=windows[windows.gene=='g0'].iloc[0]
        self.assertTrue(w.wraps_zero)
        self.assertEqual(20.,w.start_relative_24)
        self.assertEqual(4.,w.end_relative_24)
        self.assertEqual(8.,w.span_relative_24)
        self.assertEqual(0,windows[windows.gene=='g1'].iloc[0].segment)


if __name__ == '__main__':
    unittest.main()
