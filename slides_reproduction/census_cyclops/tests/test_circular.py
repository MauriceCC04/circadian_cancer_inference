"""Circular formulas checked analytically and against synthetic uniform draws."""

import unittest
import numpy as np

from census_cyclops.circular import (
    circular_summary, kuiper_mc_pvalue, kuiper_pvalue, kuiper_statistic,
    phase_histogram, von_mises_density,
)


class CircularTests(unittest.TestCase):
    def test_known_constant_and_evenly_spaced_circle(self):
        self.assertAlmostEqual(kuiper_statistic(np.zeros(10)), 1)
        summary = circular_summary(np.zeros(10))
        self.assertEqual(summary['mean_resultant_length_R'], 1)
        angles = np.arange(10) * 2 * np.pi / 10
        self.assertAlmostEqual(kuiper_statistic(angles), .1)
        self.assertLess(circular_summary(angles)['mean_resultant_length_R'], 1e-12)
        self.assertTrue(np.isnan(circular_summary(angles)['mean_direction_rad']))

    def test_kuiper_rotation_invariance_and_weighted_replication(self):
        angles = np.array([0., .1, 1.4, 2.2, 2.2, 4.1])
        for rotation in [.01, .8, 4., 7.]:
            self.assertAlmostEqual(kuiper_statistic(angles), kuiper_statistic(angles + rotation), places=12)
        weights = np.array([1, 2, 1, 3, 0, 2])
        self.assertAlmostEqual(kuiper_statistic(angles, weights), kuiper_statistic(np.repeat(angles, weights)), places=12)

    def test_slide_values_correct_finite_n_formula(self):
        self.assertAlmostEqual(kuiper_pvalue(.0532, 734), .21754590693898493, places=12)
        self.assertAlmostEqual(kuiper_pvalue(.0422, 670), .6776431047086198, places=12)

    def test_two_point_exact_tail_and_support(self):
        for v in [.51, .6, .75, .99]:
            self.assertAlmostEqual(kuiper_pvalue(v, 2), 2 * (1 - v), places=12)
        for n in [2, 3, 10, 1000, 10000]:
            self.assertEqual(kuiper_pvalue(1 / n, n), 1)
            self.assertEqual(kuiper_pvalue(1., n), 0)
            values = np.array([kuiper_pvalue(v, n) for v in np.linspace(1 / n, 1, 100)])
            self.assertTrue(np.isfinite(values).all())
            self.assertTrue((values >= 0).all() and (values <= 1).all())
            self.assertLessEqual(np.max(np.diff(values)), 2e-3)

    def test_finite_n_branches_against_uniform_simulation(self):
        for n, v in [(5, .47), (5, .7), (10, .25), (30, .3)]:
            simulated = kuiper_mc_pvalue(v, n, replicates=20000, seed=100 + n)['p_plus1']
            self.assertAlmostEqual(kuiper_pvalue(v, n), simulated, delta=.015)

    def test_density_normalization_and_rotation_of_kde_maximum(self):
        a = np.array([0., .1, 2., 2.7, 5.])
        edges, density = phase_histogram(a, bins=24)
        self.assertAlmostEqual(np.sum(density * np.diff(edges)), 1)
        grid, density = von_mises_density(a, kappa=4)
        self.assertAlmostEqual(density.mean() * 2 * np.pi, 1, places=10)
        _, rotated = von_mises_density(a + 2 * np.pi / 360, kappa=4)
        self.assertAlmostEqual(density.max(), rotated.max(), places=12)


if __name__ == '__main__':
    unittest.main()
