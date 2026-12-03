import unittest
import numpy as np
import pandas as pd

from census_cyclops.aggregation import aggregate, normalize_counts, stable_indices


class AggregationTests(unittest.TestCase):
    def test_whole_library_denominator(self):
        x = normalize_counts([[2., 3.]], [100.])
        np.testing.assert_allclose(x, np.log1p([[200., 300.]]))
        with self.assertRaises(ValueError):
            normalize_counts([[2., 3.]], [4.])

    def test_anchor_identity_not_other_population_or_order(self):
        ids = np.array([f"malignant-{i:04}" for i in range(1000)])
        expected = set(ids[stable_indices(ids, 500, 7)])
        reverse = ids[::-1]
        self.assertEqual(expected, set(reverse[stable_indices(reverse, 500, 7)]))
        self.assertEqual(500, len(expected))

    def test_cosine_neighbors_hand_calculation(self):
        x = np.array([[1., 0.], [2., .1], [0., 1.], [.1, 2.]])
        obs = pd.DataFrame({'cell_id': ['a', 'b', 'c', 'd'], 'donor_key': ['d1','d1','d2','d2']})
        result = aggregate(x, obs, [0, 1], k=2, anchor_cap=None, query_chunk=1, reference_chunk=2)
        np.testing.assert_array_equal(result.neighbors, [[0, 1], [1, 0], [2, 3], [3, 2]])
        np.testing.assert_allclose(result.expression[:2], np.repeat(x[:2].mean(0)[None], 2, axis=0))

    def test_donor_restriction_and_identity(self):
        x = np.array([[1.,0.], [0.,1.], [1.,0.], [0.,1.]])
        obs = pd.DataFrame({'cell_id':['a','b','c','d'], 'donor_key':['d1','d1','d2','d2']})
        r = aggregate(x, obs, [0,1], k=2, scope='donor', anchor_cap=None)
        self.assertEqual(0., r.diagnostics['cross_donor_member_fraction_mean'])
        self.assertEqual(2, r.diagnostics['unique_neighbor_sets'])
        self.assertEqual(1, r.diagnostics['unique_averaged_profiles'])

    def test_undersized_requires_explicit_degenerate_sensitivity(self):
        obs = pd.DataFrame({'cell_id':['a','b','c']})
        x = np.array([[1.,0.], [0.,1.], [1.,1.]])
        with self.assertRaises(ValueError):
            aggregate(x, obs, [0,1], k=50)
        r = aggregate(x, obs, [0,1], k=50, undersized='reduce')
        self.assertEqual(1, r.diagnostics['unique_averaged_profiles'])
        self.assertEqual(3, r.diagnostics['effective_k_min'])
        self.assertEqual(3, len(r.obs))
        self.assertTrue(r.diagnostics['support_weight_effective_cells_is_not_biological_sample_size'])

    def test_zero_panel_and_unknown_scope(self):
        obs = pd.DataFrame({'cell_id':['a','b','c'], 'donor_key':['d1','','d2']})
        x = np.array([[1.,0.], [0.,1.], [0.,0.]])
        r = aggregate(x, obs, [0,1], k=2)
        self.assertEqual(['c'], r.diagnostics['zero_panel_excluded_ids'])
        with self.assertRaises(ValueError):
            aggregate(x, obs, [0,1], k=1, scope='donor')


if __name__ == '__main__':
    unittest.main()
