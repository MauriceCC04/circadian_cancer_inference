"""Independent, bounded regression checks for the scientific controls.

Artificial fixtures only. Mock fits below test information flow and weighting;
the actual autoencoder gradients/optimization are covered in test_model.py.
"""
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd

from census_cyclops import robustness
from census_cyclops.aggregation import equal_group_weights


class RobustnessIndependentReviewTests(unittest.TestCase):
    def test_shared_donor_and_unequal_strata_preserve_both_populations_in_every_fold(self):
        rows = []
        identities = [('shared', 'malignant'), ('shared', 'normal')]
        identities += [(f'm{i}', 'malignant') for i in range(4)] + [('n0', 'normal')]
        for donor, group in identities:
            rows.append({'donor_key': donor,
                         'cell_type': 'malignant cell' if group == 'malignant' else 'basal cell',
                         'normal_pool': group == 'normal'})
        obs = pd.DataFrame(rows)
        mapping, table = robustness.assign_donor_folds(obs, 2, 7)
        self.assertEqual(len(mapping), 6)
        for fold in [0, 1]:
            heldout = table.loc[table.fold.eq(fold)]
            self.assertTrue(heldout.has_normal.any(), f'No normal donor in fold {fold}')
            self.assertTrue(heldout.has_malignant.any(), f'No malignant donor in fold {fold}')
        reordered, _ = robustness.assign_donor_folds(obs.iloc[::-1], 2, 7)
        self.assertEqual(mapping, reordered)

    def test_null_preserves_population_marginals_for_shared_donor(self):
        # Tied depths and interleaved populations expose cross-population mixing.
        obs = pd.DataFrame({'donor_key': ['shared'] * 16,
                            'cell_type': np.tile(['malignant cell', 'basal cell'], 8),
                            'normal_pool': np.tile([False, True], 8),
                            'raw_sum': [100.] * 16})
        x = np.tile([[1., 2.], [100., 200.]], (8, 1))
        shuffled, _ = robustness.shuffle_within_donor_depth(x, obs, 9)
        for _, block in obs.groupby('cell_type'):
            take = block.index.to_numpy()
            np.testing.assert_array_equal(np.sort(x[take], axis=0), np.sort(shuffled[take], axis=0))

    def test_unknown_donors_are_excluded_and_donor_mass_is_equal(self):
        obs = pd.DataFrame({'donor_key': ['', pd.NA, 'a', 'a', 'a', 'b']})
        np.testing.assert_array_equal(robustness.known_donors(obs), [False, False, True, True, True, True])
        labels = obs.loc[robustness.known_donors(obs), 'donor_key']
        weight = equal_group_weights(labels)
        self.assertAlmostEqual(weight[labels.to_numpy() == 'a'].sum(), .5)
        self.assertAlmostEqual(weight[labels.to_numpy() == 'b'].sum(), .5)
        with self.assertRaises(ValueError):
            equal_group_weights(obs.donor_key)

    def test_gene_donor_holdout_excludes_features_from_graph_and_model(self):
        genes = ['held_a', 'held_b', 'train_a', 'train_b']
        rows = []
        for population in ['malignant', 'normal']:
            for donor in range(3):
                for cell in range(5):
                    rows.append({'cell_id': f'{population}:{donor}:{cell}',
                                 'donor_key': f'{population}:{donor}',
                                 'cell_type': 'malignant cell' if population == 'malignant' else 'basal cell',
                                 'normal_pool': population == 'normal', 'raw_sum': 1000.})
        obs = pd.DataFrame(rows)
        x = np.random.default_rng(42).uniform(.1, 3, (len(obs), len(genes)))
        cfg = {'expanded_panel': genes, 'window_genes': genes[:2], 'model': {'seed': 7},
               'robustness': {'heldout_donor_folds': 2},
               'knn': {'k': 2, 'anchor_cap': None, 'seed': 7, 'scope': 'population', 'undersized': 'error'}}
        original_prepare = robustness.prepare_population
        graph_panels, fit_widths, total_population_weights = [], [], []

        def capture_prepare(expression, cells, all_genes, panel, population, stage, config, **kwargs):
            graph_panels.append(tuple(panel))
            return original_prepare(expression, cells, all_genes, panel, population, stage, config, **kwargs)

        def fake_fit(train, config, sample_weight=None):
            fit_widths.append(train.shape[1])
            total_population_weights.append(float(np.sum(sample_weight)))
            predict = lambda values: np.arctan2(values[:, 1], values[:, 0]) % (2*np.pi)
            return SimpleNamespace(phases=predict(train), model=SimpleNamespace(predict=predict))

        def fake_save(result, directory):
            Path(directory).mkdir(parents=True, exist_ok=True)

        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp)
            with patch.object(robustness, 'prepare_population', side_effect=capture_prepare), \
                 patch('census_cyclops.model.fit_cyclops', side_effect=fake_fit), \
                 patch.object(robustness, 'save_fit', side_effect=fake_save):
                scores = robustness.heldout_checks(x, obs, genes, cfg, out, quick=True)
            specifications = list(out.glob('genes_*/heldout_specification.json'))
            self.assertEqual(len(specifications), 4)
            for path in specifications:
                spec = json.loads(path.read_text())
                self.assertFalse(set(spec['heldout_genes']) & set(spec['graph_and_model_training_genes']))
                self.assertFalse(set(spec['training_donors']) & set(spec['test_donors']))
            self.assertEqual(len(scores), 4)
        self.assertEqual(fit_widths, [3, 3, 3, 3])
        self.assertTrue(all(abs(w-1) < 1e-12 for w in total_population_weights))
        self.assertEqual(set(graph_panels), {('held_b', 'train_a', 'train_b'), ('held_a', 'train_a', 'train_b')})


if __name__ == '__main__':
    unittest.main()
