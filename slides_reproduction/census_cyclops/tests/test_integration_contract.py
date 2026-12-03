"""Synthetic checks for cohort/model/downstream integrity boundaries."""
from copy import deepcopy
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from census_cyclops import pipeline
from census_cyclops.downstream import phase_metrics, save_population, weighted_kuiper


class IntegrationContractTests(unittest.TestCase):
    def setUp(self):
        self.cfg = pipeline.load_config()
        self.genes = sorted(set(self.cfg['expanded_panel'] + self.cfg['core_text_sensitivity_panel']
                                + self.cfg['window_genes']))
        self.obs = pd.DataFrame({'cell_id': [f'fixture:{i}' for i in range(6)],
                                 'cell_type': ['basal cell'] * 6, 'normal_pool': [True] * 6,
                                 'dataset_id': ['fixture_dataset'] * 6,
                                 'donor_key': ['fixture_donor'] * 6, 'raw_sum': [10000.] * 6})
        self.x = np.random.default_rng(42).integers(1, 20, (6, len(self.genes))).astype(float)
        self.provenance = {'evidence_kind': 'synthetic_fixture', 'export': {
            'missing_measurement_policy': 'error', 'membership_sha256': 'fixture_membership',
            'files': {'counts.npz': 'fixture_counts'}, 'dropped_genes': []}}

    def fake_fit(self, invalid=False):
        phase = (np.arange(6) + .5) * 2 * np.pi / 6
        valid = np.ones(6, dtype=bool)
        radius = np.ones(6)
        latent = np.column_stack([np.cos(phase), np.sin(phase)])
        if invalid:
            phase[0], radius[0], valid[0] = np.nan, 0., False
        return SimpleNamespace(phases=phase, phase_valid_mask=valid, latent_radius=radius,
                               latent=latent, diagnostics={'fixture_only': True},
                               history=pd.DataFrame({'loss': [1.]}),
                               model=SimpleNamespace(save=lambda path: np.savez_compressed(path, fixture=np.ones(1))))

    @staticmethod
    def fake_population(directory, **kwargs):
        metrics = phase_metrics(kwargs['angles'])
        pipeline.write_json(Path(directory) / 'phase_metrics.json', metrics)
        return metrics

    def test_code_identity_covers_six_scientific_modules(self):
        fingerprint = pipeline.implementation_fingerprint()
        self.assertEqual(set(fingerprint), {'model.py', 'circular.py', 'cohort.py', 'aggregation.py',
                                            'downstream.py', 'pipeline.py'})
        self.assertTrue(all(len(digest) == 64 and int(digest, 16) >= 0 for digest in fingerprint.values()))

    def test_availability_rule_is_explicit_bound_to_export_and_preserves_intended_panel(self):
        missing = 'CLOCK'
        genes = [gene for gene in self.genes if gene != missing]
        with self.assertRaisesRegex(ValueError, 'Strict declared panels'):
            pipeline.validate_feature_availability(self.cfg, genes, self.provenance)
        cfg, provenance = deepcopy(self.cfg), deepcopy(self.provenance)
        cfg.update(feature_availability_mode='common_measured_feature_intersection',
                   unavailable_exported_features=[missing],
                   availability_export_membership_sha256='fixture_membership',
                   availability_export_counts_sha256='fixture_counts')
        provenance['export'].update(missing_measurement_policy='drop-features', dropped_genes=[missing])
        status = pipeline.validate_feature_availability(cfg, genes, provenance)
        self.assertEqual(status['unavailable_window_genes'], [missing])
        x = self.x[:, [self.genes.index(gene) for gene in genes]]
        prepared = pipeline.prepare_population(x, self.obs, genes, cfg['core_panel'], 'basal',
                                               'core_single_cell', cfg)
        self.assertEqual(prepared['diagnostics']['intended_training_panel'], self.cfg['core_panel'])
        self.assertEqual(prepared['diagnostics']['unavailable_training_genes'], [missing])
        self.assertNotIn(missing, prepared['panel'])
        self.assertEqual(prepared['X'][:, prepared['columns']].shape[1], 16)
        wrong = deepcopy(cfg)
        wrong['availability_export_counts_sha256'] = 'another_export'
        with self.assertRaisesRegex(ValueError, 'another count matrix'):
            pipeline.validate_feature_availability(wrong, genes, provenance)
        provenance['export']['dropped_genes'] = []
        with self.assertRaisesRegex(ValueError, 'lack frozen exporter provenance'):
            pipeline.validate_feature_availability(cfg, genes, provenance)

    def test_tied_weighted_cdf_is_order_rotation_and_mass_splitting_invariant(self):
        a = np.array([.2, .2, 1.4, 4.7, 4.7])
        w = np.array([1., 3., 2., 2., 4.])
        target = weighted_kuiper(a, w)
        self.assertAlmostEqual(target, weighted_kuiper([.2, 1.4, 4.7], [4., 2., 6.]), places=12)
        self.assertAlmostEqual(target, weighted_kuiper(a[::-1], w[::-1]), places=12)
        self.assertAlmostEqual(target, weighted_kuiper(a + 5.3, w), places=12)

    def test_success_resume_tamper_and_failed_rerun_have_honest_status(self):
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp)
            directory = out / 'core_single_cell' / 'basal'
            with patch('census_cyclops.cohort.load_frozen', return_value=(self.obs, self.x, self.genes, self.provenance)), \
                 patch.object(pipeline, 'save_population', side_effect=self.fake_population), \
                 patch.object(pipeline, 'summarize_stage'), \
                 patch.object(pipeline, 'fit_prepared', return_value=self.fake_fit()) as fit:
                state = pipeline.run('fixture', out, stages=['core_single_cell'], populations=['basal'], allow_synthetic=True)
                self.assertEqual(state['status'], 'synthetic_pipeline_executed')
                complete = json.loads((directory / 'fit_complete.json').read_text())
                spec = json.loads((directory / 'fit_specification.json').read_text())
                self.assertEqual(state['code_fingerprint'], complete['code_fingerprint'])
                self.assertEqual(state['code_fingerprint'], spec['code_fingerprint'])
                self.assertIn('latent_phase_diagnostics.npz', complete['output_sha256'])
                with np.load(directory / 'latent_phase_diagnostics.npz') as data:
                    np.testing.assert_array_equal(data['phase_valid_mask'], np.ones(6, dtype=bool))
                    np.testing.assert_array_equal(data['latent_radius'], np.ones(6))
                pipeline.write_json(directory / 'blocked.json', {'stale': True})
                state = pipeline.run('fixture', out, stages=['core_single_cell'], populations=['basal'], allow_synthetic=True, resume=True)
                self.assertEqual(fit.call_count, 1)
                self.assertTrue(state['completed'][0]['resumed'])
                self.assertFalse((directory / 'blocked.json').exists())
                changed = dict(state['code_fingerprint'], **{'model.py': '0' * 64})
                with patch.object(pipeline, 'implementation_fingerprint', return_value=changed):
                    with self.assertRaisesRegex(ValueError, 'scientific code changed'):
                        pipeline.run('fixture', out, resume=True)
                (directory / 'model.npz').write_bytes(b'substituted model')
                with self.assertRaisesRegex(ValueError, 'output missing/altered'):
                    pipeline.run('fixture', out, stages=['core_single_cell'], populations=['basal'], allow_synthetic=True, resume=True)
                self.assertEqual(json.loads((out / 'run_status.json').read_text())['status'], 'blocked_incompatible_resume')
                fit.side_effect = ValueError('synthetic forced model failure')
                state = pipeline.run('fixture', out, stages=['core_single_cell'], populations=['basal'], allow_synthetic=True)
                self.assertEqual(state['status'], 'synthetic_pipeline_blocked_no_populations_executed')
                self.assertFalse(state['completed'])
                self.assertFalse((directory / 'fit_complete.json').exists())
                self.assertTrue((directory / 'blocked.json').exists())

    def test_invalid_model_coordinate_saves_diagnostic_and_blocks_downstream(self):
        with tempfile.TemporaryDirectory() as temp:
            with patch('census_cyclops.cohort.load_frozen', return_value=(self.obs, self.x, self.genes, self.provenance)), \
                 patch.object(pipeline, 'fit_prepared', return_value=self.fake_fit(invalid=True)), \
                 patch.object(pipeline, 'save_population') as downstream:
                state = pipeline.run('fixture', temp, stages=['core_single_cell'], populations=['basal'], allow_synthetic=True)
            downstream.assert_not_called()
            self.assertEqual(state['status'], 'synthetic_pipeline_blocked_no_populations_executed')
            self.assertTrue((Path(temp) / 'core_single_cell/basal/latent_phase_diagnostics.npz').exists())

    def test_incomplete_windows_remain_21_named_genes_and_all_curves_are_saved(self):
        genes = [f'g{i}' for i in range(20)]
        window_genes = genes + ['unavailable_gene']
        phases = np.linspace(.1, .6, 40)
        expression = 3 + np.cos(phases[:, None] + np.arange(20)[None, :])
        obs = pd.DataFrame({'cell_id': [f'fixture:{i}' for i in range(40)]})
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp)
            metrics = save_population(directory, expression=expression, obs=obs, angles=phases,
                                      genes=genes, window_genes=window_genes, training_genes=genes[:10],
                                      title='Contract test fixture', evidence_kind='synthetic', config=self.cfg['downstream'])
            self.assertGreater(metrics['polar_radial_max'], metrics['mean_resultant_length_R'])
            windows = pd.read_csv(directory / 'high_expression_windows_21_genes.tsv', sep='\t')
            self.assertEqual(set(windows.gene), set(window_genes))
            self.assertEqual(windows.loc[windows.gene.eq('unavailable_gene'), 'status'].iloc[0],
                             'unavailable_gene_no_inferred_window')
            self.assertEqual(metrics['window_analysis_status'], 'incomplete_unavailable_genes')
            curves = pd.read_csv(directory / 'expression_trajectories.tsv.gz', sep='\t')
            self.assertEqual(set(curves.gene), set(genes))
            self.assertIn('smoothed_mean_log1p_CP10K', curves)
            self.assertTrue((directory / 'all_gene_expression_trajectories.png').is_file())
            self.assertTrue((directory / 'all_gene_row_normalized_heatmap.png').is_file())
            bad = directory / 'invalid'
            phases[0] = np.nan
            with self.assertRaisesRegex(ValueError, 'Phases must be finite'):
                save_population(bad, expression=expression, obs=obs, angles=phases,
                                genes=genes, window_genes=window_genes, title='Invalid fixture',
                                evidence_kind='synthetic', config=self.cfg['downstream'])
            self.assertFalse((bad / 'phases.tsv.gz').exists())


if __name__ == '__main__':
    unittest.main()
