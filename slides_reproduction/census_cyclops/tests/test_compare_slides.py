"""Schema-only reader regression; constructed metadata are not biological data."""

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from census_cyclops.compare_slides import DEFAULT_SPEC, biological_comparison, target_window_summary
from census_cyclops.pipeline import configuration_hash, implementation_fingerprint


class ComparisonReaderTests(unittest.TestCase):
    def test_incomplete_windows_preserve_unavailable_gene_without_zero_span_difference(self):
        # This temporary metadata fixture tests acceptance/status handling only.
        # No expression, fitted phases or claimed biological execution are used.
        kuiper = pd.read_csv(DEFAULT_SPEC / 'slide23_kuiper_targets.tsv', sep='\t')
        density = pd.read_csv(DEFAULT_SPEC / 'slide22_density_targets.tsv', sep='\t')
        windows = target_window_summary(pd.read_csv(DEFAULT_SPEC / 'slide25_window_targets_approx.tsv', sep='\t'))
        fingerprint = implementation_fingerprint()
        config = {}
        config_sha = configuration_hash(config)
        common = {'stage': 'expanded_minibulk', 'population': 'malignant',
                  'evidence_kind': 'biological', 'code_fingerprint': fingerprint,
                  'analysis_configuration_sha256': config_sha}
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            population = root / 'expanded_minibulk' / 'malignant'
            population.mkdir(parents=True)
            out = root / 'comparison'
            out.mkdir()
            state = {'evidence_kind': 'biological', 'code_fingerprint': fingerprint,
                     'analysis_configuration_sha256': config_sha,
                     'status': 'executed_approximate_reconstruction_incomplete_windows',
                     'completed': [{'stage': 'expanded_minibulk', 'population': 'malignant'}],
                     'failed': [], 'window_analysis_status': 'incomplete_unavailable_genes'}
            (root / 'run_status.json').write_text(json.dumps(state))
            (root / 'analysis_config_frozen.json').write_text(json.dumps(config))
            (population / 'fit_specification.json').write_text(json.dumps(common))
            (population / 'fit_complete.json').write_text(json.dumps({**common, 'status': 'executed'}))
            metrics = {'evidence_kind': 'biological', 'observations': 100, 'kuiper_V': .1,
                       'histogram_max_density_per_radian': .3,
                       'von_mises_max_density_per_radian': .25, 'density_bins': 36,
                       'von_mises_kappa': 8, 'mean_resultant_length_R': .1}
            (population / 'phase_metrics.json').write_text(json.dumps(metrics))
            rows = []
            for gene in windows[windows.population == 'malignant'].gene:
                available = gene != 'RORB'
                rows.append({'gene': gene, 'status': 'relative_high_expression_window' if available else 'unavailable_gene_no_inferred_window',
                             'start_rad': 0. if available else np.nan,
                             'span_relative_24': 4. if available else 0.,
                             'in_exported_gene_panel': available, 'threshold': .75})
            pd.DataFrame(rows).to_csv(population / 'high_expression_windows_21_genes.tsv', sep='\t', index=False)
            result = biological_comparison(root, out, kuiper, density, windows)
            comparison = pd.read_csv(out / 'biological_21_gene_window_summary_comparison.tsv', sep='\t')
            unavailable = comparison[comparison.gene == 'RORB'].iloc[0]
            self.assertEqual(len(comparison), 21)
            self.assertEqual(result['window_rows_with_defined_comparable_summaries'], 20)
            self.assertEqual(result['window_rows_unavailable_not_compared'], 1)
            self.assertEqual(unavailable.comparison_status, 'feature_unavailable_not_compared')
            self.assertEqual(unavailable.reconstructed_profile_status, 'unavailable_gene_no_inferred_window')
            for field in ['reconstructed_total_span_relative24', 'reconstructed_circular_component_count',
                          'total_span_difference_relative24', 'circular_component_count_difference']:
                self.assertTrue(pd.isna(unavailable[field]), field)


if __name__ == '__main__':
    unittest.main()
