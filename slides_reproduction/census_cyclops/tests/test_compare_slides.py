"""Schema-only reader regression; constructed metadata are not biological data."""

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from census_cyclops.compare_slides import DEFAULT_SPEC, biological_comparison, target_window_summary
from census_cyclops.pipeline import configuration_hash, implementation_fingerprint, _output_hashes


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
        provenance = {'schema_test_only': True, 'freeze': {'membership_sha256': 'fixture-membership'}}
        common = {'stage': 'expanded_minibulk', 'population': 'malignant',
                  'evidence_kind': 'biological', 'code_fingerprint': fingerprint,
                  'analysis_configuration_sha256': config_sha,
                  'census_input_provenance': provenance}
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
                     'failed': [], 'window_analysis_status': 'incomplete_unavailable_genes',
                     'census_input_provenance': provenance}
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
            # A tiny schema fixture stands in for a binary file named by the
            # completion record. It is not a biological model or execution.
            np.savez_compressed(population / 'latent_phase_diagnostics.npz',
                                fixture_only=np.array([1, 2]))
            completion = {**common, 'status': 'executed', 'output_sha256': _output_hashes(population)}
            (population / 'fit_complete.json').write_text(json.dumps(completion))
            result = biological_comparison(root, out, kuiper, density, windows)
            self.assertTrue(result['completion_time_output_hashes_verified'])
            self.assertTrue(result['fit_cohort_provenance_matches_run'])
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

            # A change in the reported numerical result must be rejected even
            # when code/configuration fingerprints still match the run.
            for name in ['phase_metrics.json', 'high_expression_windows_21_genes.tsv']:
                path = population / name
                original = path.read_bytes()
                path.write_bytes(original + b'\n')
                with self.assertRaisesRegex(ValueError, 'missing/altered'):
                    biological_comparison(root, out, kuiper, density, windows)
                path.write_bytes(original)

            # A small audit ZIP may omit large binary outputs while retaining
            # their original hashes. Such an archive is not a fully verified
            # biological comparison, even if all metrics and windows remain.
            binary = population / 'latent_phase_diagnostics.npz'
            original_binary = binary.read_bytes()
            binary.unlink()
            with self.assertRaisesRegex(ValueError, 'missing/altered'):
                biological_comparison(root, out, kuiper, density, windows)
            binary.write_bytes(original_binary)

            wrong_config = {**completion, 'analysis_configuration_sha256': 'different'}
            (population / 'fit_complete.json').write_text(json.dumps(wrong_config))
            with self.assertRaisesRegex(ValueError, 'Incomplete or incompatible'):
                biological_comparison(root, out, kuiper, density, windows)
            (population / 'fit_complete.json').write_text(json.dumps(completion))

            for unsafe in ['../outside.json', str(root / 'outside.json')]:
                with self.subTest(unsafe_manifest_path=unsafe):
                    unsafe_completion = {**completion, 'output_sha256': {
                        **completion['output_sha256'], unsafe: 'unused'}}
                    (population / 'fit_complete.json').write_text(json.dumps(unsafe_completion))
                    with self.assertRaisesRegex(ValueError, 'Unsafe output-manifest path'):
                        biological_comparison(root, out, kuiper, density, windows)
            (population / 'fit_complete.json').write_text(json.dumps(completion))

            external = root / 'outside.json'
            external.write_text('{}')
            link = population / 'outside-link'
            link.symlink_to(external)
            unsafe_completion = {**completion, 'output_sha256': {
                **completion['output_sha256'], link.name: 'unused'}}
            (population / 'fit_complete.json').write_text(json.dumps(unsafe_completion))
            with self.assertRaisesRegex(ValueError, 'leaves population directory'):
                biological_comparison(root, out, kuiper, density, windows)
            link.unlink()
            (population / 'fit_complete.json').write_text(json.dumps(completion))

            incomplete = {**completion, 'output_sha256': {
                name: value for name, value in completion['output_sha256'].items()
                if name != 'phase_metrics.json'}}
            (population / 'fit_complete.json').write_text(json.dumps(incomplete))
            with self.assertRaisesRegex(ValueError, 'lacks required output hashes'):
                biological_comparison(root, out, kuiper, density, windows)
            (population / 'fit_complete.json').write_text(json.dumps(completion))

            changed_spec = {**common, 'census_input_provenance': {'another_cohort': True}}
            (population / 'fit_specification.json').write_text(json.dumps(changed_spec))
            completion['output_sha256'] = _output_hashes(population)
            (population / 'fit_complete.json').write_text(json.dumps(completion))
            with self.assertRaisesRegex(ValueError, 'different frozen cohort'):
                biological_comparison(root, out, kuiper, density, windows)


if __name__ == '__main__':
    unittest.main()
