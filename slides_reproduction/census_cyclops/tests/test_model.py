"""Mathematical/optimization tests on synthetic arrays; no biological execution."""

import tempfile
from pathlib import Path
import unittest

import numpy as np

from census_cyclops.model import (
    CircularAutoencoder, _initialize, fit_cyclops, loss_and_gradients,
    uniformity_loss_gradient, unit_circle,
)


class ModelTests(unittest.TestCase):
    def test_complete_weighted_objective_gradient_finite_differences(self):
        rng = np.random.default_rng(42)
        x = rng.normal(size=(8, 4))
        params = _initialize(4, rng)
        weights = np.array([1., 2., 3., 1., 1., 0., 1., 2.])
        _, analytic, _ = loss_and_gradients(params, x, weights, uniformity_weight=.3)
        for name, value in params.items():
            for index in np.ndindex(value.shape):
                original = value[index]
                value[index] = original + 1e-6
                plus = loss_and_gradients(params, x, weights, uniformity_weight=.3)[0]
                value[index] = original - 1e-6
                minus = loss_and_gradients(params, x, weights, uniformity_weight=.3)[0]
                value[index] = original
                self.assertAlmostEqual((plus - minus) / 2e-6, analytic[name][index], delta=2e-6)

    def test_unit_circle_and_explicit_degenerate_radius(self):
        z, radius, safe = unit_circle(np.array([[3., 4.], [0., 0.], [1e-12, 0.]]))
        np.testing.assert_allclose(np.linalg.norm(z, axis=1), 1)
        np.testing.assert_array_equal(safe, [True, False, False])
        np.testing.assert_allclose(z[1:], [[1, 0], [1, 0]])

    def test_uniformity_is_off_diagonal_pair_kernel(self):
        a = np.array([0., .3, 1., 2., 4.])
        z = np.column_stack([np.cos(a), np.sin(a)])
        weights = np.array([1, 2, 0, 3, 1.])
        value, gradient = uniformity_loss_gradient(z, 2, weights)
        numerator, denominator = 0., 0.
        for i in range(len(z)):
            for j in range(i + 1, len(z)):
                mass = weights[i] * weights[j]
                numerator += mass * np.exp(-2 * np.sum((z[i] - z[j])**2))
                denominator += mass
        self.assertAlmostEqual(value, np.log(numerator / denominator), places=13)
        np.testing.assert_allclose(gradient[2], 0)
        collapsed, collapsed_gradient = uniformity_loss_gradient(np.tile([1., 0.], (5, 1)))
        self.assertAlmostEqual(collapsed, 0)
        np.testing.assert_allclose(collapsed_gradient, 0)
        self.assertLess(value, collapsed)

    def test_objective_rotation_invariance(self):
        rng = np.random.default_rng(18)
        x = rng.normal(size=(12, 3))
        params = _initialize(3, rng)
        rotation = np.array([[np.cos(.7), -np.sin(.7)], [np.sin(.7), np.cos(.7)]])
        altered = {name: value.copy() for name, value in params.items()}
        altered['encoder_weight'] = params['encoder_weight'] @ rotation
        altered['encoder_bias'] = params['encoder_bias'] @ rotation
        altered['decoder_weight'] = rotation.T @ params['decoder_weight']
        self.assertAlmostEqual(loss_and_gradients(params, x)[0], loss_and_gradients(altered, x)[0], places=12)

    def test_circle_optimization_recovers_known_synthetic_order(self):
        a = np.linspace(0, 2 * np.pi, 100, endpoint=False)
        x = np.column_stack([np.cos(a + phase) for phase in [0, .5, 1.3, 2.4, 4.]])
        result = fit_cyclops(x, {'epochs': 220, 'restarts': 1, 'batch_size': 100})
        z, truth = np.exp(1j * result.phases), np.exp(1j * a)
        agreement = max(abs(np.mean(z * truth.conjugate())), abs(np.mean(z * truth)))
        self.assertGreater(agreement, .98)
        self.assertLess(result.diagnostics['full_training_reconstruction_loss'], .03)
        self.assertLess(result.history.iloc[-1].total_loss, result.history.iloc[0].total_loss)
        np.testing.assert_allclose(np.linalg.norm(result.latent, axis=1), 1, atol=1e-12)

    def test_prediction_uses_training_preprocessing_and_reload(self):
        rng = np.random.default_rng(7)
        x = rng.normal(size=(35, 4))
        result = fit_cyclops(x, {'epochs': 15, 'restarts': 1, 'batch_size': 16})
        one = result.model.predict(x[:1])
        together = result.model.predict(np.vstack([x[:1], rng.normal(100, 8, (10, 4))]))
        np.testing.assert_allclose(one, together[:1], atol=1e-12)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'model.npz'
            result.model.save(path)
            loaded = CircularAutoencoder.load(path)
            np.testing.assert_allclose(loaded.predict(x), result.phases, atol=1e-12)
            np.testing.assert_array_equal(loaded.active_features, result.model.active_features)

    def test_zero_weight_rows_cannot_influence_fitting_or_preprocessing(self):
        rng = np.random.default_rng(2)
        x = rng.normal(size=(30, 3))
        settings = {'epochs': 20, 'restarts': 1, 'batch_size': 16}
        baseline = fit_cyclops(x, settings)
        extra = np.vstack([x, [1e6, -1e6, 1e6]])
        augmented = fit_cyclops(extra, settings, np.r_[np.ones(30), 0.])
        np.testing.assert_allclose(augmented.phases[:30], baseline.phases, atol=1e-10)
        np.testing.assert_allclose(augmented.model.mean, baseline.model.mean, atol=1e-12)

    def test_constant_features_and_identical_profiles_are_not_fabricated_rhythms(self):
        rng = np.random.default_rng(4)
        x = np.column_stack([rng.normal(size=(20, 2)), np.ones(20)])
        result = fit_cyclops(x, {'epochs': 5, 'restarts': 1})
        np.testing.assert_array_equal(result.model.active_features, [True, True, False])
        phases = result.model.predict(np.tile(x[0], (20, 1)))
        self.assertEqual(len(np.unique(phases)), 1)
        with self.assertRaisesRegex(ValueError, 'not identifiable'):
            fit_cyclops(np.ones((20, 3)))
        with self.assertRaisesRegex(ValueError, 'rank below two'):
            fit_cyclops(np.tile(np.arange(20.)[:, None], (1, 3)))

    def test_undefined_radius_is_nan_phase_not_artificial_zero(self):
        model = CircularAutoencoder(
            params={'encoder_weight': np.eye(2), 'encoder_bias': np.zeros(2),
                    'decoder_weight': np.eye(2), 'decoder_bias': np.zeros(2)},
            mean=np.zeros(2), scale=np.ones(2), active_features=np.ones(2, bool),
            config={'radius_epsilon': 1e-8})
        phases = model.predict([[0., 0.], [1., 0.]])
        self.assertTrue(np.isnan(phases[0]))
        self.assertEqual(phases[1], 0)
        np.testing.assert_array_equal(model.phase_valid_mask([[0., 0.], [1., 0.]]), [False, True])

    def test_seed_reproducibility_and_independent_noise_control(self):
        rng = np.random.default_rng(82)
        x = rng.normal(size=(100, 6))
        settings = {'epochs': 40, 'restarts': 1, 'uniformity_weight': 1., 'seed': 41}
        first, second = fit_cyclops(x, settings), fit_cyclops(x, settings)
        np.testing.assert_array_equal(first.phases, second.phases)
        unrelated_truth = rng.uniform(0, 2 * np.pi, len(x))
        agreement = max(abs(np.mean(np.exp(1j * (first.phases - unrelated_truth)))),
                        abs(np.mean(np.exp(1j * (first.phases + unrelated_truth)))))
        self.assertLess(agreement, .35)
        # Spread can be optimized in independent noise. It is not timing evidence.
        self.assertLess(first.diagnostics['mean_resultant_length_R'], .3)

    def test_rejects_bad_inputs(self):
        with self.assertRaises(ValueError):
            fit_cyclops(np.ones((4, 2)), {'temperature': -1})
        with self.assertRaises(ValueError):
            fit_cyclops(np.array([[1., 2.], [np.nan, 3.]]))
        with self.assertRaises(ValueError):
            fit_cyclops(np.arange(8).reshape(4, 2), sample_weight=[0, 0, 0, 0])


if __name__ == '__main__':
    unittest.main()
