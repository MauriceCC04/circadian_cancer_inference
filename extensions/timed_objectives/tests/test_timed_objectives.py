import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

import benchmark  # noqa: E402
import cells  # noqa: E402
from features import cosinor_screen, pool, screen_genes  # noqa: E402
from objectives import FitConfig, distance_loss_gradient, fit, input_affinities, objective_and_gradients  # noqa: E402
from census_cyclops.model import loss_and_gradients  # noqa: E402


def params(g, rng):
    return {"encoder_weight": rng.normal(0, 1, (g, 2)), "encoder_bias": rng.normal(0, .1, 2),
            "decoder_weight": rng.normal(0, .5, (2, g)), "decoder_bias": rng.normal(0, .1, g)}


def numeric(f, p, name, idx, h=1e-6):
    q = {k: v.copy() for k, v in p.items()}
    q[name][idx] += h
    up = f(q)
    q[name][idx] -= 2 * h
    return (up - f(q)) / (2 * h)


class Gradients(unittest.TestCase):
    def check(self, objective):
        rng = np.random.default_rng(1)
        x = rng.normal(size=(12, 5))
        p = params(5, rng)
        cfg = FitConfig(objective=objective, distance_weight=0.7)
        aff = input_affinities(x)
        f = lambda q: objective_and_gradients(q, x, cfg, affinities=aff)[0]
        _, grad, _ = objective_and_gradients(p, x, cfg, affinities=aff)
        for name, value in p.items():
            for idx in np.ndindex(value.shape):
                self.assertAlmostEqual(grad[name][idx], numeric(f, p, name, idx), places=5, msg=(objective, name, idx))

    def test_cosine_l1(self):
        self.check("cosine_l1")

    def test_distance_preserving(self):
        self.check("distance_preserving")

    def test_distance_term_alone(self):
        rng = np.random.default_rng(3)
        z = rng.normal(size=(7, 2))
        pmat = input_affinities(rng.normal(size=(7, 4)))
        _, g = distance_loss_gradient(z, pmat, 0.8)
        for i in range(7):
            for j in range(2):
                zz = z.copy(); zz[i, j] += 1e-6
                up = distance_loss_gradient(zz, pmat, 0.8)[0]
                zz[i, j] -= 2e-6
                self.assertAlmostEqual(g[i, j], (up - distance_loss_gradient(zz, pmat, 0.8)[0]) / 2e-6, places=5)

    def test_cyclops_arms_are_the_reconstruction(self):
        rng = np.random.default_rng(2)
        x = rng.normal(size=(10, 4))
        p = params(4, rng)
        for objective, weight in (("cyclops_uniformity", 0.1), ("cyclops_plain", 0.0)):
            ours = objective_and_gradients(p, x, FitConfig(objective=objective))[0]
            theirs = loss_and_gradients(p, x, None, uniformity_weight=weight, temperature=2.0)[0]
            self.assertEqual(ours, theirs)

    def test_cosine_curve_equals_linear_decoder(self):
        # L + A cos(phi + psi) == L + a cos(phi) + b sin(phi), a = A cos psi, b = -A sin psi
        phi = np.linspace(0, 2 * np.pi, 9)
        L, A, psi = 0.3, 1.7, 0.9
        lhs = L + A * np.cos(phi + psi)
        rhs = L + A * np.cos(psi) * np.cos(phi) - A * np.sin(psi) * np.sin(phi)
        np.testing.assert_allclose(lhs, rhs)


class Pipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = cells.synthetic(cells_per_mouse=60, n_noise=60, n_axis=40)

    def test_screen_excludes_clock_and_uses_training_rows(self):
        rows = np.flatnonzero(self.data.mouse != "SIM00")
        cols = screen_genes(self.data, rows, cells.clock_panel(), n_select=20)
        self.assertFalse(set(self.data.genes[cols]) & set(cells.clock_panel()))
        self.assertEqual(len(cols), 20)

    def test_pooling_stays_within_mouse(self):
        x = np.arange(12, dtype=float).reshape(6, 2) + 1
        mouse = np.array(list("aaabbb"))
        for how in ("random", "knn"):
            y = pool(x, mouse, how, 3, 1)
            np.testing.assert_allclose(y[:3], np.repeat(x[:3].mean(0, keepdims=True), 3, 0))
            np.testing.assert_allclose(y[3:], np.repeat(x[3:].mean(0, keepdims=True), 3, 0))

    def test_registration_recovers_rotated_reflected_truth(self):
        hours = np.array([0, 0, 6, 12, 18, 18.0])
        angles = (-(hours * np.pi / 12) + 1.3) % (2 * np.pi)
        axes = np.tile(angles, (len(hours), 1))
        pred = benchmark.register(axes, hours[None])
        np.testing.assert_allclose(np.abs((pred[0] - hours + 12) % 24 - 12), 0, atol=1e-9)

    def test_scenarios(self):
        zt = self.data.mice.set_index("mouse").zt.loc[self.data.mouse].to_numpy()
        self.assertTrue(set(zt[benchmark.scenario_rows(self.data, "half_cycle")]) == {0, 6})
        dom = benchmark.scenario_rows(self.data, "dominant", minor_cap=10)
        self.assertEqual(np.sum(zt[dom] != 0), 10 * 7)

    def test_arm_runs_end_to_end(self):
        fast = dict(epochs=15, restarts=1, evaluation_every=5)
        for objective in ("cyclops_uniformity", "cosine_l1", "distance_preserving"):
            s, per_mouse = benchmark.run_arm(("balanced", "screened", "knn", objective, 1), self.data,
                                             k=10, permutations=19, fit_overrides=fast, n_screen=20)
            self.assertEqual(len(per_mouse), 10)
            self.assertFalse(s["clock_genes_in_model_input"])
            self.assertTrue(0 <= s["inferred_R_mouse_means"] <= 1)

    def test_clean_clock_is_recovered(self):
        data = cells.synthetic(cells_per_mouse=80, n_noise=20, n_axis=10, desync_hours=0.5, clock_scale=4)
        s, _ = benchmark.run_arm(("balanced", "clock", "random", "cyclops_plain", 1), data, k=20,
                                 permutations=99, fit_overrides=dict(epochs=60, restarts=2))
        self.assertLess(s["lomo_mae_hours"], 2.0)


if __name__ == "__main__":
    unittest.main()
