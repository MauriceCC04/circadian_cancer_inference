import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import sc_pilot as sp  # noqa: E402


def synthetic_half_cycle():
    import clockfree
    data, wide, _ = clockfree.synthetic_inputs(seed=7, ref_noise_hours=1.0)
    ref = wide.set_index("gene")
    zt = data.mice.set_index("mouse").zt.loc[data.mouse].to_numpy()
    rows = np.flatnonzero(np.isin(zt, (0, 6)))
    genes = list(ref.index[:100])
    cols = data.gene_index(genes)
    y = data.counts[rows][:, cols].toarray().astype(float)
    return (data.mouse[rows], y, data.depth[rows].astype(float), ref.loc[genes, "a_ln"].to_numpy(),
            ref.loc[genes, "b_ln"].to_numpy())


class TestCountModel(unittest.TestCase):
    def test_bunched_times_stay_six_hours_apart(self):
        """Mesor by EM with the reference amplitude fixed: ZT0 and ZT6 mice read about 6 h apart, even
        though the training cells only cover a quarter of the cycle (cohort means would push them apart)."""
        mouse, y, s, a, b = synthetic_half_cycle()
        z = np.zeros(len(y))
        held = "SIM03"
        tr = mouse != held
        model = sp.NBRef(a, b, use_z=False).fit(y[tr], s[tr], z[tr], np.random.default_rng(1))
        phase = {}
        for m in sorted(set(mouse)):
            th = sp.summarise_posterior(model.posterior(y[mouse == m], s[mouse == m], z[mouse == m]))[0]
            phase[m] = sp.circ_mean(th)[0] * sp.H
        zt0 = sp.circ_mean(np.array([phase[m] for m in ("SIM00", "SIM01", "SIM02")]) / sp.H)[0] * sp.H
        zt6 = sp.circ_mean(np.array([phase[m] for m in ("SIM03", "SIM04")]) / sp.H)[0] * sp.H
        self.assertLess(abs(sp.wrap_h(zt6 - zt0) - 6), 1.5)

    def test_simulated_coverage_is_calibrated(self):
        mouse, y, s, a, b = synthetic_half_cycle()
        z = np.zeros(len(y))
        rng = np.random.default_rng(2)
        model = sp.NBRef(a, b, use_z=False).fit(y, s, z, rng)
        truth = rng.uniform(0, 2 * np.pi, 400)
        pick = rng.choice(len(s), 400)
        p = model.posterior(model.simulate(truth, s[pick], z[pick], rng), s[pick], z[pick])
        cover = sp.credible_cover(p, truth)
        self.assertLess(abs(cover[0.9] - 0.9), 0.05)
        self.assertLess(abs(cover[0.5] - 0.5), 0.07)

    def test_orientation(self):
        hours = np.array([0, 6, 12, 18, 3.0])
        theta = (-(hours / sp.H) + 1.0) % (2 * np.pi)
        sign, rot = sp.orient(theta, hours)
        np.testing.assert_allclose(sp.wrap_h(sp.to_hours(theta, sign, rot) - hours), 0, atol=1e-9)


if __name__ == "__main__":
    unittest.main()
