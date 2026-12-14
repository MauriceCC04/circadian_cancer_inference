import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import donorscreen  # noqa: E402


def test_anova_matches_scipy():
    rng = np.random.default_rng(0)
    groups = [rng.normal(m, 1, (n, 3)) for m, n in ((0, 20), (0.5, 30), (1, 25))]
    n = np.array([len(g) for g in groups], float)
    s1 = np.vstack([g.sum(axis=0) for g in groups])
    s2 = np.vstack([(g**2).sum(axis=0) for g in groups])
    ours = donorscreen.anova_f(n, s1, s2)
    ref = [stats.f_oneway(*[g[:, j] for g in groups]).statistic for j in range(3)]
    assert np.allclose(ours, ref)


def test_whitening_is_a_gauge_not_a_reorder():
    theta = np.array([0.1, 0.3, 1.9, 2.2, 3.5, 4.0, 5.2])
    w = donorscreen.whiten_phase(theta)
    # cyclic order is preserved up to reflection
    order = np.argsort(theta)
    d = np.diff(np.unwrap(w[order]))
    assert (d > 0).all() or (d < 0).all()


def test_donor_screen_recovers_time_without_clock_genes():
    # weak rhythm (60 genes), strong within-mouse axis and strong non-circadian between-mouse noise
    data, wide, clock_ref = donorscreen.synthetic_inputs(n_rhythmic=60, n_axis=1000, n_donor_noise=1000, donor_sd=0.35)
    s, _, genes = donorscreen.run(data, wide, clock_ref, scenarios=("balanced",), arms=("donor", "random"),
                                  units=("pseudobulk",), permutations=19)
    s = s.set_index("arm")
    assert (s.clock_genes_used == 0).all()
    assert s.loc["donor", "lomo_mae_hours"] < 1.0
    assert s.loc["random", "lomo_mae_hours"] > 2.0
    assert s.loc["donor", "clock_peak_error_hours"] < 1.0
    assert s.loc["donor", "share_selected_rhythmic_in_atger"] > 5 * s.loc["donor", "share_candidates_rhythmic_in_atger"]
    assert not genes.gene.isin(list(donorscreen.HELD_OUT_CLOCK)).any()


def test_clock_seed_reads_time_from_non_clock_genes_only():
    data, wide, clock_ref = donorscreen.synthetic_inputs(n_rhythmic=60, n_axis=1000, n_donor_noise=1000, donor_sd=0.35)
    s, _, genes = donorscreen.run(data, wide, clock_ref, scenarios=("balanced",), arms=("clock_seed",),
                                  units=("pseudobulk",), permutations=19)
    assert s.clock_genes_used.iloc[0] == 0
    assert s.lomo_mae_hours.iloc[0] < 1.0
    assert not genes.gene.isin(list(donorscreen.HELD_OUT_CLOCK)).any()
