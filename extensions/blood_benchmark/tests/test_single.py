"""Unit tests for the one-sample-per-person benchmark."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import methods as M  # noqa: E402
import single as S  # noqa: E402


def test_one_per_person_and_cohort_alignment():
    syn = M.synthetic()
    dev, tx = syn["dev"], syn["transfer"]
    d = S.one_per_person(dev, np.random.default_rng(0))
    assert len(d.subject) == len(set(dev.subject)) == len(set(d.subject))
    t = S.align_cohort(S.one_per_person(tx, np.random.default_rng(1)), d)
    np.testing.assert_allclose(t.x.mean(axis=0), d.x.mean(axis=0), atol=1e-9)


def test_fixed_phases_recover_noiseless_phase_per_sample():
    rng = np.random.default_rng(3)
    a, b = rng.normal(0, 1, 50), rng.normal(0, 1, 50)
    theta = M.GRID[rng.integers(0, len(M.GRID), 30)]
    x = np.outer(np.cos(theta), a) + np.outer(np.sin(theta), b)
    est, sse = S.fixed_phases(x, a, b)
    np.testing.assert_allclose(est, theta)
    assert sse < 1e-9
    # each sample is placed on its own: the first sample's phase does not depend on the others
    np.testing.assert_allclose(S.fixed_phases(x[:1], a, b)[0], theta[:1])


def test_single_hybrid_runs_without_person_means():
    syn = M.synthetic()
    ref = M.Reference.fit(syn["reference"])
    d = S.one_per_person(syn["dev"], np.random.default_rng(0))
    m = np.isin(d.subject, sorted(set(d.subject))[:5])
    tr, te = d.subset(~m), d.subset(m)
    th_tr, th_te, diag = S.hybrid(tr, te, M.Config(iterations=3), ref)
    assert len(th_tr) == len(tr.subject) and len(th_te) == 5 and diag["genes"] == 100
    # held-out phases are fixed per sample: predicting one person alone gives the same answer
    one = te.subset(te.subject == te.subject[0])
    np.testing.assert_allclose(S.hybrid(tr, one, M.Config(iterations=3), ref)[1], th_te[:1])
