import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tcga_paired as tp  # noqa: E402

REF = tp.load_reference("epidermis")
A, B = REF.a_ln.to_numpy(), REF.b_ln.to_numpy()


def rhythm(theta, kappa=1.0):
    return kappa * (np.cos(theta)[:, None] * A + np.sin(theta)[:, None] * B)


def test_projection_reads_phase_without_noise():
    th = np.linspace(0, 2 * np.pi, 40, endpoint=False)
    x = rhythm(th)
    z, rss, _ = tp.project(x - x.mean(0), A, B)
    assert np.allclose(rss, 0, atol=1e-20)
    expected = np.exp(1j * th) - np.exp(1j * th).mean()
    assert np.allclose(z, expected, atol=1e-10)


def test_shift_sign_tumour_peaks_later():
    rng = np.random.default_rng(0)
    t = rng.uniform(0, 2 * np.pi, 200)
    xn = rhythm(t)
    xt = rhythm(t - 2 / tp.H)  # tumour phase 2 h behind: genes peak 2 h later
    zt, _, _ = tp.project(xt - xt.mean(0), A, B)
    zn, _, _ = tp.project(xn - xn.mean(0), A, B)
    assert abs(tp.shift_hours(tp.coupling(zt, zn)) - 2.0) < 1e-6


def test_split_coupling_ignores_shared_per_gene_offsets():
    rng = np.random.default_rng(1)
    n = 113
    offsets = rng.normal(0, 0.5, (n, len(A)))  # shared by tumour and normal, independent across genes
    xt = rhythm(rng.uniform(0, 2 * np.pi, n)) + offsets + rng.normal(0, 0.1, (n, len(A)))
    xn = rhythm(rng.uniform(8, 17, n) / tp.H) + offsets + rng.normal(0, 0.1, (n, len(A)))
    xt, xn = xt - xt.mean(0), xn - xn.mean(0)
    zt, _, _ = tp.project(xt, A, B)
    zn, _, _ = tp.project(xn, A, B)
    assert abs(tp.coupling(zt, zn)) > 0.3  # same-gene coupling is inflated
    ZT, ZN = tp.split_projections(xt, xn, A, B, tp.split_plan(len(A)))
    p, _ = tp.split_perm_p(ZT, ZN, rng, 199)
    assert p > 0.05


def test_split_coupling_detects_shared_time():
    rng = np.random.default_rng(2)
    n = 113
    t = rng.uniform(8, 17, n) / tp.H
    xt = rhythm(t) + rng.normal(0, 0.2, (n, len(A)))
    xn = rhythm(t) + rng.normal(0, 0.2, (n, len(A)))
    ZT, ZN = tp.split_projections(xt - xt.mean(0), xn - xn.mean(0), A, B, tp.split_plan(len(A)))
    p, _ = tp.split_perm_p(ZT, ZN, rng, 199)
    assert p <= 0.01


def test_kuiper_identical_is_zero_and_disjoint_is_one():
    p = np.linspace(0.1, 1.0, 10)
    assert tp.kuiper_v(p, p) == 0
    assert tp.kuiper_v(p, p + 3) == 1
