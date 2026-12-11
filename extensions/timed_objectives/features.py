"""Gene-set arms and within-mouse pooling.

Gene sets
---------
``clock``      fixed slides panel (what the slides used; known-gene seed).
``screened``   seed-free, PENN/DCPR-style: rough training-cell order from the
               first two principal components (DCPR's pre-sort; PENN uses MDE,
               not available here), cosinor fit of every candidate gene to that
               order, keep the top ``n`` by F-test. Clock-panel genes are
               EXCLUDED so they stay an independent check.
``mixed``      clock panel plus the screened genes.

Screening uses training mice only, so the held-out mouse never informs
feature choice.

Pooling (always within one mouse; never across the train/test split)
---------------------------------------------------------------------
``single``     each cell alone.
``random``     each cell averaged with k-1 random cells of the same mouse.
``knn``        each cell averaged with its k nearest same-mouse cells by cosine
               distance on the arm's features (the slides' minibulk rule, but
               restricted to one mouse as in the existing timed benchmark).
"""

from __future__ import annotations

import numpy as np
from scipy import stats

from cells import clock_panel

GENE_SETS = ("clock", "screened", "mixed")
POOLINGS = ("single", "random", "knn")


def rough_phase(x):
    xc = x - x.mean(axis=0)
    xc = xc / np.where(xc.std(axis=0) > 0, xc.std(axis=0), 1)
    u, s, _ = np.linalg.svd(xc, full_matrices=False)
    return np.arctan2(u[:, 1] * s[1], u[:, 0] * s[0])


def cosinor_screen(x, theta):
    """Per-column OLS on [1, cos, sin]; returns (F p-value, amplitude in SD units)."""
    n = len(x)
    design = np.column_stack([np.ones(n), np.cos(theta), np.sin(theta)])
    xs = (x - x.mean(axis=0)) / np.where(x.std(axis=0) > 0, x.std(axis=0), 1)
    beta, *_ = np.linalg.lstsq(design, xs, rcond=None)
    fitted = design @ beta
    ss_model = np.sum((fitted - xs.mean(axis=0))**2, axis=0)
    ss_resid = np.maximum(np.sum((xs - fitted)**2, axis=0), 1e-300)
    f = (ss_model / 2) / (ss_resid / (n - 3))
    return stats.f.sf(f, 2, n - 3), np.hypot(beta[1], beta[2])


def screen_genes(data, train_rows, exclude, *, n_select=100, n_candidates=2000, min_detected=0.10):
    """Seed-free candidate rhythmic genes from training rows only."""
    counts = data.counts[train_rows]
    detected = np.asarray((counts > 0).mean(axis=0)).ravel()
    excluded = np.isin(data.genes, list(exclude))
    candidates = np.flatnonzero((detected >= min_detected) & ~excluded)
    x = data.log_normalized(train_rows, candidates)
    var = x.var(axis=0)
    top = np.argsort(-var, kind="stable")[:n_candidates]
    candidates, x = candidates[top], x[:, top]
    theta = rough_phase(x)
    p, amplitude = cosinor_screen(x, theta)
    order = np.lexsort((-amplitude, p))[:n_select]
    return candidates[np.sort(order)]


def gene_columns(data, gene_set, train_rows, *, n_select=100):
    clock = data.gene_index(clock_panel())
    if gene_set == "clock":
        return clock
    screened = screen_genes(data, train_rows, data.genes[clock], n_select=n_select)
    if gene_set == "screened":
        return screened
    if gene_set == "mixed":
        return np.union1d(clock, screened)
    raise ValueError(gene_set)


def pool_members(x, mouse, pooling, k, seed):
    """Row indices (n x k, all from the row's own mouse; column 0 is the row itself)."""
    members_all = {}
    for m in np.unique(mouse):
        idx = np.flatnonzero(mouse == m)
        kk = min(k, len(idx))
        xm = x[idx]
        if pooling == "random":
            rng = np.random.default_rng(np.random.SeedSequence([seed, int.from_bytes(m.encode(), "little") % 2**32]))
            members = np.empty((len(idx), kk), dtype=int)
            for i in range(len(idx)):
                others = np.delete(np.arange(len(idx)), i)
                members[i] = np.concatenate([[i], rng.choice(others, kk - 1, replace=False)])
        elif pooling == "knn":
            norm = np.linalg.norm(xm, axis=1)
            unit = xm / np.where(norm > 0, norm, 1)[:, None]
            dist = 1 - unit @ unit.T
            dist[norm == 0, :] = 1
            dist[:, norm == 0] = 1
            np.fill_diagonal(dist, -1)  # each cell is its own first neighbour, as in sklearn self-query
            members = np.argsort(dist, axis=1, kind="stable")[:, :kk]
        else:
            raise ValueError(pooling)
        members_all[m] = idx[members]
    return members_all


def pool(x, mouse, pooling, k, seed):
    if pooling == "single" or k <= 1:
        return x.copy()
    out = np.empty_like(x)
    for m, members in pool_members(x, mouse, pooling, k, seed).items():
        out[mouse == m] = x[members].mean(axis=1)
    return out
