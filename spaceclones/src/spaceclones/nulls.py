"""Null models N0-N4 for one observed clone (protocol section 7).

Each returns two-sided Monte Carlo p-values per gene, p = min(1, 2 * min(p_low, p_high)), where the
reference distribution is the clone mean recomputed on B reference clones.
"""
from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree

from . import clones as cl


def mc_two_sided(obs: np.ndarray, ref: np.ndarray) -> np.ndarray:
    """obs: (genes,), ref: (B, genes)."""
    B = ref.shape[0]
    lo = (1 + (ref <= obs + 1e-12).sum(0)) / (B + 1)
    hi = (1 + (ref >= obs - 1e-12).sum(0)) / (B + 1)
    return np.minimum(1.0, 2 * np.minimum(lo, hi))


def reference_means(ref_clones: list[np.ndarray], Y: np.ndarray) -> np.ndarray:
    M = cl.indicator(ref_clones, Y.shape[0])
    n = np.asarray(M.sum(1)).ravel()
    return np.asarray(M @ Y) / n[:, None]


def _mask(clone, n) -> np.ndarray:
    m = np.zeros(n, dtype=bool)
    m[clone] = True
    return m


def n1_from_pool(clone, pool_M, pool_means, B=199) -> np.ndarray:
    """N1: re-growth by first-passage percolation with matched size. ``pool_M``/``pool_means`` describe a pool
    of fpp clones of the same size grown in the same section; the first B that share no cell with the observed
    clone form the reference (reference clones overlapping the observed clone would carry its effect)."""
    overlap = np.asarray(pool_M @ _mask(clone, pool_M.shape[1]).astype(np.float32)).ravel()
    return pool_means[np.flatnonzero(overlap == 0)[:B]]


def n2_transplant(clone, xy, tree, unit, Y, rng, B=199, rotate=True) -> np.ndarray:
    """N2: the clone's own shape placed at B random positions and orientations, never on the observed clone
    itself (N3: the same without rotation, i.e. a rigid shift)."""
    tpl = cl.make_template(xy[clone], unit)
    ref = cl.gen_transplant([tpl], xy, tree, unit, B, rng, rotate=rotate, forbidden=_mask(clone, len(xy)))
    return reference_means(ref, Y) if ref else np.empty((0, Y.shape[1]))


def n4_matched_controls(clone, xy, tree: cKDTree, unit, Y, rng, covars: np.ndarray | None = None,
                        band=(1.5, 6.0)) -> np.ndarray:
    """N4: matched local controls. Each clone cell is paired with a non-clone eligible cell whose distance to
    the clone lies between band[0] and max(band[1], sqrt(clone size)) units, nearest in the standardised
    covariates (random if none);
    paired t-test on the differences. Returns p-values per gene (NaN if too few controls)."""
    from scipy import stats as sps

    inside = np.zeros(len(xy), bool)
    inside[clone] = True
    outer = max(band[1], float(np.sqrt(len(clone)))) * unit      # ring wide enough to hold about twice the clone
    near = np.unique(np.concatenate(tree.query_ball_point(xy[clone], outer)))
    near = near[~inside[near]]
    if near.size:
        d, _ = cKDTree(xy[clone]).query(xy[near], k=1)
        near = near[d >= band[0] * unit]
    if near.size < len(clone):
        return np.full(Y.shape[1], np.nan)
    if covars is None:
        ctrl = rng.choice(near, size=len(clone), replace=False)
    else:
        sd = covars[near].std(0)
        sd = np.where(sd > 0, sd, 1.0)
        a, b = covars[clone] / sd, covars[near] / sd
        free = np.ones(near.size, bool)
        ctrl = np.empty(len(clone), int)
        for i in rng.permutation(len(clone)):
            dist = np.where(free, ((b - a[i]) ** 2).sum(1), np.inf)
            j = int(np.argmin(dist))
            free[j] = False
            ctrl[i] = near[j]
    diff = Y[clone].astype(np.float64) - Y[ctrl].astype(np.float64)
    sd = diff.std(0, ddof=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(sd > 0, diff.mean(0) / (sd / np.sqrt(len(clone))), 0.0)
    return 2 * sps.t.sf(np.abs(t), len(clone) - 1)
