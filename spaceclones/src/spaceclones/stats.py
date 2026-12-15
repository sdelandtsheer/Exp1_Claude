"""Expression preparation and the naive tests T1-T6 (protocol section 7).

All tests take clones as a sparse indicator matrix M (clones x eligible cells) and a dense matrix of
normalised expression Y (eligible cells x genes), and return p-values of shape (clones, genes).
"""
from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy import stats as sps


def bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values along the last axis (NaNs are left as NaN)."""
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    flat_p, flat_o = p.reshape(-1, p.shape[-1]), out.reshape(-1, p.shape[-1])
    for i in range(flat_p.shape[0]):
        ok = np.isfinite(flat_p[i])
        m = int(ok.sum())
        if m == 0:
            continue
        v = flat_p[i, ok]
        order = np.argsort(v)
        adj = v[order] * m / np.arange(1, m + 1)
        adj = np.minimum.accumulate(adj[::-1])[::-1]
        res = np.empty(m)
        res[order] = np.minimum(adj, 1.0)
        flat_o[i, ok] = res
    return out


def normalise(counts, totals: np.ndarray, target: float | None = None) -> np.ndarray:
    """log1p(counts / total * target), dense float32. ``totals`` are per-cell totals over the whole panel."""
    totals = np.asarray(totals, dtype=np.float64)
    target = float(np.median(totals[totals > 0])) if target is None else target
    scale = np.divide(target, totals, out=np.zeros_like(totals), where=totals > 0)
    x = counts.toarray() if sparse.issparse(counts) else np.asarray(counts)
    return np.log1p(x.astype(np.float64) * scale[:, None]).astype(np.float32)


def clone_means(M: sparse.csr_matrix, Y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Mean expression per clone (clones x genes) and clone sizes."""
    n = np.asarray(M.sum(1)).ravel()
    return np.asarray(M @ Y) / n[:, None], n.astype(int)


# ----------------------------------------------------------------------------- T2
def t2_permutation(means: np.ndarray, sizes: np.ndarray, Y: np.ndarray, rng, n_perm: int = 1000) -> np.ndarray:
    """T2: difference in means with label permutation among eligible cells.

    For a clone of n cells the permutation distribution of its mean is that of the mean of n cells drawn
    without replacement, so one Monte Carlo sample of ``n_perm`` random subsets per distinct size serves
    every clone of that size. Two-sided by absolute deviation from the overall mean.
    """
    N = Y.shape[0]
    mu = Y.mean(0, dtype=np.float64)
    p = np.empty(means.shape)
    for n in np.unique(sizes):
        rows = np.flatnonzero(sizes == n)
        sub = np.concatenate([rng.choice(N, size=int(n), replace=False) for _ in range(n_perm)])
        ind = sparse.csr_matrix((np.ones(sub.size, np.float32), (np.repeat(np.arange(n_perm), int(n)), sub)), shape=(n_perm, N))
        null = np.sort(np.abs(np.asarray(ind @ Y) / n - mu), axis=0)
        obs = np.abs(means[rows] - mu)
        for g in range(Y.shape[1]):
            ge = n_perm - np.searchsorted(null[:, g], obs[:, g] - 1e-12, side="left")
            p[rows, g] = (1 + ge) / (n_perm + 1)
    return p


def t2_normal(means: np.ndarray, sizes: np.ndarray, Y: np.ndarray) -> np.ndarray:
    """T2 with the normal approximation to the permutation distribution (the toy's form)."""
    N = Y.shape[0]
    mu, s2 = Y.mean(0, dtype=np.float64), Y.var(0, ddof=1, dtype=np.float64)
    n = sizes[:, None].astype(float)
    sd = np.sqrt(s2[None, :] / n * (N - n) / (N - 1))
    with np.errstate(divide="ignore", invalid="ignore"):
        z = np.where(sd > 0, (means - mu) / sd, 0.0)
    return 2 * sps.norm.sf(np.abs(z))


# ----------------------------------------------------------------------------- T1
def rank_matrix(Y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Column-wise average ranks (float32) and the tie term sum(t^3 - t) per gene."""
    R = np.empty(Y.shape, dtype=np.float32)
    ties = np.empty(Y.shape[1])
    for g in range(Y.shape[1]):
        R[:, g] = sps.rankdata(Y[:, g])
        _, c = np.unique(Y[:, g], return_counts=True)
        ties[g] = float(np.sum(c.astype(np.float64) ** 3 - c))
    return R, ties


def t1_wilcoxon(M: sparse.csr_matrix, R: np.ndarray, ties: np.ndarray) -> np.ndarray:
    """T1: Wilcoxon rank-sum, clone against the other eligible cells (normal approximation, tie-corrected)."""
    N = R.shape[0]
    n = np.asarray(M.sum(1)).ravel()[:, None]
    W = np.asarray(M @ R, dtype=np.float64)
    m = N - n
    var = n * m / 12.0 * ((N + 1) - ties[None, :] / (N * (N - 1)))
    with np.errstate(divide="ignore", invalid="ignore"):
        z = np.where(var > 0, (W - n * (N + 1) / 2.0) / np.sqrt(var), 0.0)
    return 2 * sps.norm.sf(np.abs(z))


# ----------------------------------------------------------------------------- T5
def t5_clone_unit(means: np.ndarray, group: int = 20) -> np.ndarray:
    """T5: the clone as the unit. Each clone's mean is compared with the means of the other clones of its
    group (a leave-one-out prediction-interval t-test with group - 2 degrees of freedom)."""
    p = np.full(means.shape, np.nan)
    for s in range(0, means.shape[0] - group + 1, group):
        blk = means[s:s + group].astype(np.float64)
        tot, tot2 = blk.sum(0), (blk**2).sum(0)
        m_o = (tot - blk) / (group - 1)
        v_o = (tot2 - blk**2 - (group - 1) * m_o**2) / (group - 2)
        with np.errstate(divide="ignore", invalid="ignore"):
            t = np.where(v_o > 0, (blk - m_o) / np.sqrt(v_o * (1 + 1 / (group - 1))), 0.0)
        p[s:s + group] = 2 * sps.t.sf(np.abs(t), group - 2)
    return p


# ----------------------------------------------------------------------------- T6
class SpatialRegression:
    """T6: per-gene OLS of expression on a clone indicator, a smooth of the coordinates (tensor-product
    cubic B-splines) and, optionally, a gene-specific neighbour-expression covariate L (cells x genes).

    The clone coefficient is obtained by the Frisch-Waugh-Lovell theorem, so testing many clones only
    needs sums over the clone's cells.
    """

    def __init__(self, xy: np.ndarray, Y: np.ndarray, L: np.ndarray | None = None, n_knots: int = 6, degree: int = 3):
        from sklearn.preprocessing import SplineTransformer

        N = len(xy)
        bx = SplineTransformer(n_knots=n_knots, degree=degree).fit_transform(xy[:, [0]])
        by = SplineTransformer(n_knots=n_knots, degree=degree).fit_transform(xy[:, [1]])
        B = np.einsum("ni,nj->nij", bx, by).reshape(N, -1)
        B = B[:, B.sum(0) > 1e-8]
        Q, r = np.linalg.qr(B)
        keep = np.abs(np.diag(r)) > 1e-8 * np.abs(np.diag(r)).max()
        self.Q = Q[:, keep].astype(np.float32)
        Yr = Y.astype(np.float32) - self.Q @ (self.Q.T @ Y)
        self.U = None
        p = self.Q.shape[1] + 1
        if L is not None:
            Lr = L.astype(np.float32) - self.Q @ (self.Q.T @ L)
            norm = np.sqrt((Lr.astype(np.float64) ** 2).sum(0))
            self.U = (Lr / np.where(norm > 1e-6, norm, np.inf)).astype(np.float32)
            Yr = Yr - self.U * (self.U * Yr).sum(0, dtype=np.float64).astype(np.float32)
            p += 1
        self.Yr = Yr
        self.rss0 = (Yr.astype(np.float64) ** 2).sum(0)
        self.dof = N - p

    def test(self, M: sparse.csr_matrix) -> np.ndarray:
        n = np.asarray(M.sum(1)).ravel().astype(np.float64)
        qd = np.asarray(M @ self.Q, dtype=np.float64)
        dd = (n - (qd**2).sum(1))[:, None]
        if self.U is not None:
            dd = dd - np.asarray(M @ self.U, dtype=np.float64) ** 2
        num = np.asarray(M @ self.Yr, dtype=np.float64)
        with np.errstate(divide="ignore", invalid="ignore"):
            beta = num / dd
            rss = np.maximum(self.rss0[None, :] - beta**2 * dd, 0)
            t = beta / np.sqrt(rss / self.dof / dd)
        t = np.where(np.isfinite(t), t, 0.0)
        return 2 * sps.t.sf(np.abs(t), self.dof)


# ----------------------------------------------------------------------------- T3 / T4 (many clones at once)
def _group_stat(Ysub: np.ndarray, bounds: np.ndarray, sizes: np.ndarray):
    """Sums per contiguous group; returns (range of group means, sum of squared group sums)."""
    s = np.add.reduceat(Ysub, bounds, axis=0)
    m = s / sizes[:, None]
    return m.max(0) - m.min(0), (s.astype(np.float64) ** 2).sum(0)


def t3_t4_scramble(Y: np.ndarray, clones: list[np.ndarray], rng, n_scramble: int = 1000) -> dict:
    """T3 (SpaceBar clone score) and T4 (Moran's I on the same-clone graph) for a set of disjoint clones,
    both against scrambling of clone identity among the cells of those clones.

    T3: score = range of clone means / mean range under scrambling; p = share of scrambles >= observed.
    T4: Moran's I on the graph joining cells of the same clone is, up to constants that scrambling leaves
    unchanged, the sum over clones of the squared within-clone sum of z-scored expression.
    """
    cells = np.concatenate(clones)
    sizes = np.array([len(c) for c in clones], dtype=np.float64)
    bounds = np.concatenate([[0], np.cumsum(sizes[:-1])]).astype(int)
    Ys = Y[cells].astype(np.float64)
    sd = Ys.std(0)
    Z = (Ys - Ys.mean(0)) / np.where(sd > 0, sd, 1.0)
    obs_r, _ = _group_stat(Ys, bounds, sizes)
    _, obs_m = _group_stat(Z, bounds, sizes)
    scr_r = np.empty((n_scramble, Y.shape[1]))
    scr_m = np.empty_like(scr_r)
    for b in range(n_scramble):
        perm = rng.permutation(len(cells))
        scr_r[b], _ = _group_stat(Ys[perm], bounds, sizes)
        _, scr_m[b] = _group_stat(Z[perm], bounds, sizes)
    mean_r = scr_r.mean(0)
    return {
        "clone_score": np.divide(obs_r, mean_r, out=np.ones_like(obs_r), where=mean_r > 0),
        "p_t3": (1 + (scr_r >= obs_r - 1e-12).sum(0)) / (n_scramble + 1),
        "p_t4": (1 + (scr_m >= obs_m - 1e-9).sum(0)) / (n_scramble + 1),
    }
