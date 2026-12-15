"""Toy lattice simulation: a parametrised port of the Appendix A reference script.

With the default parameters and seed the random-number stream is consumed in the same order as in
``spaceclones_toy_reference.py``, so the output is identical to the reference.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.stats import norm


@dataclass
class ToyParams:
    seed: int = 20261215
    H: int = 60
    W: int = 60
    stroma_frac: float = 0.30
    sigma: float = 2.5
    arch: tuple = ("blobs", "regional")
    genes: tuple = ((1, "10x"), (5, "10x"), (20, "10x"), (1, "marker"), (5, "marker"), (20, "marker"))
    rhos: tuple = (0.0, 0.05, 0.10, 0.20)
    sizes: tuple = (25, 100, 400)
    effects: tuple = (0.05, 0.10, 0.20, 0.40)
    R: int = 300
    M: int = 200
    nmax: int = 400
    n_main: int = 100
    rho_main: float = 0.10
    alpha: float = 0.05
    N: int = field(init=False)

    def __post_init__(self):
        self.N = self.H * self.W


class Toy:
    def __init__(self, p: ToyParams | None = None):
        self.p = p or ToyParams()
        self.rng = np.random.default_rng(self.p.seed + 1)
        idx = np.arange(self.p.N).reshape(self.p.H, self.p.W)
        self.idx = idx
        self.right, self.down = np.roll(idx, -1, 1).ravel(), np.roll(idx, -1, 0).ravel()
        self.nb = [np.roll(idx, 1, 0).ravel(), np.roll(idx, -1, 0).ravel(), np.roll(idx, 1, 1).ravel(), np.roll(idx, -1, 1).ravel()]

    def make_tissue(self, arch: str) -> np.ndarray:
        p, rng = self.p, self.rng
        if arch == "blobs":
            f = gaussian_filter(rng.standard_normal((p.H, p.W)), p.sigma, mode="wrap")
            return (f > np.quantile(f, 1 - p.stroma_frac)).ravel()
        z = gaussian_filter(rng.standard_normal((p.H, p.W)), 8.0, mode="wrap")
        z = (z - z.mean()) / z.std()
        return (rng.random((p.H, p.W)) < np.clip(0.20 + 0.10 * z, 0.02, 0.38)).ravel()

    def spill(self, counts: np.ndarray, rho: float) -> np.ndarray:
        if rho == 0:
            return counts.copy()
        rng = self.rng
        k = rng.binomial(counts, rho)
        obs = counts - k
        rem = k
        for d, pr in enumerate((0.25, 1 / 3, 0.5, 1.0)):
            nd = rem if pr == 1.0 else rng.binomial(rem, pr)
            rem = rem - nd
            obs[self.nb[d]] += nd
        return obs

    def grow_orders(self, stroma: np.ndarray, m: int):
        p, rng = self.p, self.rng
        epi = ~stroma
        src = np.concatenate([self.idx.ravel(), self.idx.ravel()])
        dst = np.concatenate([self.right, self.down])
        keep = epi[src] & epi[dst]
        src, dst = src[keep], dst[keep]
        w = rng.exponential(1.0, src.size)
        g = csr_matrix((np.r_[w, w], (np.r_[src, dst], np.r_[dst, src])), shape=(p.N, p.N))
        _, lab = connected_components(g, directed=False)
        comp = np.flatnonzero(epi & (lab == np.bincount(lab[epi]).argmax()))
        if comp.size < p.nmax + 50:
            return None
        return np.argsort(dijkstra(g, directed=False, indices=rng.choice(comp, size=m, replace=True)), axis=1)[:, :p.nmax]

    @staticmethod
    def naive_test(mask: np.ndarray, x: np.ndarray, epi: np.ndarray):
        n = int(mask[0].sum())
        xe = x[epi]
        NE = xe.size
        mu, s2 = xe.mean(), xe.var(ddof=1)
        mc = (mask @ x) / n
        T = (mc - mu) * NE / (NE - n)
        if s2 == 0:
            return T, np.ones(mask.shape[0])
        return T, 2 * norm.sf(np.abs((mc - mu) / np.sqrt(s2 / n * (NE - n) / (NE - 1))))

    @staticmethod
    def geometry_p(T: np.ndarray) -> float:
        t0, tb = T[0], T[1:]
        B = tb.size
        return min(1.0, 2 * min((1 + (tb <= t0).sum()) / (B + 1), (1 + (tb >= t0).sum()) / (B + 1)))

    def run(self, progress=None) -> dict:
        p, rng = self.p, self.rng
        nA, nG, nR, nS = len(p.arch), len(p.genes), len(p.rhos), len(p.sizes)
        naive_all = np.zeros((nA, nG, nR, nS))
        Pgeom0 = np.ones((nA, p.R, nG, nR, nS))
        Pnaive0 = np.ones_like(Pgeom0)
        Pnaive_sc = np.ones((nA, p.R, nG, nR))
        Ppow_geom = np.ones((nA, p.R, len(p.effects)))
        Ppow_naive = np.ones_like(Ppow_geom)
        scf = {a: {n: [] for n in p.sizes} for a in p.arch}          # same-clone neighbour fraction of toy clones
        for a, arch in enumerate(p.arch):
            r = 0
            while r < p.R:
                stroma = self.make_tissue(arch)
                epi = ~stroma
                order = self.grow_orders(stroma, p.M)
                if order is None:
                    continue
                masks = []
                for n in p.sizes:
                    mk = np.zeros((p.M, p.N), bool)
                    np.put_along_axis(mk, order[:, :n], True, axis=1)
                    masks.append(mk)
                    m0 = mk[0]
                    nbm = np.stack([m0[nb] for nb in self.nb])          # 4 x N: is each neighbour in the clone?
                    nbe = np.stack([epi[nb] for nb in self.nb])
                    scf[arch][n].append(float((nbm[:, m0] & nbe[:, m0]).sum() / max(nbe[:, m0].sum(), 1)))
                keys = rng.random((p.M, p.N))
                keys[:, stroma] = 3.0
                msc = np.zeros((p.M, p.N), bool)
                np.put_along_axis(msc, np.argpartition(keys, p.n_main - 1, axis=1)[:, :p.n_main], True, axis=1)
                for g_, (G, kind) in enumerate(p.genes):
                    lamS, lamE = 20.0 * G, (2.0 * G if kind == "10x" else 0.0)
                    true = np.where(stroma, rng.poisson(lamS, p.N), rng.poisson(lamE, p.N) if lamE else 0).astype(np.int64)
                    for k_, rho in enumerate(p.rhos):
                        x = self.spill(true, rho).astype(float)
                        for s_, mk in enumerate(masks):
                            T, P = self.naive_test(mk, x, epi)
                            Pnaive0[a, r, g_, k_, s_], Pgeom0[a, r, g_, k_, s_] = P[0], self.geometry_p(T)
                            naive_all[a, g_, k_, s_] += (P <= p.alpha).mean() / p.R
                        Pnaive_sc[a, r, g_, k_] = self.naive_test(msc, x, epi)[1][0]
                    if (G, kind) == (5, "10x"):
                        s100 = p.sizes.index(p.n_main)
                        for e_, eff in enumerate(p.effects):
                            tr = true.copy()
                            tr[masks[s100][0]] += rng.poisson(eff * lamE, p.n_main)
                            T, P = self.naive_test(masks[s100], self.spill(tr, p.rho_main).astype(float), epi)
                            Ppow_geom[a, r, e_], Ppow_naive[a, r, e_] = self.geometry_p(T), P[0]
                r += 1
            if progress:
                progress(arch)
        pct = lambda v: np.round(100 * np.asarray(v), 1).tolist()
        k10, s100, g5 = p.rhos.index(p.rho_main), p.sizes.index(p.n_main), p.genes.index((5, "10x"))
        out = {"labels": {"arch": list(p.arch), "genes": [f"G={G} {k}" for G, k in p.genes], "rho": list(p.rhos),
                          "sizes": list(p.sizes), "effects": list(p.effects)}}
        for a, arch in enumerate(p.arch):
            out[arch] = {
                "naive_FPR_pct_by_gene_x_rho_n100": pct(naive_all[a, :, :, s100]),
                "naive_FPR_pct_by_gene_x_size_rho10": pct(naive_all[a, :, k10, :]),
                "geometry_FPR_pct_by_gene_x_rho_n100": pct((Pgeom0[a, :, :, :, s100] <= p.alpha).mean(0)),
                "scattered_control_naive_FPR_pct_by_gene_x_rho": pct((Pnaive_sc[a] <= p.alpha).mean(0)),
                "power_pct_geometry_G5_10x": pct(np.r_[(Pgeom0[a, :, g5, k10, s100] <= p.alpha).mean(), (Ppow_geom[a] <= p.alpha).mean(0)]),
                "power_pct_naive_G5_10x": pct(np.r_[(Pnaive0[a, :, g5, k10, s100] <= p.alpha).mean(), (Ppow_naive[a] <= p.alpha).mean(0)]),
            }
        out["same_clone_frac_median"] = {a: {str(n): float(np.median(v)) for n, v in d.items()} for a, d in scf.items()}
        return out
