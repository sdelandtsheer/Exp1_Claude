"""SPACECLONES toy reference simulation (lattice model, illustrative parameters).

Question: with NO true clone effect, how often does a cell-level test call
"clone vs other epithelium" significant, when (a) clones are compact patches and
(b) a share rho of each cell's transcripts is assigned to a neighbouring cell?

Run:  python spaceclones_toy_reference.py      (about 2 minutes on 2 cores)
Deterministic given SEED, numpy and scipy versions.
"""
import json, time
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra, connected_components
from scipy.stats import norm

SEED = 20261215
H = W = 60; N = H * W                   # 3,600 cells, square lattice, wrap-around edges
STROMA_FRAC, SIGMA = 0.30, 2.5          # "blobs": stroma in small islands (30% of cells)
ARCH = ["blobs", "regional"]            # "regional": scattered stroma, density varies over ~16 cells (20% overall)
GENES = [(1, "10x"), (5, "10x"), (20, "10x"), (1, "marker"), (5, "marker"), (20, "marker")]
#        G genes summed into one score; "10x": epithelium expresses 1/10 of stroma; "marker": epithelium 0
RHOS = [0.0, 0.05, 0.10, 0.20]          # share of a cell's transcripts assigned to one of its 4 neighbours
SIZES = [25, 100, 400]                  # clone size in cells
EFFECTS = [0.05, 0.10, 0.20, 0.40]      # true fold-increase in clone cells (power check; G=5, 10x)
R, M = 300, 200                         # tissues per architecture; clones per tissue (clone 0 "observed", 199 re-grown)
NMAX, N_MAIN, RHO_MAIN, ALPHA = 400, 100, 0.10, 0.05

rng = np.random.default_rng(SEED + 1)
idx = np.arange(N).reshape(H, W)
right, down = np.roll(idx, -1, 1).ravel(), np.roll(idx, -1, 0).ravel()
NB = [np.roll(idx, 1, 0).ravel(), np.roll(idx, -1, 0).ravel(), np.roll(idx, 1, 1).ravel(), np.roll(idx, -1, 1).ravel()]


def make_tissue(arch):
    """Boolean stroma mask of length N."""
    if arch == "blobs":
        f = gaussian_filter(rng.standard_normal((H, W)), SIGMA, mode="wrap")
        return (f > np.quantile(f, 1 - STROMA_FRAC)).ravel()
    z = gaussian_filter(rng.standard_normal((H, W)), 8.0, mode="wrap"); z = (z - z.mean()) / z.std()
    return (rng.random((H, W)) < np.clip(0.20 + 0.10 * z, 0.02, 0.38)).ravel()


def spill(counts, rho):
    """Each transcript leaves its cell with probability rho and lands in one of the 4 neighbours."""
    if rho == 0:
        return counts.copy()
    k = rng.binomial(counts, rho); obs = counts - k; rem = k
    for d, p in enumerate((0.25, 1 / 3, 0.5, 1.0)):
        nd = rem if p == 1.0 else rng.binomial(rem, p)
        rem = rem - nd
        obs[NB[d]] += nd                  # NB[d] is a permutation of cells, so this add is exact
    return obs


def grow_orders(stroma, m):
    """m compact clones: first-passage (Eden-type) growth through epithelium from random founders.
    Returns an (m, NMAX) array; row i lists clone i's cells in order of arrival, so the first n are a clone of size n."""
    epi = ~stroma
    src = np.concatenate([idx.ravel(), idx.ravel()]); dst = np.concatenate([right, down])
    keep = epi[src] & epi[dst]; src, dst = src[keep], dst[keep]
    w = rng.exponential(1.0, src.size)
    g = csr_matrix((np.r_[w, w], (np.r_[src, dst], np.r_[dst, src])), shape=(N, N))
    _, lab = connected_components(g, directed=False)
    comp = np.flatnonzero(epi & (lab == np.bincount(lab[epi]).argmax()))
    if comp.size < NMAX + 50:
        return None
    return np.argsort(dijkstra(g, directed=False, indices=rng.choice(comp, size=m, replace=True)), axis=1)[:, :NMAX]


def naive_test(mask, x, epi):
    """T = mean(x in clone) - mean(x in other epithelium); p from a label-permutation test
    (normal approximation), i.e. cells treated as exchangeable. mask: (m, N) bool, one clone per row."""
    n = int(mask[0].sum()); xe = x[epi]; NE = xe.size; mu, s2 = xe.mean(), xe.var(ddof=1)
    mc = (mask @ x) / n; T = (mc - mu) * NE / (NE - n)
    if s2 == 0:
        return T, np.ones(mask.shape[0])
    return T, 2 * norm.sf(np.abs((mc - mu) / np.sqrt(s2 / n * (NE - n) / (NE - 1))))


def geometry_p(T):
    """Two-sided Monte Carlo p for clone 0 against clones re-grown by the same rule elsewhere in the same tissue."""
    t0, tb = T[0], T[1:]; B = tb.size
    return min(1.0, 2 * min((1 + (tb <= t0).sum()) / (B + 1), (1 + (tb >= t0).sum()) / (B + 1)))


def main():
    nA, nG, nR, nS = len(ARCH), len(GENES), len(RHOS), len(SIZES)
    naive_all = np.zeros((nA, nG, nR, nS))                   # FPR of naive test over all R*M clones
    Pgeom0 = np.ones((nA, R, nG, nR, nS)); Pnaive0 = np.ones_like(Pgeom0)
    Pnaive_sc = np.ones((nA, R, nG, nR))                     # scattered-label control, n = N_MAIN
    Ppow_geom = np.ones((nA, R, len(EFFECTS))); Ppow_naive = np.ones_like(Ppow_geom)
    t0 = time.time()
    for a, arch in enumerate(ARCH):
        r = 0
        while r < R:
            stroma = make_tissue(arch); epi = ~stroma
            order = grow_orders(stroma, M)
            if order is None:
                continue
            masks = []
            for n in SIZES:
                mk = np.zeros((M, N), bool); np.put_along_axis(mk, order[:, :n], True, axis=1); masks.append(mk)
            keys = rng.random((M, N)); keys[:, stroma] = 3.0
            msc = np.zeros((M, N), bool)
            np.put_along_axis(msc, np.argpartition(keys, N_MAIN - 1, axis=1)[:, :N_MAIN], True, axis=1)
            for g_, (G, kind) in enumerate(GENES):
                lamS, lamE = 20.0 * G, (2.0 * G if kind == "10x" else 0.0)
                true = np.where(stroma, rng.poisson(lamS, N), rng.poisson(lamE, N) if lamE else 0).astype(np.int64)
                for k_, rho in enumerate(RHOS):
                    x = spill(true, rho).astype(float)
                    for s_, mk in enumerate(masks):
                        T, P = naive_test(mk, x, epi)
                        Pnaive0[a, r, g_, k_, s_], Pgeom0[a, r, g_, k_, s_] = P[0], geometry_p(T)
                        naive_all[a, g_, k_, s_] += (P <= ALPHA).mean() / R
                    Pnaive_sc[a, r, g_, k_] = naive_test(msc, x, epi)[1][0]
                if (G, kind) == (5, "10x"):
                    for e_, eff in enumerate(EFFECTS):
                        tr = true.copy(); tr[masks[1][0]] += rng.poisson(eff * lamE, N_MAIN)
                        T, P = naive_test(masks[1], spill(tr, RHO_MAIN).astype(float), epi)
                        Ppow_geom[a, r, e_], Ppow_naive[a, r, e_] = geometry_p(T), P[0]
            r += 1
        print(f"{arch}: {R} tissues done at {time.time() - t0:.0f}s", flush=True)

    pct = lambda v: np.round(100 * np.asarray(v), 1).tolist()
    k10, s100, g5 = RHOS.index(RHO_MAIN), SIZES.index(N_MAIN), GENES.index((5, "10x"))
    out = {"labels": {"arch": ARCH, "genes": [f"G={G} {k}" for G, k in GENES], "rho": RHOS, "sizes": SIZES, "effects": EFFECTS}}
    for a, arch in enumerate(ARCH):
        out[arch] = {
            "naive_FPR_pct_by_gene_x_rho_n100": pct(naive_all[a, :, :, s100]),
            "naive_FPR_pct_by_gene_x_size_rho10": pct(naive_all[a, :, k10, :]),
            "geometry_FPR_pct_by_gene_x_rho_n100": pct((Pgeom0[a, :, :, :, s100] <= ALPHA).mean(0)),
            "scattered_control_naive_FPR_pct_by_gene_x_rho": pct((Pnaive_sc[a] <= ALPHA).mean(0)),
            "power_pct_geometry_G5_10x": pct(np.r_[(Pgeom0[a, :, g5, k10, s100] <= ALPHA).mean(), (Ppow_geom[a] <= ALPHA).mean(0)]),
            "power_pct_naive_G5_10x": pct(np.r_[(Pnaive0[a, :, g5, k10, s100] <= ALPHA).mean(), (Ppow_naive[a] <= ALPHA).mean(0)]),
        }
    print(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    main()
