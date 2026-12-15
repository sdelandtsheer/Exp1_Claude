"""Clone geometry descriptors and null-clone generators (protocol section 7).

Clones are index arrays into the eligible cells of one section ("local" indices).
"""
from __future__ import annotations

import heapq

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree


# ----------------------------------------------------------------------------- descriptors
def indicator(clones: list[np.ndarray], n: int) -> sparse.csr_matrix:
    """Sparse clones x cells indicator matrix."""
    rows = np.concatenate([np.full(len(c), i) for i, c in enumerate(clones)]) if clones else np.array([], int)
    cols = np.concatenate(clones) if clones else np.array([], int)
    return sparse.csr_matrix((np.ones(len(cols), dtype=np.float32), (rows, cols)), shape=(len(clones), n))


def same_clone_frac(idx: np.ndarray, adj: sparse.csr_matrix) -> float:
    """Mean share of a clone cell's graph neighbours that belong to the clone."""
    mask = np.zeros(adj.shape[0], dtype=np.float32)
    mask[idx] = 1
    deg = np.asarray(adj[idx].sum(1)).ravel()
    inside = adj[idx] @ mask
    ok = deg > 0
    return float(np.mean(inside[ok] / deg[ok])) if ok.any() else float("nan")


def cell_area(xy: np.ndarray, k: int = 6) -> np.ndarray:
    """Local area per cell from the distance to the k-th nearest neighbour: pi * r_k**2 / k."""
    d, _ = cKDTree(xy).query(xy, k=k + 1)
    return np.pi * d[:, k] ** 2 / k


def geometry(idx, adj, xy, area, other_type_frac=None, rng=None, n_mc=99) -> dict:
    """Geometry descriptors of one clone.

    idx: local indices of the clone; adj: graph on eligible cells; xy: their coordinates;
    area: local area per cell (``cell_area``); other_type_frac: per-cell share of neighbours of another type.
    """
    idx = np.asarray(idx)
    n = len(idx)
    out = {"n_cells": int(n), "same_clone_frac": same_clone_frac(idx, adj)}
    out["hetero_frac"] = float(np.mean(other_type_frac[idx])) if other_type_frac is not None else float("nan")
    sub = adj[idx][:, idx]
    out["n_components"] = int(connected_components(sub, directed=False)[0])
    p = xy[idx]
    rg = float(np.sqrt(np.mean(np.sum((p - p.mean(0)) ** 2, axis=1))))
    # radius of gyration relative to a disc holding the same cells at the local cell density
    out["gyration_ratio"] = rg / (np.sqrt(float(np.sum(area[idx])) / np.pi) / np.sqrt(2)) if n > 1 else float("nan")
    # join count: clone-clone edges against random labelling of the same number of eligible cells
    obs = sub.nnz / 2
    if rng is not None and n_mc:
        N = adj.shape[0]
        sims = np.empty(n_mc)
        for b in range(n_mc):
            r = rng.choice(N, size=n, replace=False)
            sims[b] = adj[r][:, r].nnz / 2
        sd = sims.std(ddof=1)
        out["join_count_z"] = float((obs - sims.mean()) / sd) if sd > 0 else float("inf")
    else:
        out["join_count_z"] = float("nan")
    return out


# ----------------------------------------------------------------------------- generators
def gen_scattered(n_eligible: int, n: int, n_clones: int, rng) -> list[np.ndarray]:
    """Scattered labels: n cells drawn uniformly without replacement."""
    return [rng.choice(n_eligible, size=n, replace=False) for _ in range(n_clones)]


def gen_scattered_sets(n_eligible: int, n: int, k: int, n_sets: int, rng) -> list[list[np.ndarray]]:
    """Sets of k mutually disjoint scattered labels of n cells each: k * n cells drawn without replacement and
    split at random. Independent scattered draws are almost never disjoint, so sets are built directly."""
    out = []
    for _ in range(n_sets):
        cells = rng.choice(n_eligible, size=k * n, replace=False)
        out.append([cells[i * n:(i + 1) * n] for i in range(k)])
    return out


def _fpp_one(indptr, indices, src: int, n: int, rng) -> np.ndarray | None:
    """First-passage growth: Dijkstra with i.i.d. Exp(1) edge weights, stopped after n cells."""
    dist = {src: 0.0}
    heap = [(0.0, src)]
    seen: set[int] = set()
    done: list[int] = []
    while heap and len(done) < n:
        d, u = heapq.heappop(heap)
        if u in seen:
            continue
        seen.add(u)
        done.append(u)
        nb = indices[indptr[u]:indptr[u + 1]]
        w = rng.exponential(size=len(nb))
        for v, wv in zip(nb.tolist(), w.tolist()):
            if v not in seen:
                nd = d + wv
                if nd < dist.get(v, np.inf):
                    dist[v] = nd
                    heapq.heappush(heap, (nd, v))
    return np.asarray(done) if len(done) == n else None


def gen_fpp(adj: sparse.csr_matrix, n: int, n_clones: int, rng, max_tries_factor: int = 50) -> list[np.ndarray]:
    """Compact clones by first-passage percolation from uniformly random founders (the toy's rule)."""
    out: list[np.ndarray] = []
    tries = 0
    N = adj.shape[0]
    while len(out) < n_clones and tries < n_clones * max_tries_factor:
        tries += 1
        c = _fpp_one(adj.indptr, adj.indices, int(rng.integers(N)), n, rng)
        if c is not None:
            out.append(c)
    return out


def disperse(clone: np.ndarray, delta: float, xy: np.ndarray, tree: cKDTree, radius: float, rng) -> np.ndarray:
    """Exchange each clone cell, with probability delta, for a random non-clone cell within ``radius``."""
    clone = clone.copy()
    inside = set(clone.tolist())
    for k in np.flatnonzero(rng.random(len(clone)) < delta):
        cand = [c for c in tree.query_ball_point(xy[clone[k]], radius) if c not in inside]
        if cand:
            new = cand[int(rng.integers(len(cand)))]
            inside.discard(int(clone[k]))
            inside.add(new)
            clone[k] = new
    return clone


def make_template(xy_clone: np.ndarray, unit: float) -> np.ndarray:
    """Centred clone coordinates in units of the source tissue's median NN distance."""
    p = np.asarray(xy_clone, dtype=float)
    return (p - p.mean(0)) / unit


def transplant(template: np.ndarray, xy: np.ndarray, tree: cKDTree, unit: float, rng, rotate: bool = True,
               max_far_frac: float = 0.10, far: float = 2.0, k: int = 8, max_tries: int = 50,
               forbidden: np.ndarray | None = None) -> np.ndarray | None:
    """Place a clone shape at a random position and orientation; assign each point to the nearest unused cell.

    A placement is rejected when more than ``max_far_frac`` of the points land farther than ``far`` cell
    diameters (median NN distances) from any eligible cell, when a point finds no unused cell at all,
    or when the placement uses a cell marked in ``forbidden`` (used to keep reference clones off the observed clone).
    """
    pts = np.asarray(template, dtype=float) * unit
    for _ in range(max_tries):
        q = pts
        if rotate:
            th = rng.uniform(0, 2 * np.pi)
            rot = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
            q = pts @ rot.T
            if rng.random() < 0.5:
                q = q * np.array([1.0, -1.0])
        q = q + xy[int(rng.integers(len(xy)))]
        d, nb = tree.query(q, k=k)
        if np.mean(d[:, 0] > far * unit) > max_far_frac:
            continue
        if forbidden is not None and forbidden[nb[:, 0]].any():     # the nearest cell of a point is always used, so
            continue                                                # this placement would be rejected below anyway
        used = np.zeros(len(xy) + 1, dtype=bool)
        used[len(xy)] = True                              # index returned by the tree for a missing neighbour
        res = np.empty(len(q), dtype=np.int64)
        ok = True
        for j, i in enumerate(np.argsort(d[:, 0])):
            cand, kk = nb[i], k
            free = cand[~used[cand]]
            while free.size == 0 and kk < min(len(xy), 512):   # nearest unused eligible cell, widening the search if needed
                kk = min(len(xy), kk * 4)
                cand = tree.query(q[i], k=kk)[1]
                free = cand[~used[cand]]
            if free.size == 0 or (forbidden is not None and forbidden[free[0]]):
                ok = False
                break
            used[free[0]] = True
            res[j] = free[0]
        if ok:
            return res
    return None


def gen_transplant(templates: list[np.ndarray], xy, tree, unit, n_clones: int, rng, rotate: bool = True,
                   forbidden: np.ndarray | None = None, max_placements: int | None = None) -> list[np.ndarray]:
    """Null clones with real shapes: each is a randomly chosen template placed at random.

    By default up to 20 calls per clone are made, each trying up to 50 placements. With ``max_placements`` the
    generator instead stops after that many single placements in total, which bounds the cost for shapes that
    rarely fit (the caller then works with however many clones were obtained)."""
    out: list[np.ndarray] = []
    tries = 0
    limit = n_clones * 20 if max_placements is None else max_placements
    while len(out) < n_clones and tries < limit:
        tries += 1
        c = transplant(templates[int(rng.integers(len(templates)))], xy, tree, unit, rng, rotate=rotate, forbidden=forbidden,
                       max_tries=50 if max_placements is None else 1)
        if c is not None:
            out.append(c)
    return out
