"""Spatial neighbour graphs (protocol section 7)."""
from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.spatial import Delaunay, cKDTree


def median_nn_distance(xy: np.ndarray) -> float:
    """Median distance from a cell to its nearest neighbour (the length unit of a section)."""
    d, _ = cKDTree(xy).query(xy, k=2)
    return float(np.median(d[:, 1]))


def _symmetric_bool(rows, cols, n) -> sparse.csr_matrix:
    a = sparse.coo_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(n, n))
    a = (a + a.T).tocsr()
    a.data[:] = 1
    a.setdiag(0)
    a.eliminate_zeros()
    a.sort_indices()
    return a


def delaunay_graph(xy: np.ndarray, max_edge_factor: float = 3.0):
    """Delaunay triangulation with edges longer than ``max_edge_factor`` x median NN distance removed.

    Returns (adjacency as CSR int8, median NN distance).
    """
    xy = np.asarray(xy, dtype=float)
    unit = median_nn_distance(xy)
    s = Delaunay(xy).simplices
    e = np.vstack([s[:, [0, 1]], s[:, [1, 2]], s[:, [0, 2]]])
    e.sort(axis=1)
    e = np.unique(e, axis=0)
    length = np.linalg.norm(xy[e[:, 0]] - xy[e[:, 1]], axis=1)
    e = e[length <= max_edge_factor * unit]
    return _symmetric_bool(e[:, 0], e[:, 1], len(xy)), unit


def knn_graph(xy: np.ndarray, k: int = 6) -> sparse.csr_matrix:
    """Symmetrised k-nearest-neighbour graph (sensitivity variant)."""
    xy = np.asarray(xy, dtype=float)
    _, idx = cKDTree(xy).query(xy, k=k + 1)
    rows = np.repeat(np.arange(len(xy)), k)
    return _symmetric_bool(rows, idx[:, 1:].ravel(), len(xy))


def lattice_graph(h: int, w: int) -> sparse.csr_matrix:
    """4-neighbour torus lattice used by the toy simulation."""
    idx = np.arange(h * w).reshape(h, w)
    rows = np.concatenate([idx.ravel(), idx.ravel()])
    cols = np.concatenate([np.roll(idx, -1, 0).ravel(), np.roll(idx, -1, 1).ravel()])
    return _symmetric_bool(rows, cols, h * w)


def subgraph(adj: sparse.csr_matrix, keep: np.ndarray) -> sparse.csr_matrix:
    """Adjacency restricted to the cells in ``keep`` (boolean mask or index array)."""
    idx = np.flatnonzero(keep) if np.asarray(keep).dtype == bool else np.asarray(keep)
    sub = adj[idx][:, idx].tocsr()
    sub.sort_indices()
    return sub
