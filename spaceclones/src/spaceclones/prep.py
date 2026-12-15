"""Prepare one harmonised section for testing: graphs, gene classes, foreign genes, normalised expression.

Gene classes (protocol section 8, E3 step 2): foreign genes, intrinsic genes in the top and bottom third of
Moran's I, and one summed foreign score per neighbour type. Foreign genes follow section 7: mean in the
eligible type below 1% of the maximum over other types and detected in fewer than 2% of eligible cells,
with the "interior" cells of each type (all graph neighbours up to two steps of the same type) as an
in-situ reference when no dissociated reference is supplied.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree

from . import clones as cl
from . import graph, stats

FOREIGN_MEAN_RATIO, FOREIGN_DETECT = 0.01, 0.02          # fixed thresholds of section 7
MIN_INTERIOR, MIN_TYPE_CELLS = 50, 200


@dataclass
class Prepared:
    name: str
    dataset: str
    platform: str
    flags: list
    xy: np.ndarray
    adj: sparse.csr_matrix
    unit: float
    tree: cKDTree
    area: np.ndarray
    Y: np.ndarray
    genes: np.ndarray
    gene_class: np.ndarray
    counts: sparse.csr_matrix            # raw counts of the selected genes (eligible cells x genes, scores excluded)
    totals: np.ndarray
    hetero: np.ndarray                   # share of a cell's neighbours (all-cell graph) that are not eligible
    covars: np.ndarray | None
    L_other: np.ndarray | None           # neighbour-expression covariate from non-eligible neighbours
    info: dict = field(default_factory=dict)
    own_foreign: np.ndarray | None = None  # raw counts of the selected foreign genes in each eligible cell
    nb_foreign: np.ndarray | None = None   # the same genes summed over the cell's non-eligible neighbours
    n_other_nb: np.ndarray | None = None   # number of non-eligible neighbours of each eligible cell
    el_idx: np.ndarray | None = None       # positions of the eligible cells in the section
    sel_idx: np.ndarray | None = None      # positions of the selected genes in the section's gene list
    score_cols: list = field(default_factory=list)   # (name, columns of `counts`) for each summed foreign score
    foreign_table: list = field(default_factory=list)


def morans_i(adj: sparse.csr_matrix, Y: np.ndarray, chunk: int = 400) -> np.ndarray:
    """Moran's I per gene on a binary graph."""
    N, W = adj.shape[0], adj.sum()
    out = np.empty(Y.shape[1])
    for s in range(0, Y.shape[1], chunk):
        z = Y[:, s:s + chunk].astype(np.float64)
        z = z - z.mean(0)
        den = (z**2).sum(0)
        num = (z * (adj @ z)).sum(0)
        out[s:s + chunk] = np.where(den > 0, N / W * num / np.where(den > 0, den, 1), 0.0)
    return out


def interior_mask(adj_all: sparse.csr_matrix, group: np.ndarray) -> np.ndarray:
    """Cells whose graph neighbours up to two steps away all belong to their own group."""
    codes, inv = np.unique(group, return_inverse=True)
    onehot = sparse.csr_matrix((np.ones(len(inv), np.float32), (np.arange(len(inv)), inv)), shape=(len(inv), len(codes)))
    deg = np.asarray(adj_all.sum(1)).ravel()
    same = np.asarray((adj_all @ onehot)[np.arange(len(inv)), inv]).ravel()
    one = (same == deg) & (deg > 0)
    ok_nb = np.asarray(adj_all @ one.astype(np.float32)).ravel()
    return one & (ok_nb == deg)


def find_foreign(X, totals, group, eligible, adj_all, genes) -> tuple[list, dict]:
    """Foreign genes of the eligible population against the in-situ interior reference of every other type."""
    info = {"reference": "in_situ_interior"}
    inter = interior_mask(adj_all, group)
    target = float(np.median(totals[totals > 0]))
    scale = np.divide(target, totals, out=np.zeros(len(totals)), where=totals > 0)
    a = inter & eligible
    info["interior_eligible"] = int(a.sum())
    types = [t for t in np.unique(group[~eligible]) if (group == t).sum() >= MIN_TYPE_CELLS and (inter & (group == t)).sum() >= MIN_INTERIOR]
    info["reference_types"] = [str(t) for t in types]
    if a.sum() < MIN_INTERIOR or not types:
        return [], info
    norm = sparse.diags(scale) @ X
    mean_a = np.asarray(norm[a].mean(0)).ravel()
    det_a = np.asarray((X[a] > 0).mean(0)).ravel()
    means_o = np.vstack([np.asarray(norm[inter & (group == t)].mean(0)).ravel() for t in types])
    mx, arg = means_o.max(0), means_o.argmax(0)
    is_foreign = (mx > 0) & (mean_a < FOREIGN_MEAN_RATIO * mx) & (det_a < FOREIGN_DETECT)
    table = [{"gene": str(genes[g]), "neighbour_type": str(types[arg[g]]), "mean_eligible_interior": float(mean_a[g]),
              "max_other_interior": float(mx[g]), "detect_eligible_interior": float(det_a[g])} for g in np.flatnonzero(is_foreign)]
    # sensitivity of the definition (reported, not used)
    for r in (0.005, 0.05):
        info[f"n_foreign_ratio_{r}"] = int(((mx > 0) & (mean_a < r * mx) & (det_a < FOREIGN_DETECT)).sum())
    return table, info


def prepare(a, cfg: dict, rng, max_candidates: int = 3000) -> Prepared:
    X = a.X.tocsr()
    genes = np.asarray(a.var_names)
    xy_all = np.asarray(a.obsm["spatial"], dtype=float)
    eligible = a.obs["eligible"].to_numpy()
    group = np.where(eligible, "__eligible__", a.obs["cell_type"].astype(str).to_numpy())
    totals = np.asarray(X.sum(1)).ravel().astype(np.float64)
    adj_all, _ = graph.delaunay_graph(xy_all)
    el = np.flatnonzero(eligible)
    adj = graph.subgraph(adj_all, el)
    xy = xy_all[el]
    unit = graph.median_nn_distance(xy)
    deg_all = np.asarray(adj_all[el].sum(1)).ravel()
    hetero = 1 - np.asarray(adj_all[el] @ eligible.astype(np.float32)).ravel() / np.where(deg_all > 0, deg_all, 1)
    Xe = X[el]
    n_el = len(el)
    flags = list(a.uns.get("flags", []))
    info = {"n_cells": int(a.n_obs), "n_eligible": int(n_el), "n_genes": int(len(genes)), "unit": unit,
            "median_total_eligible": float(np.median(totals[el])), "mean_degree": float(adj.sum() / max(n_el, 1))}
    # foreign genes
    foreign, ftab = [], []
    if len(np.unique(group)) > 1:
        ftab, finfo = find_foreign(X, totals, group, eligible, adj_all, genes)
        info.update(finfo)
    det_el = np.asarray((Xe > 0).sum(0)).ravel()
    gidx = {g: i for i, g in enumerate(genes)}
    if ftab:
        usable = [r for r in ftab if det_el[gidx[r["gene"]]] >= max(20, 0.002 * n_el)]
        usable.sort(key=lambda r: -det_el[gidx[r["gene"]]])
        foreign = usable[:cfg["max_genes_per_class"]]
        info["n_foreign_all"], info["n_foreign_usable"] = len(ftab), len(usable)
    if not foreign:
        flags.append("no_foreign_genes")
    f_idx = np.array([gidx[r["gene"]] for r in foreign], dtype=int)
    # intrinsic genes: detected in >= 1% of eligible cells, not foreign; classes by Moran's I
    cand = np.flatnonzero(det_el >= max(20, 0.01 * n_el))
    cand = np.setdiff1d(cand, np.array([gidx[r["gene"]] for r in ftab], dtype=int))
    if len(cand) > max_candidates:
        cand = cand[np.argsort(-det_el[cand])[:max_candidates]]
    target = float(np.median(totals[el][totals[el] > 0]))
    mi = np.concatenate([morans_i(adj, stats.normalise(Xe[:, cand[s:s + 400]], totals[el], target)) for s in range(0, len(cand), 400)]) if len(cand) else np.array([])
    order = np.argsort(mi)
    third = len(cand) // 3
    pick = lambda pool: np.sort(rng.choice(pool, size=min(cfg["max_genes_per_class"], len(pool)), replace=False)) if len(pool) else np.array([], int)
    low, high = pick(cand[order[:third]]), pick(cand[order[len(cand) - third:]])
    info.update({"n_candidates": int(len(cand)), "moran_median_high": float(np.median(mi[order[len(cand) - third:]])) if third else float("nan"),
                 "moran_median_low": float(np.median(mi[order[:third]])) if third else float("nan")})
    sel = np.concatenate([f_idx, high, low]).astype(int)
    gclass = np.array(["foreign"] * len(f_idx) + ["intrinsic_high"] * len(high) + ["intrinsic_low"] * len(low), dtype=object)
    counts = Xe[:, sel].tocsr()
    Y = stats.normalise(counts, totals[el], target)
    names = list(genes[sel])
    # summed foreign scores, one per neighbour type with at least two usable foreign genes
    score_cols = []
    for t in sorted({r["neighbour_type"] for r in foreign}):
        cols = [i for i, r in enumerate(foreign) if r["neighbour_type"] == t]
        if len(cols) >= 2:
            s = np.asarray(counts[:, cols].sum(1))
            Y = np.hstack([Y, stats.normalise(s, totals[el], target)])
            names.append(f"score:{t}")
            score_cols.append((f"score:{t}", cols))
            gclass = np.append(gclass, "foreign_score")
    # covariates
    L_other = covars = own_foreign = nb_foreign = None
    if (~eligible).any():
        non = sparse.diags((~eligible).astype(np.float32))
        nb_other = (adj_all[el] @ non @ X[:, sel]).toarray().astype(np.float32)
        L_other = np.log1p(nb_other)
        n_extra = Y.shape[1] - len(sel)
        if n_extra:                       # scores: covariate = summed neighbour counts of the score's genes
            extra = []
            for nm in names[len(sel):]:
                t = nm.split(":", 1)[1]
                cols = [i for i, r in enumerate(foreign) if r["neighbour_type"] == t]
                extra.append(np.log1p(nb_other[:, cols].sum(1)))
            L_other = np.hstack([L_other, np.array(extra).T])
        nb_foreign = np.log1p(nb_other[:, :len(f_idx)].sum(1)) if len(f_idx) else np.zeros(n_el, np.float32)
        covars = np.c_[hetero, nb_foreign]
        if len(f_idx):
            own_foreign = np.asarray(counts[:, :len(f_idx)].sum(1)).ravel().astype(np.float64)
            nb_foreign = nb_other[:, :len(f_idx)].sum(1).astype(np.float64)
        else:
            nb_foreign = None
    return Prepared(name=str(a.obs["section_id"].iloc[0]), dataset=a.uns["dataset"], platform=a.uns["platform"], flags=flags,
                    xy=xy, adj=adj, unit=unit, tree=cKDTree(xy), area=cl.cell_area(xy), Y=Y, genes=np.array(names, dtype=object),
                    gene_class=gclass, counts=counts, totals=totals[el], hetero=hetero, covars=covars, L_other=L_other,
                    info=info, foreign_table=ftab, own_foreign=own_foreign, nb_foreign=nb_foreign,
                    n_other_nb=hetero * deg_all, el_idx=el, sel_idx=sel, score_cols=score_cols)


def with_counts(pr: Prepared, X_alt: sparse.csr_matrix, label: str) -> Prepared:
    """The same section, cells, genes and scores with another count matrix (for example nucleus-only counts).
    ``X_alt`` is cells x genes for the whole section, aligned with the matrix used by ``prepare``."""
    import dataclasses

    totals = np.asarray(X_alt.sum(1)).ravel().astype(np.float64)[pr.el_idx]
    counts = X_alt[pr.el_idx][:, pr.sel_idx].tocsr()
    target = float(np.median(totals[totals > 0]))
    Y = stats.normalise(counts, totals, target)
    for _, cols in pr.score_cols:
        Y = np.hstack([Y, stats.normalise(np.asarray(counts[:, cols].sum(1)), totals, target)])
    return dataclasses.replace(pr, Y=Y, counts=counts, totals=totals, L_other=None, flags=pr.flags + [label])
