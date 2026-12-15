"""E1: clone geometry census and shape templates (protocol section 8)."""
from __future__ import annotations

import numpy as np
import pandas as pd

from spaceclones import clones as cl
from spaceclones import graph, io
from spaceclones.config import DATA, outdir

PROC = DATA / "processed"


def _census(groups: dict, adj, xy, area, unit, rng, meta: dict, conf: dict | None = None, hetero=None):
    rows, templates = [], []
    for cid, idx in groups.items():
        idx = np.asarray(idx)
        if len(idx) < 10:
            continue
        g = cl.geometry(idx, adj, xy, area, other_type_frac=hetero, rng=rng, n_mc=49)
        g.update(meta, clone_id=str(cid), low_confidence=bool(conf[cid]) if conf else False)
        rows.append(g)
        if len(idx) >= 25:
            t = cl.make_template(xy[idx], unit)
            templates.append(pd.DataFrame({"template_id": f"{meta['dataset']}|{meta['section']}|{cid}", "dataset": meta["dataset"],
                                           "n_cells": len(idx), "size_class": 25 if len(idx) < 50 else 100, "x": t[:, 0], "y": t[:, 1]}))
    return rows, templates


def run(cfg: dict) -> dict:
    rng = np.random.default_rng(cfg["seed"] + 101)
    rows, templates = [], []
    f = PROC / "D1" / "D1__in_vitro_clone_geometry.parquet"
    if f.exists():
        d = pd.read_parquet(f)
        xy = d[["center_x", "center_y"]].to_numpy(float)
        adj, unit = graph.delaunay_graph(xy)
        lab = d["bc_cluster"].to_numpy()
        groups = {int(c): np.flatnonzero(lab == c) for c in pd.unique(lab[~np.isnan(lab)])}
        nb = d.groupby("bc_cluster")["bc_cluster_n_bcs"].first()
        conf = {int(c): bool(nb.loc[c] < 4) for c in groups}          # fewer than four barcodes: low confidence
        r, t = _census(groups, adj, xy, cl.cell_area(xy), unit, rng, {"dataset": "D1", "section": "in_vitro", "platform": "seqFISH (cultured cells)", "imaging": True}, conf)
        rows += r
        templates += t
    for p in sorted((PROC / "D6").glob("*.h5ad")):
        a = io.read_section(p)
        el = np.flatnonzero(a.obs["eligible"].to_numpy())
        xy_all = np.asarray(a.obsm["spatial"])
        adj_all, _ = graph.delaunay_graph(xy_all)
        adj, xy = graph.subgraph(adj_all, el), xy_all[el]
        unit = graph.median_nn_distance(xy)
        elig = a.obs["eligible"].to_numpy().astype(np.float32)
        deg = np.asarray(adj_all[el].sum(1)).ravel()
        hetero = 1 - np.asarray(adj_all[el] @ elig).ravel() / np.where(deg > 0, deg, 1)
        lab = a.obs["clone_id"].astype(object).to_numpy()[el]
        groups = {c: np.flatnonzero(lab == c) for c in pd.unique(lab[pd.notna(lab)])}
        r, t = _census(groups, adj, xy, cl.cell_area(xy), unit, rng, {"dataset": "D6", "section": str(a.obs["section_id"].iloc[0]), "platform": "Visium", "imaging": False}, hetero=hetero)
        rows += r
        templates += t
    tab = outdir("E1")
    geo = pd.DataFrame(rows)
    geo.to_parquet(tab / "clone_geometry.parquet")
    geo.to_csv(tab / "clone_geometry.tsv", sep="\t", index=False)
    tpl = pd.concat(templates, ignore_index=True) if templates else pd.DataFrame(columns=["template_id", "dataset", "n_cells", "size_class", "x", "y"])
    tpl.to_parquet(tab / "shape_templates.parquet")
    big = geo[geo["n_cells"] >= 25]
    summ = big.groupby("dataset").agg(n_clones=("n_cells", "size"), median_size=("n_cells", "median"),
                                      median_same_clone_frac=("same_clone_frac", "median"), q25=("same_clone_frac", lambda s: s.quantile(0.25)),
                                      q75=("same_clone_frac", lambda s: s.quantile(0.75)), median_components=("n_components", "median"),
                                      median_gyration_ratio=("gyration_ratio", "median"), imaging=("imaging", "first")).reset_index()
    hc = big[~big["low_confidence"]].groupby("dataset")["same_clone_frac"].median().rename("median_same_clone_frac_high_conf")
    summ = summ.merge(hc, on="dataset", how="left")
    summ.to_csv(tab / "h1_summary.tsv", sep="\t", index=False)
    tpl.drop_duplicates("template_id").groupby(["dataset", "size_class"]).size().rename("n_templates").reset_index().to_csv(tab / "template_counts.tsv", sep="\t", index=False)
    return {"n_clones_ge10": int(len(geo)), "n_clones_ge25": int(len(big)), "n_templates": int(tpl["template_id"].nunique())}


def load_templates(size_class: int, dataset: str | None = None) -> list[np.ndarray]:
    f = outdir("E1") / "shape_templates.parquet"
    if not f.exists():
        return []
    t = pd.read_parquet(f)
    t = t[t["size_class"] == size_class]
    if dataset is not None:
        t = t[t["dataset"] == dataset]
    return [g[["x", "y"]].to_numpy() for _, g in t.groupby("template_id", sort=True)]
