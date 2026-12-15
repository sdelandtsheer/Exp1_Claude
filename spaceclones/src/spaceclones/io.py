"""Loaders: depositor files -> harmonised AnnData, one per section (protocol section 5).

Only formats that cannot run code are read (rule 9): CSV/TSV, Parquet, Matrix Market, JSON and HDF5
through plain dataset reads. HDF5 files are opened through ``HDF5_OPEN``, which callers may replace by a
vetted opener; sparse matrices are validated against their declared shape before scipy sees them.
"""
from __future__ import annotations

import gzip
import io as _io
import json
import tarfile
import zipfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


def _default_open(path):
    import h5py

    f = h5py.File(path, "r")

    def check(name, obj):
        if isinstance(obj, h5py.Dataset) and (obj.is_virtual or obj.external):
            raise RuntimeError(f"{path}: dataset {name} is kept in another file; refusing to read")

    f.visititems(check)
    for name in f:
        if isinstance(f.get(name, getlink=True), (h5py.ExternalLink, h5py.SoftLink)):
            raise RuntimeError(f"{path}: link {name} points elsewhere; refusing to read")
    return f


HDF5_OPEN = _default_open


def _validated(data, indices, indptr, shape, fmt: str):
    """Build a CSR/CSC matrix only if positions fit the declared shape."""
    major, minor = (shape[0], shape[1]) if fmt == "csr" else (shape[1], shape[0])
    if len(indptr) != major + 1 or indptr[0] != 0 or indptr[-1] != len(data) or len(indices) != len(data):
        raise ValueError("sparse matrix: index pointer does not fit the data")
    if np.any(np.diff(indptr) < 0) or (len(indices) and (indices.min() < 0 or indices.max() >= minor)):
        raise ValueError("sparse matrix: positions outside the declared shape")
    cls = sparse.csr_matrix if fmt == "csr" else sparse.csc_matrix
    return cls((data, indices, indptr), shape=tuple(int(s) for s in shape))


def read_10x_h5(path) -> tuple[sparse.csr_matrix, np.ndarray, np.ndarray]:
    """10x HDF5 (features x barcodes, CSC). Returns (cells x genes CSR of 'Gene Expression' features, barcodes, genes)."""
    with HDF5_OPEN(str(path)) as f:
        m = f["matrix"]
        shape = m["shape"][:]
        mat = _validated(m["data"][:], m["indices"][:], m["indptr"][:], shape, "csc")
        barcodes = m["barcodes"][:].astype(str)
        names = m["features/name"][:].astype(str)
        ftype = m["features/feature_type"][:].astype(str)
    keep = ftype == "Gene Expression"
    return mat.tocsr()[keep].T.tocsr().astype(np.int32), barcodes, names[keep]


def _h5_strings(ds) -> np.ndarray:
    v = ds[:]
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v])


def read_h5ad_counts(path) -> dict:
    """Minimal .h5ad reader: X (as cells x genes CSR), obs index, var index, obsm arrays, categorical/numeric obs columns."""
    with HDF5_OPEN(str(path)) as f:
        X = f["X"]
        enc = X.attrs.get("encoding-type", "array")
        if enc in ("csr_matrix", "csc_matrix"):
            mat = _validated(X["data"][:], X["indices"][:], X["indptr"][:], X.attrs["shape"], enc[:3]).tocsr()
        else:
            mat = sparse.csr_matrix(X[:])
        out = {"X": mat, "obsm": {k: f["obsm"][k][:] for k in f["obsm"]} if "obsm" in f else {}, "obs": {}}
        for grp, key in (("obs", "obs_names"), ("var", "var_names")):
            g = f[grp]
            idx = g.attrs.get("_index", "_index")
            out[key] = _h5_strings(g[idx])
        for k in f["obs"]:
            item = f["obs"][k]
            if k == f["obs"].attrs.get("_index", "_index"):
                continue
            if hasattr(item, "keys") and "categories" in item:
                cats = _h5_strings(item["categories"])
                codes = item["codes"][:]
                out["obs"][k] = np.where(codes >= 0, cats[np.clip(codes, 0, len(cats) - 1)], "nan")
            elif not hasattr(item, "keys") and item.dtype.kind in "iuf":
                out["obs"][k] = item[:]
    return out


def harmonise(X, xy, obs: pd.DataFrame, genes, *, dataset: str, section: str, platform: str, segmentation: str,
              flags: list[str] | None = None) -> ad.AnnData:
    """Assemble the harmonised object. obs must provide cell_type, eligible, clone_id (may be all missing)."""
    a = ad.AnnData(X=sparse.csr_matrix(X, dtype=np.int32), obs=obs.copy(), var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    a.var_names_make_unique()
    a.obsm["spatial"] = np.asarray(xy, dtype=np.float64)
    a.obs["section_id"] = section
    a.obs["sample_id"] = section
    a.obs["cell_type"] = a.obs["cell_type"].astype(str)
    a.obs["eligible"] = a.obs["eligible"].astype(bool)
    a.obs["clone_id"] = a.obs["clone_id"].astype(object).where(a.obs["clone_id"].notna(), None).astype("category")
    a.uns.update({"dataset": dataset, "platform": platform, "segmentation": segmentation, "flags": list(flags or [])})
    return a


# ----------------------------------------------------------------------------- dataset-specific loaders
def load_xenium(h5_path, cells: pd.DataFrame, annotation: pd.DataFrame | None, malignant: list[str] | None, **meta) -> ad.AnnData:
    """Xenium cell-feature matrix plus cells table (cell_id, x_centroid, y_centroid). Optional depositor annotation
    (columns Barcode, Cluster); ``malignant`` lists the clusters that form the eligible population."""
    X, barcodes, genes = read_10x_h5(h5_path)
    cells = cells.copy()
    cells["cell_id"] = cells["cell_id"].astype(str)
    cells = cells.set_index("cell_id").reindex(pd.Index(barcodes.astype(str)))
    if cells["x_centroid"].isna().any():
        raise ValueError("cells table does not cover the matrix barcodes")
    obs = pd.DataFrame(index=pd.Index(barcodes.astype(str), name="cell"))
    flags = list(meta.pop("flags", []))
    if annotation is not None:
        bc = annotation["Barcode"]
        if np.issubdtype(bc.dtype, np.number):               # numeric cell ids may have been stored as floats
            bc = bc.astype("int64")
        ann = annotation.assign(Barcode=bc.astype(str)).set_index("Barcode")["Cluster"]
        if not ann.index.isin(obs.index).any():
            raise ValueError("annotation barcodes do not match the matrix barcodes")
        obs["cell_type"] = ann.reindex(obs.index).fillna("Unlabeled").to_numpy()
        obs["eligible"] = obs["cell_type"].isin(malignant)
    else:
        obs["cell_type"] = "unknown"
        obs["eligible"] = True
        flags.append("no_celltypes")
    obs["clone_id"] = None
    return harmonise(X, cells[["x_centroid", "y_centroid"]].to_numpy(), obs, genes, flags=flags, **meta)


def load_visium_perturbmap(tar_path, prefix: str, **meta) -> ad.AnnData:
    """One Perturb-map Visium section from the GEO bundle: filtered matrix, spot positions, spot annotation."""
    import tempfile

    with tarfile.open(tar_path) as t:
        names = {m.name: m for m in t.getmembers() if m.isfile() and prefix in m.name}
        pick = lambda suffix: next(m for n, m in names.items() if n.endswith(suffix))
        with tempfile.NamedTemporaryFile(suffix=".h5") as tmp:
            tmp.write(t.extractfile(pick("filtered_feature_bc_matrix.h5")).read())
            tmp.flush()
            X, barcodes, genes = read_10x_h5(tmp.name)
        pos = pd.read_csv(_io.BytesIO(gzip.decompress(t.extractfile(pick("tissue_positions_list.csv.gz")).read())), header=None,
                          names=["barcode", "in_tissue", "row", "col", "pxl_row", "pxl_col"]).set_index("barcode")
        ann = pd.read_csv(_io.BytesIO(gzip.decompress(t.extractfile(pick("spot_annotation.csv.gz")).read()))).set_index("barcode")
    keep = np.isin(barcodes, ann.index)
    X, barcodes = X[keep], barcodes[keep]
    pos, ann = pos.reindex(barcodes), ann.reindex(barcodes)
    # Visium lattice: spot centres 100 um apart; odd rows are offset, so col counts half-steps of 50 um
    xy = np.c_[pos["col"].to_numpy() * 50.0, pos["row"].to_numpy() * 50.0 * np.sqrt(3)]
    obs = pd.DataFrame(index=pd.Index(barcodes, name="cell"))
    obs["cell_type"] = ann["kmeans"].fillna("unknown").to_numpy()
    obs["eligible"] = (obs["cell_type"] == "tumor").to_numpy()
    ph = ann["phenotypes"].astype(object)
    obs["clone_id"] = ph.where(ph.notna() & (ph != "periphery") & obs["eligible"].to_numpy(), None).to_numpy()
    obs["phenotype"] = ph.fillna("none").astype(str).to_numpy()
    return harmonise(X, xy, obs, genes, **meta)


def load_bead_h5ad(path, **meta) -> ad.AnnData:
    """Bead-array section stored as .h5ad (counts in X, coordinates in obsm['X_spatial'] or ['spatial'])."""
    d = read_h5ad_counts(path)
    xy = d["obsm"].get("X_spatial", d["obsm"].get("spatial"))
    if xy is None:
        raise ValueError("missing_coordinates")
    X = d["X"]
    if not np.allclose(X.data[:5000], np.round(X.data[:5000])):
        raise ValueError("missing_counts: X is not integer counts")
    obs = pd.DataFrame(index=pd.Index(d["obs_names"], name="cell"))
    flags = list(meta.pop("flags", []))
    clus = d["obs"].get("seurat_clusters")
    if clus is not None:
        obs["cell_type"] = np.char.add("cluster_", np.asarray(clus).astype(str))
        obs["eligible"] = (obs["cell_type"] == obs["cell_type"].value_counts().idxmax()).to_numpy()
        flags.append("celltype_is_depositor_cluster")
    else:
        obs["cell_type"] = "unknown"
        obs["eligible"] = True
        flags.append("no_celltypes")
    obs["clone_id"] = None
    return harmonise(X, np.asarray(xy)[:, :2], obs, d["var_names"], flags=flags, **meta)


def extract_zip_members(zip_path, members: list[str], dest: Path) -> dict[str, Path]:
    """Copy named plain members of a zip archive into ``dest`` (a new folder), without unpacking anything else."""
    dest.mkdir(parents=True, exist_ok=True)
    out = {}
    with zipfile.ZipFile(zip_path) as z:
        for m in members:
            info = z.getinfo(m)
            if info.is_dir():
                continue
            target = dest / Path(m).name
            with z.open(info) as src, open(target, "wb") as dst:
                while chunk := src.read(1 << 24):
                    dst.write(chunk)
            out[m] = target
    return out


def read_parquet_maybe_gz(path) -> pd.DataFrame:
    path = Path(path)
    if path.suffix == ".gz":
        return pd.read_parquet(_io.BytesIO(gzip.decompress(path.read_bytes())))
    return pd.read_parquet(path)


def write_section(a: ad.AnnData, out_dir: Path) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    p = out_dir / f"{a.uns['dataset']}__{a.obs['section_id'].iloc[0]}.h5ad"
    a.write_h5ad(p, compression="gzip")
    return p


def read_section(path) -> ad.AnnData:
    """Read a harmonised section written by ``write_section`` (our own file)."""
    return ad.read_h5ad(path)
