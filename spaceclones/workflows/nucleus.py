"""Nucleus-only counts for a Xenium section: transcripts that overlap a nucleus (the segmentation arm of E2/E3)."""
from __future__ import annotations

import numpy as np
import pyarrow.parquet as pq
from scipy import sparse

from spaceclones import io


def nucleus_counts(transcripts_parquet, cell_ids: np.ndarray, genes: np.ndarray, min_qv: float = 20.0) -> sparse.csr_matrix:
    """Cells x genes counts of transcripts with overlaps_nucleus == 1 and qv >= min_qv, aligned to (cell_ids, genes)."""
    cid = {c: i for i, c in enumerate(cell_ids.astype(str))}
    gid = {g: i for i, g in enumerate(genes.astype(str))}
    out = sparse.csr_matrix((len(cell_ids), len(genes)), dtype=np.int32)
    pf = pq.ParquetFile(transcripts_parquet)
    for rg in range(pf.num_row_groups):
        t = pf.read_row_group(rg, columns=["cell_id", "overlaps_nucleus", "feature_name", "qv"]).to_pandas()
        t = t[(t["overlaps_nucleus"] == 1) & (t["qv"] >= min_qv)]
        if t.empty:
            continue
        name = t["feature_name"].map(lambda v: v.decode() if isinstance(v, bytes) else str(v))
        cell = t["cell_id"].map(lambda v: v.decode() if isinstance(v, bytes) else str(v))
        r, c = cell.map(cid), name.map(gid)
        ok = r.notna() & c.notna()
        out = out + sparse.coo_matrix((np.ones(int(ok.sum()), np.int32), (r[ok].astype(int), c[ok].astype(int))), shape=out.shape).tocsr()
    return out


def build(zip_path, section_path, dest) -> sparse.csr_matrix:
    ex = io.extract_zip_members(zip_path, ["outs/transcripts.parquet"], dest)
    a = io.read_section(section_path)
    X = nucleus_counts(ex["outs/transcripts.parquet"], np.asarray(a.obs_names), np.asarray(a.var_names))
    sparse.save_npz(dest / "nucleus_only_counts.npz", X)
    return X
