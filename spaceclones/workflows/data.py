"""DATA: download bookkeeping and admission of every dataset (protocol section 6.4).

Raw files are expected under data/raw/<id>/ (symlinks are fine). In the run recorded in this repository
they were fetched from GEO with the host's paced GEO client and from GitHub with git; hosts that the
environment's network policy does not allow (figshare.com, zenodo.org, pklab.org and publisher sites)
count as unreachable.
"""
from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from spaceclones import io
from spaceclones.config import DATA, RESULTS

RAW, PROC = DATA / "raw", DATA / "processed"
ORDER = ["D1", "D2", "S1", "S5", "D4", "D3", "D5", "S2", "S3", "D6", "S4", "D7"]
MALIGNANT_S2 = ["Invasive_Tumor", "Prolif_Invasive_Tumor", "DCIS_1", "DCIS_2"]


def manifest(ds: str, sources: dict[str, str] | None = None) -> None:
    """Write data/raw/<id>/MANIFEST.tsv: file, bytes, sha256, source."""
    d = RAW / ds
    rows = []
    for p in sorted(x for x in d.iterdir() if x.is_file() and x.name != "MANIFEST.tsv"):
        h = hashlib.sha256()
        with open(p, "rb") as f:
            while chunk := f.read(1 << 24):
                h.update(chunk)
        rows.append({"file": p.name, "bytes": p.stat().st_size, "sha256": h.hexdigest(), "source": (sources or {}).get(p.name, "")})
    pd.DataFrame(rows).to_csv(d / "MANIFEST.tsv", sep="\t", index=False)


def row(ds, status, reason="", flags=(), **numbers) -> dict:
    return {"dataset": ds, "status": status, "reason": reason, "flags": ";".join(flags), **numbers}


def admit_D1() -> dict:
    repo = RAW / "D1" / "SpatialBarcodes"
    f = repo / "extractedData" / "in_vitro" / "combined_df.csv"
    if not f.exists():
        return row("D1", "rejected", "unreachable")
    d = pd.read_csv(f, usecols=["cell_id", "center_x", "center_y", "bc_cluster", "bc_cluster_n_bcs", "n_called_barcodes"])
    PROC.joinpath("D1").mkdir(parents=True, exist_ok=True)
    d.to_parquet(PROC / "D1" / "D1__in_vitro_clone_geometry.parquet")
    n_clones = int(d["bc_cluster"].nunique())
    return row("D1", "admitted_with_flags",
               "the public repository holds per-cell coordinates and clone assignments for the in-vitro experiment only; the in-vivo sections are present as per-gene score tables, raw data being available on request",
               ["geometry_only", "in_vitro", "no_expression", "count_mismatch"], sections=3, cells=len(d), clones=n_clones,
               expected="5 tumour sections, >300,000 cells, ~23,000 clones (in vivo)", licence="none stated", eligible="all cells")


def admit_xenium_S1() -> dict:
    d = RAW / "S1"
    h5s = sorted(d.glob("*_cell_feature_matrix.h5"))
    if not h5s:
        return row("S1", "rejected", "unreachable")
    n = cells = 0
    for h5 in h5s:
        sec = h5.name.replace("_cell_feature_matrix.h5", "")
        cdf = io.read_parquet_maybe_gz(d / f"{sec}_cells.parquet.gz")
        a = io.load_xenium(h5, cdf, None, None, dataset="S1", section=sec, platform="Xenium", segmentation="as released")
        io.write_section(a, PROC / "S1")
        n += 1
        cells += a.n_obs
    return row("S1", "admitted_with_flags", "first four of 41 samples in sorted order (budget); no cell-type annotation in the deposit and no reference fetched",
               ["no_celltypes", "subset_of_sections"], sections=n, cells=cells, clones=0, licence="none stated (GEO)", eligible="all cells")


def admit_S2() -> dict:
    d = RAW / "S2"
    done, cells, notes = 0, 0, []
    for rep in ("Rep1", "Rep2"):
        z = next(iter(d.glob(f"*_{rep}_outs.zip")), None)
        ann = next(iter(d.glob(f"*_R{rep[-1]}_Fig1-5_supervised.csv.gz")), None)
        if z is None or ann is None:
            notes.append(f"{rep}: bundle not obtained")
            continue
        ex = io.extract_zip_members(z, ["outs/cell_feature_matrix.h5", "outs/cells.parquet"], d / f"{rep}-extracted")
        a = io.load_xenium(ex["outs/cell_feature_matrix.h5"], pd.read_parquet(ex["outs/cells.parquet"]), pd.read_csv(ann), MALIGNANT_S2,
                           dataset="S2", section=f"Xenium_breast_{rep}", platform="Xenium", segmentation="as released")
        io.write_section(a, PROC / "S2")
        done += 1
        cells += a.n_obs
    if not done:
        return row("S2", "rejected", "unreachable")
    return row("S2", "admitted" if done == 2 else "admitted_with_flags", "; ".join(notes), [] if done == 2 else ["subset_of_sections"],
               sections=done, cells=cells, clones=0, licence="none stated (GEO)", eligible="malignant: " + "+".join(MALIGNANT_S2))


def admit_D5() -> dict:
    d = RAW / "D5"
    files = sorted(d.glob("*.h5ad"))[:5]
    if not files:
        return row("D5", "rejected", "unreachable")
    n = cells = 0
    flags = {"no_clone_labels"}
    for f in files:
        try:
            a = io.load_bead_h5ad(f, dataset="D5", section=f.stem, platform="bead array", segmentation="beads as released")
        except ValueError as e:
            flags.add(f"section_rejected:{f.stem}:{e}")
            continue
        flags.update(a.uns["flags"])
        io.write_section(a, PROC / "D5")
        n += 1
        cells += a.n_obs
    return row("D5", "admitted_with_flags",
               "clone calls exist only as .rds files (a format that can run code): not loaded, so the dataset serves as a bead-array substrate; first five .h5ad sections in sorted order",
               sorted(flags), sections=n, cells=cells, clones=0, licence="none stated (GEO)", eligible="most frequent depositor cluster, or all beads")


def admit_D6() -> dict:
    tar = RAW / "D6" / "GSE193460_RAW.tar"
    if not tar.exists():
        return row("D6", "rejected", "unreachable")
    n = cells = clones = 0
    for k in (1, 2, 3, 4):
        a = io.load_visium_perturbmap(tar, f"_KP_{k}_", dataset="D6", section=f"KP_{k}", platform="Visium", segmentation="55 um spots")
        io.write_section(a, PROC / "D6")
        n += 1
        cells += a.n_obs
        clones += int(a.obs["clone_id"].nunique())
    return row("D6", "admitted", "", ["clone_labels_are_lesions"], sections=n, cells=cells, clones=clones, expected="4 sections",
               licence="none stated (GEO)", eligible="tumour spots (depositor k-means annotation)")


def admit_D3() -> dict:
    f = RAW / "D3" / "GSE327687_Puck_230425_34.matched.digital_expression_barcodes.tsv.gz"
    if not f.exists():
        return row("D3", "rejected", "unreachable")
    ncol = pd.read_csv(f, sep="\t", header=None, nrows=5).shape[1]
    return row("D3", "rejected", "missing_coordinates",
               [], sections=0, note=f"GEO holds one puck's expression matrix whose barcode table has {ncol} column(s) and no bead positions, and allele tables without expression for the six tumours")


UNREACHABLE = {
    "D2": "unreachable: processed MERFISH and lineage data are on figshare.com, which this environment's network policy does not allow",
    "D4": "unreachable: the archive is on zenodo.org, which this environment's network policy does not allow",
    "S5": "unreachable: processed files are on pklab.org and original sources on hosts that this environment's network policy does not allow",
    "D7": "unreachable: data location UNVERIFIED and the article page is on a host that this environment's network policy does not allow",
}
NOT_ATTEMPTED = {
    "S3": "budget: not attempted (tissue-microarray cores; the DATA share was spent on the datasets earlier in the order that could be reached)",
    "S4": "budget: not attempted",
}


def run(cfg: dict) -> pd.DataFrame:
    handlers = {"D1": admit_D1, "S1": admit_xenium_S1, "S2": admit_S2, "D5": admit_D5, "D6": admit_D6, "D3": admit_D3}
    rows = []
    for ds in ORDER:
        if ds in UNREACHABLE:
            rows.append(row(ds, "rejected", UNREACHABLE[ds]))
        elif ds in NOT_ATTEMPTED:
            rows.append(row(ds, "rejected", NOT_ATTEMPTED[ds]))
        else:
            try:
                rows.append(handlers[ds]())
            except Exception as e:                                  # repair rule exhausted -> rejected
                rows.append(row(ds, "rejected", f"loader_failed: {type(e).__name__}: {str(e)[:200]}"))
    tab = pd.DataFrame(rows)
    RESULTS.mkdir(parents=True, exist_ok=True)
    tab.to_csv(RESULTS / "admission.tsv", sep="\t", index=False)
    return tab
