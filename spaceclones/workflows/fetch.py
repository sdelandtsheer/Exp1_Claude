"""Download the raw files of the admitted datasets from the addresses recorded at admission.

`results/manifests/<dataset>_MANIFEST.tsv` lists every file with its size, SHA-256 and source address. In the
recorded run the files were fetched through the host's GEO client, not by this script; the script exists so
that a clean checkout can be completed. Only data files are downloaded; nothing downloaded is executed.
"""
from __future__ import annotations

import hashlib
import subprocess
import sys
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
D1_REPO, D1_COMMIT = "https://github.com/grantkinsler/SpatialBarcodes", "bde5a854"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1 << 24):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    bad = 0
    for man in sorted((ROOT / "results" / "manifests").glob("*_MANIFEST.tsv")):
        ds = man.name.split("_")[0]
        dest = ROOT / "data" / "raw" / ds
        dest.mkdir(parents=True, exist_ok=True)
        for r in pd.read_csv(man, sep="\t").itertuples():
            f = dest / r.file
            if not isinstance(r.source, str) or not r.source.startswith("http"):
                continue
            if not f.exists():
                print(f"fetching {r.file} ({r.bytes / 1e6:.0f} MB)")
                urllib.request.urlretrieve(r.source, f)
            if sha256(f) != r.sha256:
                print(f"CHECKSUM MISMATCH: {f}")
                bad += 1
    d1 = ROOT / "data" / "raw" / "D1" / "SpatialBarcodes"
    if not d1.exists():
        subprocess.run(["git", "clone", "--quiet", D1_REPO, str(d1)], check=True)
        subprocess.run(["git", "-C", str(d1), "checkout", "--quiet", D1_COMMIT], check=True)
    return bad


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
