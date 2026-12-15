"""E2: misassignment per dataset (protocol section 8): foreign share, dose-response, effective rho."""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from spaceclones import io, prep
from spaceclones.config import DATA, outdir

PROC = DATA / "processed"
SUBSTRATES = ["S2", "S1", "D5", "D6"]


def section_files() -> list:
    return [p for ds in SUBSTRATES for p in sorted((PROC / ds).glob("*.h5ad"))]


def section_rng(cfg: dict, path) -> np.random.Generator:
    """One reproducible generator per section, shared by E2, E3 and E4 so that gene classes are identical."""
    return np.random.default_rng([cfg["seed"], abs(hash_name(path.stem)) % (2**31)])


def hash_name(s: str) -> int:
    import zlib

    return zlib.crc32(s.encode())


def metrics(pr: prep.Prepared, rng) -> dict:
    row = {"dataset": pr.dataset, "section": pr.name, "platform": pr.platform, "segmentation": "as released",
           "flags": ";".join(pr.flags), **{k: v for k, v in pr.info.items() if not isinstance(v, list)},
           "n_foreign_tested": int((pr.gene_class == "foreign").sum()), "n_scores": int((pr.gene_class == "foreign_score").sum())}
    if pr.own_foreign is None:
        return row
    share = pr.own_foreign / np.where(pr.totals > 0, pr.totals, 1)
    row["foreign_share_of_counts"] = float(pr.own_foreign.sum() / pr.totals.sum())
    row["cells_with_foreign_pct"] = float(100 * np.mean(pr.own_foreign > 0))
    row["mean_hetero_frac"] = float(pr.hetero.mean())

    def slope(x, y):
        x = x - x.mean()
        return float((x * (y - y.mean())).sum() / (x**2).sum()) if (x**2).sum() > 0 else float("nan")

    n = len(share)
    boot_idx = [rng.integers(n, size=n) for _ in range(200)]
    for name, x, y in (("dose_response_slope", pr.hetero, share), ("effective_rho", pr.nb_foreign, pr.own_foreign)):
        row[name] = slope(x, y)
        b = [slope(x[i], y[i]) for i in boot_idx]
        row[name + "_lo"], row[name + "_hi"] = float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))
    bins = np.array([0, 1e-9, 0.25, 0.5, 0.75, 1.0001])
    which = np.digitize(pr.hetero, bins) - 1
    row["share_by_hetero_bin"] = json.dumps([float(share[which == k].mean()) if (which == k).any() else None for k in range(5)])
    row["cells_by_hetero_bin"] = json.dumps([int((which == k).sum()) for k in range(5)])
    return row


def run(cfg: dict) -> pd.DataFrame:
    rows, foreign = [], []
    for p in section_files():
        a = io.read_section(p)
        pr = prep.prepare(a, cfg, section_rng(cfg, p))
        rows.append(metrics(pr, np.random.default_rng(cfg["seed"] + 202)))
        foreign += [{"dataset": pr.dataset, "section": pr.name, **r} for r in pr.foreign_table]
        del a, pr
    tab = pd.DataFrame(rows)
    tab.to_csv(outdir("E2") / "spillover.tsv", sep="\t", index=False)
    pd.DataFrame(foreign).to_csv(outdir("E2") / "foreign_genes.tsv", sep="\t", index=False)
    return tab
