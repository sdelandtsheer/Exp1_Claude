"""Configuration (protocol section 5) and paths."""
from __future__ import annotations

from pathlib import Path

import yaml

PROJECT = Path(__file__).resolve().parents[2]          # the spaceclones/ directory
REPO = PROJECT.parent
RESULTS, REPORTS, DATA = PROJECT / "results", PROJECT / "reports", PROJECT / "data"

DEFAULTS = {
    "budget_core_hours": 6000, "budget_wall_hours": 240, "finaliser_reserve": 0.08, "max_disk_gb": 800,
    "download_retries": 3, "use_gpu": "auto", "use_r": "auto", "literature_check": "auto",
    "alpha": 0.05, "mc_draws": 199, "null_clones_per_condition": 200, "seed": 20261215,
    "budget_shares": {"E0": 0.01, "DATA": 0.07, "E1": 0.04, "E2": 0.10, "E3": 0.38, "E4": 0.22, "E5": 0.10, "E6": 0.03, "E7": 0.05},
}


def load() -> dict:
    """Read config.yaml, creating it with the protocol defaults if it does not exist."""
    path = PROJECT / "config.yaml"
    if not path.exists():
        path.write_text(yaml.safe_dump(DEFAULTS, sort_keys=False))
    cfg = dict(DEFAULTS)
    cfg.update(yaml.safe_load(path.read_text()) or {})
    return cfg


def outdir(exp: str, kind: str = "tables") -> Path:
    d = RESULTS / exp / kind
    d.mkdir(parents=True, exist_ok=True)
    return d
