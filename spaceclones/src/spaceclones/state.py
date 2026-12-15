"""state.json: checkpointing, verdicts, flags and budget accounting (protocol section 11.5)."""
from __future__ import annotations

import json
import time
from datetime import datetime, timezone

from .config import PROJECT, REPORTS

PATH = PROJECT / "state.json"
FINAL = {"done", "partial", "failed", "skipped"}


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def load() -> dict:
    if PATH.exists():
        return json.loads(PATH.read_text())
    return {"protocol_version": "2.0", "started": _now(), "updated": _now(),
            "budget": {"core_hours_used": 0.0, "wall_hours_used": 0.0}, "route": None, "steps": {},
            "verdicts": {f"H{i}": None for i in range(1, 6)},
            "flags": {"synthetic_shapes_only": False, "no_foreign_genes": False, "corrections_sufficient": None,
                      "null_quality": None, "selected_null": None, "too_conservative": None, "preempted": False},
            "outcome": None, "direction": None}


def save(st: dict) -> None:
    st["updated"] = _now()
    PATH.write_text(json.dumps(st, indent=1))


def set_step(st: dict, name: str, status: str, note: str = "", seconds: float = 0.0, cores: int = 1) -> None:
    """Record a step's status. The file on disk is re-read first, so steps run by separate processes merge."""
    disk = load()
    for key in ("steps", "budget"):
        st[key] = disk[key]
    prev = st["steps"].get(name, {"attempts": 0, "core_hours": 0.0})
    st["steps"][name] = {"status": status, "attempts": prev["attempts"] + (status == "running"),
                         "core_hours": round(prev["core_hours"] + seconds * cores / 3600, 4), "note": note}
    st["budget"]["wall_hours_used"] = round(st["budget"]["wall_hours_used"] + seconds / 3600, 4)
    st["budget"]["core_hours_used"] = round(st["budget"]["core_hours_used"] + seconds * cores / 3600, 4)
    save(st)


def deviation(text: str) -> None:
    """Append one dated line to reports/DEVIATIONS.md."""
    REPORTS.mkdir(parents=True, exist_ok=True)
    f = REPORTS / "DEVIATIONS.md"
    if not f.exists():
        f.write_text("# Deviations from the protocol\n\nEvery departure from SPACECLONES_PROJECT.md (version 2.0), with its reason.\n\n")
    with f.open("a") as h:
        h.write(f"- {_now()} — {text}\n")


class Timer:
    def __enter__(self):
        self.t = time.time()
        return self

    def __exit__(self, *a):
        self.seconds = time.time() - self.t
