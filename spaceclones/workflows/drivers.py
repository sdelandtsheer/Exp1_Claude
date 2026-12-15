"""Drivers that run E3 and E4 over all sections with two worker processes, a budget guard and resumable parts."""
from __future__ import annotations

import json
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from pathlib import Path

import pandas as pd
import numpy as np
from scipy import sparse

from spaceclones import io, state
from spaceclones.config import DATA, outdir

import e2
import e3
import e4
import nucleus

PARTS = DATA / "derived" / "parts"


def interleave(paths: list) -> list:
    """Order sections so that every platform is covered early: one per dataset in turn."""
    by = {}
    for p in paths:
        by.setdefault(p.parent.name, []).append(p)
    out = []
    while any(by.values()):
        for ds in ("S2", "D6", "D5", "S1"):
            if by.get(ds):
                out.append(by[ds].pop(0))
    return out


def alt_counts_for(path, cfg: dict, mode: str):
    """Alternative count matrix of a Xenium section of S2.

    nucleus_only: transcripts overlapping a nucleus. depth_matched: the released whole-cell counts thinned,
    cell by cell, to that cell's nucleus-only depth (binomial thinning), so that the nucleus-only arm can be
    compared with whole-cell counts of the same depth."""
    rep = "Rep1" if "Rep1" in path.stem else "Rep2"
    raw = DATA / "raw" / "S2"
    dest = raw / f"{rep}-extracted"
    f = dest / "nucleus_only_counts.npz"
    X = sparse.load_npz(f) if f.exists() else nucleus.build(next(raw.glob(f"*_{rep}_outs.zip")), path, dest)
    if mode == "nucleus_only":
        return X
    W = sparse.csr_matrix(io.read_section(path).X).astype(np.int64)
    w, n = np.asarray(W.sum(1)).ravel(), np.asarray(X.sum(1)).ravel()
    frac = np.clip(np.divide(n, w, out=np.zeros(len(w)), where=w > 0), 0, 1)
    rng = np.random.default_rng([cfg["seed"], 505, e2.hash_name(path.stem) % (2**31)])
    W.data = rng.binomial(W.data, np.repeat(frac, np.diff(W.indptr)))
    W.eliminate_zeros()
    return W


def _e3_task(args):
    path, cfg, level, mode = args
    if mode == "as_released":
        res = e3.run_section(path, cfg, level)
    else:
        res = e3.run_section(path, cfg, level, alt_counts=alt_counts_for(path, cfg, mode), data_state=mode)
    res["mode"] = mode
    PARTS.mkdir(parents=True, exist_ok=True)
    (PARTS / f"E3__{path.stem}__{mode}.json").write_text(json.dumps(res, default=float))
    return res


def _e3_instrument_task(args):
    """Set-based instrument check for a part written before that check existed."""
    path, cfg, mode = args
    t0 = time.time()
    rows = e3.instrument_sets_for(path, cfg, None if mode == "as_released" else alt_counts_for(path, cfg, mode), mode)
    f = PARTS / f"E3__{path.stem}__{mode}.json"
    res = json.loads(f.read_text())
    res["instrument"] = [r for r in res["instrument"] if r["test"] not in ("T3", "T4")] + rows
    res["seconds_instrument_sets"] = time.time() - t0
    f.write_text(json.dumps(res, default=float))
    return {"seconds": time.time() - t0, "rows": [], "instrument": rows}


def collect_e3(level: str | None = None, extra: dict | None = None) -> dict:
    """(Re)build the E3 tables from the parts on disk."""
    scale_f = outdir("E3") / "scale.json"
    old = json.loads(scale_f.read_text()) if scale_f.exists() else {}
    parts = [json.loads(f.read_text()) for f in sorted(PARTS.glob("E3__*.json"))]
    keep = {k: old[k] for k in ("share_core_hours", "projected_core_hours", "wall_seconds", "failed", "tasks_planned", "tasks_done") if k in old}
    e3.save(parts, level or old.get("level", "L3"), {**keep, **(extra or {})})
    return {"n_parts": len(parts)}


def _pool(tasks: list, fn, share_core_seconds: float, key) -> tuple[list, str]:
    """Run tasks two at a time; stop submitting when the budget share is spent. Returns (results, status)."""
    results, spent, status = [], 0.0, "done"
    pending = list(tasks)
    with ProcessPoolExecutor(max_workers=2) as ex:
        running = {}
        while pending or running:
            while pending and len(running) < 2:
                if spent > share_core_seconds:
                    status = "partial"
                    pending = []
                    break
                t = pending.pop(0)
                running[ex.submit(fn, t)] = t
            if not running:
                break
            done, _ = wait(list(running), return_when=FIRST_COMPLETED)
            for fut in done:
                t = running.pop(fut)
                try:
                    r = fut.result()
                    spent += r["seconds"]
                    results.append(r)
                    print(f"  done {key(t)}: {r['seconds']:.0f} s (spent {spent / 3600:.2f} core-h)", flush=True)
                except Exception as e:                       # the step fails for this section only
                    results.append({"failed": key(t), "error": f"{type(e).__name__}: {str(e)[:300]}", "seconds": 0, "rows": [], "instrument": [], "cal": [], "power": []})
                    print(f"  FAILED {key(t)}: {type(e).__name__}: {str(e)[:200]}", flush=True)
    return results, status


def run_e3(cfg: dict, pilot_seconds: float, resume: bool = False) -> dict:
    """All sections and arms of E3. With ``resume``, tasks whose part file exists are not repeated."""
    st = state.load()
    level, scale = e3.choose_level(pilot_seconds, cfg, st["budget"]["core_hours_used"])
    paths = interleave(e3.sections_for_level(level))
    tasks = [(p, cfg, level, "as_released") for p in paths]
    s2 = [p for p in paths if p.parent.name == "S2"]
    tasks[2:2] = [(p, cfg, level, m) for m in ("nucleus_only", "depth_matched") for p in s2]     # the segmentation arm and its depth control, early
    tasks = [t for t in tasks if not (resume and (PARTS / f"E3__{t[0].stem}__{t[3]}.json").exists())]
    share = scale["share_core_hours"] * 3600
    t0 = time.time()
    results, status = _pool(tasks, _e3_task, share, key=lambda t: f"{t[0].stem}[{t[3]}]")
    ok = [r for r in results if "failed" not in r]
    failed = [{k: r[k] for k in ("failed", "error")} for r in results if "failed" in r]
    collect_e3(level, {**scale, "wall_seconds": time.time() - t0, "failed": failed, "tasks_planned": len(tasks), "tasks_done": len(ok)})
    n_parts = len(list(PARTS.glob("E3__*.json")))
    if not n_parts:
        status = "failed"
    elif failed and status == "done":
        status = "partial"
    return {"status": status, "level": level, "core_seconds": sum(r["seconds"] for r in results), "n_done": len(ok), "n_planned": len(tasks), "failed": failed}


def _e4_task(args):
    path, cfg, n_obs, reduced, deadline = args
    res = e4.run_section(path, cfg, n_obs=n_obs, reduced=reduced, deadline=deadline)
    PARTS.mkdir(parents=True, exist_ok=True)
    (PARTS / f"E4__{path.stem}.json").write_text(json.dumps(res, default=float))
    return res


def run_e4(cfg: dict, reduced: bool, n_obs: int = 80) -> dict:
    scale = json.loads((outdir("E3") / "scale.json").read_text())
    done = {s.split("/")[1] for s in scale["sections"]}
    paths = [p for p in interleave(e3.sections_for_level(scale["level"])) if p.stem.split("__", 1)[1] in done]
    share = cfg["budget_shares"]["E4"] * cfg["budget_core_hours"] * (1 - cfg["finaliser_reserve"]) * 3600
    deadline = time.time() + share / 2 * 1.0                   # two workers: wall deadline for starting new conditions
    results, status = _pool([(p, cfg, n_obs, reduced, deadline) for p in paths], _e4_task, share, key=lambda t: t[0].stem)
    ok = [r for r in results if "failed" not in r]
    cal = pd.DataFrame([x for r in ok for x in r["cal"]])
    power = pd.DataFrame([x for r in ok for x in r["power"]])
    tab = outdir("E4")
    if len(cal):
        cal.to_parquet(tab / "calibration.parquet")
        power.to_parquet(tab / "power.parquet")
        sel = e4.select(cal, power)
        (tab / "selection.json").write_text(json.dumps(sel, indent=1, default=float))
    else:
        status = "failed"
    if any("failed" in r for r in results) and status == "done":
        status = "partial"
    return {"status": status, "core_seconds": sum(r["seconds"] for r in results), "n_done": len(ok), "n_planned": len(paths),
            "failed": [r for r in results if "failed" in r]}
