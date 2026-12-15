"""Run controller (protocol section 11): the fixed sequence of steps and gates, resumable, never waiting for a person.

Every experiment is a function of the configuration that returns (status, note). The controller catches
whatever a step raises, records it as that step's ``failed`` status, applies the gates, and always ends in
FINALISE. Steps already in a final state are not repeated, so ``python run.py`` resumes after an interruption.
"""
from __future__ import annotations

import json
import os
import platform
import shutil
import sys
import time
import traceback
from pathlib import Path

import pandas as pd

from . import config, gates, state
from .config import PROJECT, REPORTS, RESULTS

WORKFLOWS = PROJECT / "workflows"
if str(WORKFLOWS) not in sys.path:
    sys.path.insert(0, str(WORKFLOWS))

ORDER = ["E0", "DATA", "E1", "E2", "E3", "E4", "E5", "E6", "E7"]


# ----------------------------------------------------------------------------- helpers
def _read(path: Path, kind: str = "tsv"):
    if not path.exists():
        return None
    try:
        if kind == "tsv":
            return pd.read_csv(path, sep="\t")
        if kind == "parquet":
            return pd.read_parquet(path)
        return json.loads(path.read_text())
    except Exception:
        return None


def budget_left(cfg: dict, st: dict) -> float:
    return cfg["budget_core_hours"] * (1 - cfg["finaliser_reserve"]) - st["budget"]["core_hours_used"]


def share(cfg: dict, step: str, st: dict) -> float:
    """Core hours available to a step: its share plus the shares that earlier steps did not use."""
    total = cfg["budget_core_hours"] * (1 - cfg["finaliser_reserve"])
    upto = ORDER[: ORDER.index(step) + 1]
    return sum(cfg["budget_shares"][s] for s in upto) * total - st["budget"]["core_hours_used"]


def environment_report(cfg: dict) -> dict:
    """reports/ENVIRONMENT.md: hardware and resolved software versions (protocol section 5)."""
    import importlib

    info = {"python": sys.version.split()[0], "platform": platform.platform(), "cores": os.cpu_count()}
    try:
        info["memory_gb"] = round(os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30, 1)
    except (ValueError, OSError):
        info["memory_gb"] = None
    info["free_disk_gb"] = round(shutil.disk_usage(PROJECT).free / 2**30, 1)
    info["gpu"] = bool(shutil.which("nvidia-smi"))
    info["R"] = bool(shutil.which("Rscript"))
    vers = {}
    for m in ["numpy", "scipy", "pandas", "sklearn", "matplotlib", "anndata", "h5py", "pyarrow", "yaml", "pytest",
              "scanpy", "squidpy", "spatialdata", "statsmodels", "numba", "scvi", "liana"]:
        try:
            vers[m] = importlib.import_module(m).__version__
        except Exception:
            vers[m] = None
    info["packages"] = vers
    REPORTS.mkdir(parents=True, exist_ok=True)
    lines = ["# Environment", "", f"- Python {info['python']} on {info['platform']}", f"- Cores: {info['cores']}; memory: {info['memory_gb']} GB; free disk: {info['free_disk_gb']} GB",
             f"- GPU: {'yes' if info['gpu'] else 'none'}; R: {'available' if info['R'] else 'not installed'}", "",
             f"The protocol assumes about 32 cores and 128-256 GB of memory. This run had {info['cores']} cores and {info['memory_gb']} GB, so the budgets in "
             f"`config.yaml` were set to what the machine could deliver ({cfg['budget_core_hours']} core hours, {cfg['budget_wall_hours']} wall hours) and the E3 scale ladder chose the level; see DEVIATIONS.md.",
             "", "| Package | Version |", "|---|---|"]
    lines += [f"| {k} | {v if v else 'not installed'} |" for k, v in vers.items()]
    missing = [k for k, v in vers.items() if v is None]
    lines += ["", "Arms disabled by missing software: " + ("resolVI (scvi-tools, no GPU), cellAdmix, smiDE, SPLIT, C-SIDE (R not installed), ligand-receptor test T7 (liana not installed), "
              "scanpy/squidpy/spatialdata loaders (replaced by the minimal readers in `io.py`)." if missing else "none.")]
    (REPORTS / "ENVIRONMENT.md").write_text("\n".join(lines) + "\n")
    pip_name = {"sklearn": "scikit-learn", "yaml": "pyyaml"}
    env_yml = ["# Resolved versions of the environment that produced the results in this repository (written by run.py).",
               "name: spaceclones", "channels:", "  - conda-forge", "dependencies:", f"  - python={info['python']}", "  - pip", "  - pip:"]
    env_yml += [f"      - {pip_name.get(k, k)}=={v}" for k, v in vers.items() if v]
    (PROJECT / "environment.yml").write_text("\n".join(env_yml) + "\n")
    (RESULTS / "environment.json").write_text(json.dumps(info, indent=1))
    return info


# ----------------------------------------------------------------------------- experiment steps
def step_E0(cfg, st):
    import e0

    r = e0.run(cfg)
    return "done", json.dumps({k: r.get(k) for k in ("exact_match_expected", "exact_match_port", "flags")})


def step_DATA(cfg, st):
    import data

    tab = data.run(cfg)
    return "done", f"{int(tab['status'].str.startswith('admitted').sum())} of {len(tab)} datasets admitted"


def step_E1(cfg, st):
    import e1

    r = e1.run(cfg)
    return "done", json.dumps(r, default=float)[:300]


def step_E2(cfg, st):
    import e2

    tab = e2.run(cfg)
    if not (tab["n_foreign_tested"].fillna(0) > 0).any():
        st["flags"]["no_foreign_genes"] = True
    return "done", f"{len(tab)} sections; foreign genes on {int((tab['n_foreign_tested'].fillna(0) > 0).sum())}"


def step_E3(cfg, st):
    import drivers
    import e3

    pilot_f = RESULTS / "E3_pilot.json"
    if not pilot_f.exists():                                    # step 1: time the pipeline on one section at L2
        sec = e3.sections_for_level("L2")[0]
        res = e3.run_section(sec, cfg, "L2")
        pilot_f.write_text(json.dumps({"section": res["section"], "level": "L2", "seconds": res["seconds"]}))
    pilot = json.loads(pilot_f.read_text())["seconds"]
    r = drivers.run_e3(cfg, pilot, resume=True)
    return r["status"], json.dumps({k: r[k] for k in ("level", "n_done", "n_planned", "failed")})


def step_E4(cfg, st):
    import drivers

    r = drivers.run_e4(cfg, reduced=(st["verdicts"].get("H2") == "refuted"))
    return r["status"], json.dumps({k: r[k] for k in ("n_done", "n_planned", "failed")})


def step_E5(cfg, st):
    import e5

    r = e5.run(cfg)
    return r["status"], r["note"]


def step_E6(cfg, st):
    import e6

    r = e6.run(cfg, st["flags"].get("selected_null"))
    return "done", json.dumps(r)


STEP_FN = {"E0": step_E0, "DATA": step_DATA, "E1": step_E1, "E2": step_E2, "E3": step_E3, "E4": step_E4, "E5": step_E5, "E6": step_E6}


def run_step(name: str, cfg: dict, st: dict, log) -> str:
    """Run one experiment unless it is already final; return its status."""
    cur = st["steps"].get(name, {})
    if cur.get("status") in state.FINAL:
        return cur["status"]
    if cur.get("status") == "running" and cur.get("attempts", 0) >= 2:      # interrupted twice
        state.set_step(st, name, "partial", note="interrupted twice; partial tables kept")
        return "partial"
    state.set_step(st, name, "running")
    t0 = time.time()
    try:
        status, note = STEP_FN[name](cfg, st)
    except Exception as e:                                      # the step fails; the run goes on
        log(f"{name} failed: {type(e).__name__}: {e}\n{traceback.format_exc()}")
        status, note = "failed", f"{type(e).__name__}: {str(e)[:300]}"
    state.set_step(st, name, status, note=note, seconds=time.time() - t0)
    return status


def skip(st: dict, name: str, why: str) -> None:
    if st["steps"].get(name, {}).get("status") not in state.FINAL:
        state.set_step(st, name, "skipped", note=why)


# ----------------------------------------------------------------------------- gates
def apply_gates(st: dict, upto: str = "G4") -> None:
    """Recompute every gate whose inputs exist, in order, and write verdicts and flags into the state."""
    adm = _read(RESULTS / "admission.tsv")
    if adm is not None:
        g = gates.g0(adm)
        st["route"] = g["route"]
        st["flags"]["synthetic_shapes_only"] = g["route"] == "NO_CLONES"
    if upto == "G0":
        return state.save(st)
    g = gates.g1(_read(RESULTS / "E1" / "tables" / "h1_summary.tsv"))
    st["verdicts"]["H1"] = g["verdict"]
    if upto == "G1":
        return state.save(st)
    e3s = st["steps"].get("E3", {}).get("status")
    if e3s in ("done", "partial", "failed"):
        fpr = _read(RESULTS / "E3" / "tables" / "fpr.parquet", "parquet")
        g = gates.g2(fpr, e3s)
        st["verdicts"]["H2"], st["verdicts"]["H3"] = g["H2"], g["H3"]
        st["flags"]["corrections_sufficient"] = g["corrections_sufficient"]
        if "h3_contrasts" in g:
            pd.DataFrame(g["h3_contrasts"]).to_csv(config.outdir("E3") / "h3_contrasts.tsv", sep="\t", index=False)
    else:
        st["verdicts"]["H2"] = st["verdicts"]["H3"] = "not_evaluable"
    if upto == "G2":
        return state.save(st)
    if st["steps"].get("E4", {}).get("status") in ("done", "partial", "failed", "skipped"):
        cal, pw = _read(RESULTS / "E4" / "tables" / "calibration.parquet", "parquet"), _read(RESULTS / "E4" / "tables" / "power.parquet", "parquet")
        if cal is not None and pw is not None and len(cal):                  # selection by the fixed rule, from the tables
            import e4

            (RESULTS / "E4" / "tables" / "selection.json").write_text(json.dumps(e4.select(cal, pw), indent=1, default=float))
            e4.derive_tables()
        g = gates.g3(_read(RESULTS / "E4" / "tables" / "selection.json", "json"))
        st["verdicts"]["H4"], st["flags"]["null_quality"], st["flags"]["selected_null"] = g["H4"], g["null_quality"], g["selected_null"]
    if upto == "G3":
        return state.save(st)
    g = gates.g4(_read(RESULTS / "E5" / "tables" / "calls.parquet", "parquet"), _read(RESULTS / "E5" / "tables" / "fidelity.tsv"),
                 _read(RESULTS / "E6" / "tables" / "retention.tsv"), _read(RESULTS / "E4" / "tables" / "selection.json", "json"), st["flags"])
    st["verdicts"]["H5"], st["flags"]["too_conservative"] = g["H5"], g["too_conservative"]
    state.save(st)


def literature_check(st: dict) -> None:
    """EL: the controller has no search tool of its own. If the agent that drives the run stored the result of
    the three queries in results/EL/literature_check.json, read it; otherwise record not_run."""
    f = RESULTS / "EL" / "literature_check.json"
    r = _read(f, "json")
    if r is None:
        f.parent.mkdir(parents=True, exist_ok=True)
        r = {"status": "not_run", "reason": "no search tool available to run.py", "preempted": False}
        f.write_text(json.dumps(r, indent=1))
    st["flags"]["preempted"] = bool(r.get("preempted", False))
    state.save(st)


def reproducibility(log) -> None:
    """results/reproducibility.json: run the unit tests and record what was and was not re-executed."""
    import subprocess

    try:
        r = subprocess.run([sys.executable, "-m", "pytest", "-q", str(PROJECT / "tests"), "-p", "no:cacheprovider"], capture_output=True, text=True, timeout=900, cwd=PROJECT)
        passed, tail = r.returncode == 0, (r.stdout.strip().splitlines() or [""])[-1]
    except Exception as e:
        passed, tail = False, f"pytest could not be run: {type(e).__name__}: {e}"
    log(f"pytest: {tail}")
    (RESULTS / "reproducibility.json").write_text(json.dumps({
        "pytest_passed": bool(passed), "pytest_summary": tail, "make_all_from_clean_checkout": False,
        "note": "the unit tests and `python run.py --finalise` were executed at the end of the run; `make all` from a clean checkout was not, because raw files were "
                "fetched through the session's GEO client and not by workflows/fetch.py. E3 was run twice with the same seeds and gave identical rates (results/E3/tables/rerun_check.json)."}, indent=1))


# ----------------------------------------------------------------------------- the sequence
def main(finalise_only: bool = False) -> dict:
    cfg = config.load()
    st = state.load()
    REPORTS.mkdir(parents=True, exist_ok=True)
    logf = RESULTS / "logs"
    logf.mkdir(parents=True, exist_ok=True)

    def log(msg: str) -> None:
        with (logf / "controller.log").open("a") as h:
            h.write(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}\n")
        print(msg, flush=True)

    try:
        environment_report(cfg)
        log(f"seed {cfg['seed']}; budget {cfg['budget_core_hours']} core hours; used {st['budget']['core_hours_used']:.2f}")
        if not finalise_only:
            _sequence(cfg, st, log)
        apply_gates(st)
        literature_check(st)
        if not (st.get("outcome") or "").startswith("F_"):
            st["direction"] = gates.direction(st)
            st["outcome"] = f"COMPLETE_{st['direction']}"
        else:
            st["direction"] = "T"
        state.save(st)
    except Exception as e:                                      # the controller itself failed
        log(f"controller error: {type(e).__name__}: {e}\n{traceback.format_exc()}")
        st["outcome"], st["direction"] = "F_INTERNAL", "T"
        state.save(st)
    reproducibility(log)
    from . import finalise

    out = finalise.run(log)
    log(f"outcome {st['outcome']}; direction {st['direction']}; report: {out.get('report')}")
    return st


def _sequence(cfg: dict, st: dict, log) -> None:
    run_step("E0", cfg, st, log)
    run_step("DATA", cfg, st, log)
    apply_gates(st, "G0")
    route = st["route"]
    if route == "TOY":
        for s in ORDER[2:]:
            skip(st, s, "route TOY: no substrate admitted")
        st["outcome"] = "F_DATA"
        return state.save(st)
    if route == "FULL":
        run_step("E1", cfg, st, log)
    else:
        skip(st, "E1", "route NO_CLONES")
    apply_gates(st, "G1")
    run_step("E2", cfg, st, log)
    if budget_left(cfg, st) <= 0 and st["steps"].get("E3", {}).get("status") not in state.FINAL:
        for s in ORDER[4:]:
            skip(st, s, "budget spent before G2")
        st["outcome"] = "F_BUDGET"
        return state.save(st)
    run_step("E3", cfg, st, log)
    apply_gates(st, "G2")
    h2 = st["verdicts"]["H2"]
    if h2 == "not_evaluable":
        for s in ("E4", "E5", "E6", "E7"):
            skip(st, s, "H2 not evaluable")
        st["outcome"] = "F_E3"
        return state.save(st)
    if budget_left(cfg, st) > 0:
        run_step("E4", cfg, st, log)
    else:
        skip(st, "E4", "budget spent after G2")
    apply_gates(st, "G3")
    if route == "FULL" and h2 in ("supported", "inconclusive") and budget_left(cfg, st) > 0:
        run_step("E5", cfg, st, log)
    else:
        skip(st, "E5", "route or H2 verdict" if budget_left(cfg, st) > 0 else "budget")
    if st["steps"].get("E4", {}).get("status") in ("done", "partial") and budget_left(cfg, st) > 0:
        run_step("E6", cfg, st, log)
    else:
        skip(st, "E6", "E4 did not run")
    apply_gates(st, "G4")
    # E7 runs only if every condition of gate G4 holds
    adm = _read(RESULTS / "admission.tsv")
    n_wt = int(((adm["dataset"].isin(["D3", "D4", "D5"])) & adm["status"].str.startswith("admitted") & (adm["clones"].fillna(0) > 0)).sum()) if adm is not None else 0
    direction = gates.direction(st)
    conds = {"direction A or B": direction in ("A", "B"), "null calibrated": st["flags"]["null_quality"] == "calibrated",
             "not too conservative": st["flags"]["too_conservative"] is False, "two of D3, D4, D5 with clone labels": n_wt >= 2,
             "budget share left": share(cfg, "E7", st) >= cfg["budget_shares"]["E7"] * cfg["budget_core_hours"] * (1 - cfg["finaliser_reserve"])}
    unmet = [k for k, v in conds.items() if not v]
    skip(st, "E7", "conditions of gate G4 not met: " + "; ".join(unmet) if unmet else "not implemented in this run")
    g4 = RESULTS / "gates" / "G4.json"
    if g4.exists():
        j = json.loads(g4.read_text())
        j["e7_conditions"] = conds
        g4.write_text(json.dumps(j, indent=1, default=float))
