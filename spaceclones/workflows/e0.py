"""E0: reproduce the toy simulation (protocol section 8)."""
from __future__ import annotations

import json
import subprocess
import sys

import numpy as np

from spaceclones import sim
from spaceclones.config import REPO, outdir

KEYS = ["naive_FPR_pct_by_gene_x_rho_n100", "naive_FPR_pct_by_gene_x_size_rho10", "geometry_FPR_pct_by_gene_x_rho_n100",
        "scattered_control_naive_FPR_pct_by_gene_x_rho", "power_pct_geometry_G5_10x", "power_pct_naive_G5_10x"]
TOL = {"naive_FPR_pct_by_gene_x_rho_n100": 3.0, "naive_FPR_pct_by_gene_x_size_rho10": 3.0}     # others: 6 points (300 tissues)


def max_diff(a: dict, b: dict, key: str) -> float:
    return max(float(np.max(np.abs(np.asarray(a[x][key], float) - np.asarray(b[x][key], float)))) for x in ("blobs", "regional"))


def run(cfg: dict) -> dict:
    tab = outdir("E0")
    # step 1: the Appendix A script, unchanged, as its own process
    proc = subprocess.run([sys.executable, str(REPO / "spaceclones_toy_reference.py")], capture_output=True, text=True, check=True)
    local = json.loads(proc.stdout[proc.stdout.index("{"):])
    (tab / "reference_local.json").write_text(json.dumps(local, indent=1))
    expected = json.loads((REPO / "toy_reference_expected.json").read_text())
    # step 2: against the expected output of Appendix A
    d_exp = {k: max_diff(local, expected, k) for k in KEYS}
    step2 = all(d_exp[k] <= TOL.get(k, 6.0) for k in KEYS)
    # step 3: the port against the local reference (naive rates within 1.5 points)
    port = sim.Toy().run()
    (tab / "port.json").write_text(json.dumps(port, indent=1))
    d_port = {k: max_diff(port, local, k) for k in KEYS}
    step3 = all(d_port[k] <= 1.5 for k in KEYS[:2])
    res = {"step2_pass": step2, "step3_pass": step3, "max_abs_diff_vs_expected": d_exp, "max_abs_diff_port_vs_local": d_port,
           "exact_match_expected": all(v == 0 for v in d_exp.values()), "exact_match_port": all(v == 0 for v in d_port.values()),
           "toy_same_clone_frac_median": port["same_clone_frac_median"],
           "flags": {"toy_env_drift": not step2, "toy_port_failed": not step3}}
    (tab / "e0_summary.json").write_text(json.dumps(res, indent=1))
    return res
