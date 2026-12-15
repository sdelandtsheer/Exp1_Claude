"""Logical gates G0-G4 and the direction rule (protocol section 11). Each gate writes results/gates/G<n>.json."""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from .config import RESULTS


def _write(name: str, payload: dict) -> dict:
    d = RESULTS / "gates"
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{name}.json").write_text(json.dumps(payload, indent=1, default=float))
    return payload


def g0(admission: pd.DataFrame) -> dict:
    ok = admission[admission["status"].str.startswith("admitted")]
    flags = ok["flags"].fillna("")
    substrates = ok[~flags.str.contains("no_expression")]["dataset"].tolist()
    clone_sets = ok[(ok["clones"].fillna(0) > 0)]["dataset"].tolist()
    route = "TOY" if not substrates else ("NO_CLONES" if not clone_sets else "FULL")
    return _write("G0", {"gate": "G0", "question": "What do the admitted data allow?", "inputs": ["results/admission.tsv"],
                         "substrates": substrates, "clone_labelled": clone_sets,
                         "clone_labelled_with_expression": ok[(ok["clones"].fillna(0) > 0) & ~flags.str.contains("no_expression")]["dataset"].tolist(),
                         "route": route, "branch": {"TOY": "skip E1-E7, outcome F_DATA", "NO_CLONES": "skip E1, E5, E7", "FULL": "run all experiments"}[route]})


def g1(h1: pd.DataFrame | None) -> dict:
    out = {"gate": "G1", "question": "Are real clones compact (H1)?", "inputs": ["results/E1/tables/h1_summary.tsv"],
           "thresholds": {"supported": "median same_clone_frac >= 0.5 for clones of >= 25 cells in at least two datasets",
                          "refuted": "median < 0.2 in every imaging dataset"}}
    if h1 is None or h1.empty:
        out.update(verdict="not_evaluable", numbers={}, branch="E3 runs; primary generator fpp (no templates)")
        return _write("G1", out)
    med = dict(zip(h1["dataset"], h1["median_same_clone_frac"]))
    imaging = h1[h1["imaging"]]
    if sum(v >= 0.5 for v in med.values()) >= 2:
        verdict = "supported"
    elif len(imaging) and (imaging["median_same_clone_frac"] < 0.2).all():
        verdict = "refuted"
    else:
        verdict = "inconclusive"
    out.update(verdict=verdict, numbers={k: round(float(v), 3) for k, v in med.items()},
               n_clones={r["dataset"]: int(r["n_clones"]) for _, r in h1.iterrows()},
               borderline=bool(any(abs(v - 0.5) < 0.05 or abs(v - 0.2) < 0.05 for v in med.values())),
               branch="E3 runs; the generator feeding H2 is transplant where shape templates exist, fpp otherwise")
    return _write("G1", out)


# ----------------------------------------------------------------------------- G2
UNIT_KEYS = ["section", "data_state", "generator", "size", "test", "null", "scenario"]


def _units(d: pd.DataFrame) -> dict | None:
    """Per-unit (null clone) rejection and test counts of the rows of ``d``, summed over gene classes within a
    condition: {condition key: (rejected, tested)}. None if the table carries no per-unit counts."""
    if "rej_units" not in d.columns or d["rej_units"].isna().any():
        return None
    keys = [k for k in UNIT_KEYS if k in d.columns]
    out = {}
    for key, g in d.groupby(keys, sort=True, dropna=False):
        r = [np.asarray(json.loads(x), float) for x in g["rej_units"]]
        n = [np.asarray(json.loads(x), float) for x in g["tests_units"]]
        if len({len(x) for x in r}) != 1:
            return None
        out[key] = (np.sum(r, axis=0), np.sum(n, axis=0))
    return out


def interval_method(d: pd.DataFrame) -> str:
    if d["section"].nunique() >= 3:
        return "bootstrap over sections"
    return "bootstrap over null clones within section" if _units(d) is not None else "Wilson interval on pooled test counts"


def _pooled(d: pd.DataFrame) -> tuple[float, float, float, int]:
    """Pooled rate over rows (weights n_tests) with a 95% interval: bootstrap over sections when there are at
    least three; otherwise bootstrap over null clones within each condition (tests of one clone stay together);
    a Wilson interval on pooled counts only where per-clone counts are missing."""
    k, n = float((d["fpr05"] * d["n_tests"]).sum()), float(d["n_tests"].sum())
    if n == 0:
        return float("nan"), float("nan"), float("nan"), 0
    rate = k / n
    secs = d["section"].unique()
    rng = np.random.default_rng(7)
    units = None if len(secs) >= 3 else _units(d)
    if len(secs) >= 3:
        per = d.assign(k=d["fpr05"] * d["n_tests"]).groupby("section")[["k", "n_tests"]].sum().to_numpy()
        i = rng.integers(len(per), size=(2000, len(per)))
        lo, hi = np.percentile(per[i, 0].sum(1) / per[i, 1].sum(1), [2.5, 97.5])
    elif units is not None:
        ks, ns = np.zeros(2000), np.zeros(2000)
        for r, m in units.values():
            i = rng.integers(len(r), size=(2000, len(r)))
            ks += r[i].sum(1)
            ns += m[i].sum(1)
        lo, hi = np.percentile(ks / np.maximum(ns, 1), [2.5, 97.5])
    else:
        z = 1.96
        c = (rate + z * z / (2 * n)) / (1 + z * z / n)
        h = z * np.sqrt(rate * (1 - rate) / n + z * z / (4 * n * n)) / (1 + z * z / n)
        lo, hi = c - h, c + h
    return rate, float(lo), float(hi), int(len(secs))


def h2_statistic(fpr: pd.DataFrame, platform: str, data_state: str = "as_released", test: str | None = None) -> dict:
    """The H2 statistic of one platform (section 11.2): test T2 (T1 if T2 is absent), primary generator
    (transplant_D6 where it exists, fpp otherwise), clone sizes of 100 and above pooled; the larger of the pooled
    rates for single foreign genes and for summed foreign scores, or top-third intrinsic genes where no
    foreign class exists."""
    d = fpr[(fpr["platform"] == platform) & (fpr["data_state"] == data_state) & (fpr["size"] >= 100)]
    test = test or ("T2" if (d["test"] == "T2").any() else "T1")
    d = d[d["test"] == test]
    gen = "transplant_D6" if (d["generator"] == "transplant_D6").any() else "fpp"
    d = d[d["generator"] == gen]
    out = {"platform": platform, "test": test, "generator": gen, "data_state": data_state}
    cand = {c: _pooled(d[d["gene_class"] == c]) for c in ("foreign", "foreign_score", "intrinsic_high", "all")}
    usable = {c: v for c, v in cand.items() if c in ("foreign", "foreign_score") and v[3] > 0}
    cls = max(usable, key=lambda c: usable[c][0]) if usable else ("intrinsic_high" if cand["intrinsic_high"][3] > 0 else "all")
    r, lo, hi, ns = cand[cls]
    out.update(gene_class=cls, rate=r, lo=lo, hi=hi, n_sections=ns, interval=interval_method(d[d["gene_class"] == cls]),
               by_class={c: {"rate": v[0], "lo": v[1], "hi": v[2], "n_sections": v[3]} for c, v in cand.items()})
    return out


def _contrast(a: pd.DataFrame, b: pd.DataFrame, label: str) -> dict:
    """Difference of pooled rates a - b with a 95% interval: bootstrap over shared sections when there are at
    least three; otherwise bootstrap over null clones (paired where both sides were measured on the same null
    clones); a normal approximation on pooled counts only where per-clone counts are missing."""
    ra, rb = _pooled(a), _pooled(b)
    if ra[3] == 0 or rb[3] == 0:
        return {"contrast": label, "computed": False}
    diff = ra[0] - rb[0]
    secs = np.intersect1d(a["section"].unique(), b["section"].unique())
    rng = np.random.default_rng(11)
    ua, ub = (None, None) if len(secs) >= 3 else (_units(a), _units(b))
    if len(secs) >= 3:
        pa = a.assign(k=a["fpr05"] * a["n_tests"]).groupby("section")[["k", "n_tests"]].sum().loc[secs].to_numpy()
        pb = b.assign(k=b["fpr05"] * b["n_tests"]).groupby("section")[["k", "n_tests"]].sum().loc[secs].to_numpy()
        i = rng.integers(len(secs), size=(2000, len(secs)))
        lo, hi = np.percentile(pa[i, 0].sum(1) / pa[i, 1].sum(1) - pb[i, 0].sum(1) / pb[i, 1].sum(1), [2.5, 97.5])
        how = "bootstrap over sections"
    elif ua is not None and ub is not None:
        # conditions are matched on (section, generator, size); the data state or gene class may differ between the sides
        strip = lambda key, d: tuple(v for k, v in zip([k for k in UNIT_KEYS if k in d.columns], key) if k in ("section", "generator", "size"))
        ma, mb = {strip(k, a): v for k, v in ua.items()}, {strip(k, b): v for k, v in ub.items()}
        paired = set(ma) == set(mb) and len(ma) == len(ua) and len(mb) == len(ub) and all(len(ma[k][0]) == len(mb[k][0]) for k in ma)
        ka, na, kb, nb = np.zeros(2000), np.zeros(2000), np.zeros(2000), np.zeros(2000)
        if paired:
            for key in ma:
                i = rng.integers(len(ma[key][0]), size=(2000, len(ma[key][0])))
                ka += ma[key][0][i].sum(1)
                na += ma[key][1][i].sum(1)
                kb += mb[key][0][i].sum(1)
                nb += mb[key][1][i].sum(1)
        else:
            for (r, m) in ua.values():
                i = rng.integers(len(r), size=(2000, len(r)))
                ka += r[i].sum(1)
                na += m[i].sum(1)
            for (r, m) in ub.values():
                i = rng.integers(len(r), size=(2000, len(r)))
                kb += r[i].sum(1)
                nb += m[i].sum(1)
        lo, hi = np.percentile(ka / np.maximum(na, 1) - kb / np.maximum(nb, 1), [2.5, 97.5])
        how = "bootstrap over null clones" + (", paired (same null clones on both sides)" if paired else "")
    else:
        na, nb = a["n_tests"].sum(), b["n_tests"].sum()
        se = np.sqrt(ra[0] * (1 - ra[0]) / na + rb[0] * (1 - rb[0]) / nb)
        lo, hi = diff - 1.96 * se, diff + 1.96 * se
        how = "normal approximation on pooled counts (fewer than three sections; ignores dependence)"
    return {"contrast": label, "computed": True, "rate_a": ra[0], "rate_b": rb[0], "difference": float(diff), "lo": float(lo), "hi": float(hi),
            "n_sections": int(len(secs)), "interval": how, "predicted_direction": bool(diff > 0 and lo > 0)}


def g2(fpr: pd.DataFrame | None, status: str) -> dict:
    out = {"gate": "G2", "question": "Are naive tests miscalibrated on real tissue (H2), why (H3), and do corrections suffice?",
           "inputs": ["results/E3/tables/fpr.parquet"],
           "thresholds": {"H2 supported": ">= 15% on at least two platforms", "H2 refuted": "<= 7.5% on every platform, at least two evaluated",
                          "H3": "at least two contrasts in the predicted direction (difference > 0 with a 95% interval excluding 0)",
                          "corrections_sufficient": "on every platform with H2 statistic >= 15%, a correction arm brings it to <= 7.5%"}}
    if fpr is None or fpr.empty or status == "failed":
        out.update(H2="not_evaluable", H3="not_evaluable", corrections_sufficient="not_evaluable", branch="skip E4-E7; outcome F_E3")
        return _write("G2", out)
    stats_ = [h2_statistic(fpr, p) for p in sorted(fpr["platform"].unique())]
    stats_ = [s for s in stats_ if s["n_sections"] > 0]
    rates = [s["rate"] for s in stats_]
    if sum(r >= 0.15 for r in rates) >= 2:
        h2 = "supported"
    elif len(rates) >= 2 and all(r <= 0.075 for r in rates):
        h2 = "refuted"
    elif not rates:
        h2 = "not_evaluable"
    else:
        h2 = "inconclusive"
    # H3 contrasts, on sections that have foreign classes
    prim = fpr[(fpr["test"] == "T2") & (fpr["size"] >= 100)]
    prim = prim[prim["generator"] == ("transplant_D6" if (prim["generator"] == "transplant_D6").any() else "fpp")]
    rel = prim[prim["data_state"] == "as_released"]
    has_f = rel[rel["gene_class"].isin(["foreign", "foreign_score"])]["section"].unique()
    relf = rel[rel["section"].isin(has_f)]
    contrasts = [_contrast(relf[relf["gene_class"] == "foreign"], relf[relf["gene_class"].isin(["intrinsic_high", "intrinsic_low"])],
                           "foreign genes minus intrinsic genes (as released)")]
    nuc = prim[prim["data_state"] == "nucleus_only"]
    fcls = ["foreign", "foreign_score"]
    contrasts.append(_contrast(rel[rel["section"].isin(nuc["section"].unique()) & rel["gene_class"].isin(fcls)], nuc[nuc["gene_class"].isin(fcls)],
                               "foreign genes and scores: as released minus nucleus-only"))
    contrasts.append({"contrast": "Slide-seq minus Slide-tags on the same tumours", "computed": False, "reason": "dataset D4 unreachable"})
    comp = [c for c in contrasts if c["computed"]]
    n_pred = sum(c["predicted_direction"] for c in comp)
    h3 = "not_evaluable" if len(comp) < 2 else ("supported" if n_pred >= 2 else ("refuted" if n_pred == 0 else "inconclusive"))
    # corrections
    arms = []
    for s in stats_:
        if s["rate"] >= 0.15:
            best = None
            for state_, test in (("nucleus_only", "T2"), ("orm_filter", "T2"), ("orm_filter+covariate", "T6cov")):
                c = h2_statistic(fpr, s["platform"], state_, test)
                if c["n_sections"] > 0:
                    arms.append({"platform": s["platform"], "arm": state_, "test": test, "gene_class": c["gene_class"], "rate": c["rate"], "n_sections": c["n_sections"]})
                    best = c["rate"] if best is None else min(best, c["rate"])
            s["best_corrected_rate"] = best
    need = [s for s in stats_ if s["rate"] >= 0.15]
    if not arms:
        corr = "not_evaluable"
    else:
        corr = bool(need) and all(s.get("best_corrected_rate") is not None and s["best_corrected_rate"] <= 0.075 for s in need)
    borderline = any((s["lo"] <= t <= s["hi"]) for s in stats_ for t in (0.075, 0.15))
    branch = {"refuted": "E4 in reduced form; E5 skipped", "supported": "E4 in full", "inconclusive": "E4 in full", "not_evaluable": "skip E4-E7; outcome F_E3"}[h2]
    out.update(H2=h2, H3=h3, corrections_sufficient=corr, borderline=bool(borderline), h2_statistics=stats_, h3_contrasts=contrasts,
               correction_arms=arms, partial=(status == "partial"), branch=branch)
    return _write("G2", out)


# ----------------------------------------------------------------------------- G3, G4, direction
def g3(selection: dict | None) -> dict:
    out = {"gate": "G3", "question": "Is there a calibrated null (H4)?", "inputs": ["results/E4/tables/selection.json"],
           "thresholds": {"calibrated": "pooled false-positive rate within 3-7% on every platform and scenario", "approximate": "within 2-10%"}}
    if not selection:
        out.update(H4="not_evaluable", null_quality="none", selected_null=None, branch="E5 and E6 use N4; results exploratory")
        return _write("G3", out)
    q = selection["null_quality"]
    out.update(H4={"calibrated": "supported", "approximate": "inconclusive", "none": "refuted"}[q], null_quality=q,
               selected_null=selection["selected_null"], quality_by_null=selection["quality"], range_by_null=selection.get("range"),
               power_at_20pct_size100=selection["power20"], range_by_size=selection.get("range_by_size"),
               size_specific_violation=selection.get("size_specific_violation"),
               borderline=bool((selection.get("size_specific_violation") or {}).get(selection["selected_null"], False)),
               branch="E5 and E6 use the selected null" if q != "none" else "E5 and E6 use N4; results exploratory")
    return _write("G3", out)


def g4(calls: pd.DataFrame | None, fidelity: pd.DataFrame | None, retention: pd.DataFrame | None, selection: dict | None, flags: dict) -> dict:
    out = {"gate": "G4", "question": "Do published calls change (H5), and does the null keep real effects?",
           "inputs": ["results/E5/tables/calls.parquet", "results/E5/tables/fidelity.tsv", "results/E6/tables/retention.tsv", "results/E4/tables/power.parquet"],
           "thresholds": {"H5 supported": ">= 25% of calls change in a study with fidelity ok", "H5 refuted": "< 10% in every such study",
                          "too_conservative": "selected null detects the 20% spike-in in fewer than half as many cases as N0, or retains fewer than half of known effects in every evaluable positive control"}}
    h5, per_study = "not_evaluable", {}
    if calls is not None and fidelity is not None and len(calls):
        okst = fidelity[fidelity["fidelity"] == "ok"]["study"].tolist()
        for s in okst:
            c = calls[calls["study"] == s]
            if len(c) >= 5:
                per_study[s] = {"n_calls": int(len(c)), "share_changed": float(c["changed"].mean())}
        if per_study:
            sh = [v["share_changed"] for v in per_study.values()]
            h5 = "supported" if max(sh) >= 0.25 else ("refuted" if max(sh) < 0.10 else "inconclusive")
    tc = None
    sel = (selection or {}).get("selected_null")
    if selection and sel and "N0" in selection.get("power20", {}):
        tc = bool(selection["power20"][sel] < 0.5 * selection["power20"]["N0"])
    ret = {}
    if retention is not None and len(retention):
        ev = retention[retention["evaluable"]]
        ret = {r["control"]: r["retained_share"] for _, r in ev.iterrows()}
        if len(ev):
            tc = bool(tc) or bool((ev["retained_share"] < 0.5).all())
    out.update(H5=h5, per_study=per_study, too_conservative=tc, positive_control_retention=ret,
               power_ratio={"selected": sel, "power20_selected": (selection or {}).get("power20", {}).get(sel), "power20_N0": (selection or {}).get("power20", {}).get("N0")})
    return _write("G4", out)


def direction(st: dict) -> str:
    v, f = st["verdicts"], st["flags"]
    if (st.get("outcome") or "").startswith("F_"):
        return "T"
    if v.get("H2") == "refuted":
        return "D"
    if f.get("null_quality") == "none":
        return "W"
    if f.get("corrections_sufficient") is True:
        return "C"
    if v.get("H3") == "supported":
        return "A"
    return "B"
