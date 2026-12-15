"""E3: null clones on real tissue (protocol section 8).

For every section: instrument check on scattered labels, then false-positive rates of the naive tests for
null clones from each generator and size. Null clones are saved for E4.
"""
from __future__ import annotations

import json
import time

import numpy as np
import pandas as pd

from spaceclones import clones as cl
from spaceclones import io, prep, stats
from spaceclones.config import DATA, outdir

import e1
import e2

LEVELS = {
    "L3": {"sizes": [25, 100, 400, 1600], "generators": ["scattered", "fpp", "fpp_d25", "fpp_d50", "transplant_D6", "transplant_D1"], "n": 200, "per_dataset": 5, "tests": ["T1", "T2", "T3", "T4", "T5", "T6"]},
    "L2": {"sizes": [25, 100, 400], "generators": ["scattered", "fpp", "transplant_D6", "transplant_D1"], "n": 200, "per_dataset": 3, "tests": ["T1", "T2", "T3", "T4", "T5", "T6"]},
    "L1": {"sizes": [100, 400], "generators": ["scattered", "transplant_D6"], "n": 100, "per_dataset": 2, "tests": ["T1", "T2", "T5"]},
}
CLONE_DIR = DATA / "derived" / "E3_clones"
HIST_BINS = np.linspace(0, 1, 21)


def disjoint_sets(clones: list, k: int, max_sets: int = 10) -> list[list]:
    """Greedy sets of k mutually disjoint clones, taken in generation order."""
    sets, cur, used = [], [], set()
    for c in clones:
        s = set(c.tolist())
        if used.isdisjoint(s):
            cur.append(c)
            used |= s
            if len(cur) == k:
                sets.append(cur)
                cur, used = [], set()
                if len(sets) == max_sets:
                    break
    return sets


def make_clones(gen: str, size: int, n: int, pr: prep.Prepared, rng, cfg: dict) -> list:
    N = pr.adj.shape[0]
    if gen == "scattered":
        return cl.gen_scattered(N, size, n, rng)
    if gen.startswith("fpp"):
        base = cl.gen_fpp(pr.adj, size, n, rng)
        if gen == "fpp":
            return base
        delta = int(gen.split("_d")[1]) / 100
        return [cl.disperse(c, delta, pr.xy, pr.tree, cfg["disperse_radius_units"] * pr.unit, rng) for c in base]
    if gen.startswith("transplant"):
        tpl = e1.load_templates(25 if size < 50 else 100, gen.split("_")[1])
        if not tpl or size not in (25, 100):
            return []
        tpl = [t for t in tpl if len(t) <= 0.25 * N]
        return cl.gen_transplant(tpl, pr.xy, pr.tree, pr.unit, n, rng) if tpl else []
    raise ValueError(gen)


def summarise(p: np.ndarray, gclass: np.ndarray, base: dict, test: str, means=None, mu=None) -> list[dict]:
    """One row per gene class: false-positive rates, BH hits per clone, p-value histogram, direction."""
    rows = []
    q = stats.bh(p)                                             # BH across all tested genes within each clone
    for c in list(pd.unique(gclass)) + ["all"]:
        cols = np.ones(len(gclass), bool) if c == "all" else gclass == c
        pc = p[:, cols]
        ok = np.isfinite(pc)
        if not ok.any():
            continue
        hits = np.nansum(q[:, cols] < 0.05, axis=1)
        r = {**base, "test": test, "gene_class": c, "n_tests": int(ok.sum()), "n_genes": int(cols.sum()),
             "fpr05": float(np.mean(pc[ok] < 0.05)), "fpr01": float(np.mean(pc[ok] < 0.01)),
             "bh_hits_median": float(np.median(hits)), "bh_hits_p90": float(np.percentile(hits, 90)), "clones_with_hit": float(np.mean(hits > 0)),
             "p_hist": json.dumps(np.histogram(pc[ok], HIST_BINS)[0].tolist()),
             # per null clone (per set of clones for T3 and T4): tests rejected at 0.05 and tests made, for intervals by bootstrap over clones
             "rej_units": json.dumps(np.nansum(pc < 0.05, axis=1).astype(int).tolist()), "tests_units": json.dumps(ok.sum(1).astype(int).tolist())}
        if means is not None:
            sig = (pc < 0.05) & ok
            r["share_lower_among_sig"] = float(np.mean((means[:, cols] < mu[cols])[sig])) if sig.any() else float("nan")
        rows.append(r)
    return rows


def orm(pr: prep.Prepared) -> np.ndarray:
    """Overlap ratio metric per gene, re-implemented after Vasconcelos 2026: mean count of the gene in the
    non-eligible cells that neighbour eligible cells, over its mean count in eligible cells. The filter keeps
    genes with ORM < 1; summed foreign scores are removed by construction."""
    G, ng = pr.Y.shape[1], pr.counts.shape[1]
    out = np.zeros(G)
    if pr.L_other is None or pr.n_other_nb is None or pr.n_other_nb.sum() == 0:
        return out
    nb_mean = np.expm1(pr.L_other[:, :ng].astype(np.float64)).sum(0) / pr.n_other_nb.sum()
    own_mean = np.asarray(pr.counts.mean(0)).ravel()
    out[:ng] = np.divide(nb_mean, own_mean, out=np.full(ng, np.inf), where=own_mean > 0)
    out[ng:] = np.inf
    return out


def run_section(path, cfg: dict, level: str, instrument_only: bool = False, alt_counts=None, data_state: str = "as_released") -> dict:
    """``alt_counts`` (cells x genes, aligned with the section) re-runs the identical design on another count
    matrix, e.g. nucleus-only counts; rows are then labelled with ``data_state``."""
    t0 = time.time()
    L = LEVELS[level]
    a = io.read_section(path)
    rng = e2.section_rng(cfg, path)
    pr = prep.prepare(a, cfg, rng)
    del a
    if alt_counts is not None:
        pr = prep.with_counts(pr, alt_counts, data_state)
    N, G = pr.Y.shape
    base0 = {"dataset": pr.dataset, "section": pr.name, "platform": pr.platform, "n_eligible": N, "level": level}
    mu = pr.Y.mean(0, dtype=np.float64)
    R, ties = stats.rank_matrix(pr.Y)
    reg = stats.SpatialRegression(pr.xy, pr.Y) if "T6" in L["tests"] else None
    reg_cov = stats.SpatialRegression(pr.xy, pr.Y, pr.L_other) if ("T6" in L["tests"] and pr.L_other is not None) else None
    keep_orm = orm(pr) < 1.0
    k = cfg["clone_set_size"]

    def all_tests(clones, base, with_sets=True):
        rows = []
        M = cl.indicator(clones, N)
        means, sizes = stats.clone_means(M, pr.Y)
        out = {"T1": stats.t1_wilcoxon(M, R, ties), "T2": stats.t2_permutation(means, sizes, pr.Y, rng, cfg["n_perm_t2"])}
        if "T5" in L["tests"]:
            out["T5"] = stats.t5_clone_unit(means, k)
        if reg is not None:
            out["T6"] = reg.test(M)
        for t, p in out.items():
            rows += summarise(p, pr.gene_class, {**base, "data_state": data_state}, t, means, mu)
        if reg_cov is not None:
            p = reg_cov.test(M)
            rows += summarise(p, pr.gene_class, {**base, "data_state": data_state}, "T6cov", means, mu)
            pf = np.where(keep_orm[None, :], p, np.nan)
            rows += summarise(pf, pr.gene_class, {**base, "data_state": "orm_filter+covariate"}, "T6cov", means, mu)
            pf2 = np.where(keep_orm[None, :], out["T2"], np.nan)
            rows += summarise(pf2, pr.gene_class, {**base, "data_state": "orm_filter"}, "T2", means, mu)
        if with_sets and "T3" in L["tests"]:
            sets = disjoint_sets(clones, k)
            if sets:
                res = [stats.t3_t4_scramble(pr.Y, s, rng, cfg["n_scramble_t3"]) for s in sets]
                p3, p4 = np.vstack([r["p_t3"] for r in res]), np.vstack([r["p_t4"] for r in res])
                sc = np.vstack([r["clone_score"] for r in res])
                for t, p in (("T3", p3), ("T4", p4)):
                    rr = summarise(p, pr.gene_class, {**base, "data_state": data_state}, t)
                    for r in rr:
                        r["n_sets"] = len(sets)
                        if t == "T3":
                            cols = np.ones(G, bool) if r["gene_class"] == "all" else pr.gene_class == r["gene_class"]
                            called = (sc[:, cols] >= 2) & (np.minimum(p3[:, cols] * G, 1) < 0.01)
                            r["spacebar_called_rate"], r["median_clone_score"] = float(called.mean()), float(np.median(sc[:, cols]))
                    rows += rr
        return rows

    # step 0: instrument check on scattered labels (200 clones of 100 cells, or a quarter of the eligible cells if fewer)
    n_ic = min(100, N // 8)
    ic = all_tests(cl.gen_scattered(N, n_ic, 200, rng), {**base0, "generator": "scattered_check", "size": n_ic})
    inst = [{"dataset": pr.dataset, "section": pr.name, "platform": pr.platform, "test": r["test"], "fpr05": r["fpr05"], "n_tests": r["n_tests"],
             "data_state": data_state, "passed": bool(0.03 <= r["fpr05"] <= 0.07)} for r in ic
            if r["gene_class"] == "all" and r["data_state"] == data_state and r["test"] not in ("T3", "T4")]
    if "T3" in L["tests"]:
        inst += instrument_sets(pr, cfg, path, data_state)
    rows = []
    if not instrument_only:
        CLONE_DIR.mkdir(parents=True, exist_ok=True)
        for gen in L["generators"]:
            for size in L["sizes"]:
                if size > 0.25 * N:
                    continue
                clones = make_clones(gen, size, L["n"], pr, rng, cfg)
                if len(clones) < k:
                    continue
                scf = float(np.mean([cl.same_clone_frac(c, pr.adj) for c in clones[:50]]))
                rows += all_tests(clones, {**base0, "generator": gen, "size": size, "n_clones": len(clones), "same_clone_frac": scf})
                if alt_counts is None:
                    np.savez_compressed(CLONE_DIR / f"{pr.dataset}__{pr.name}__{gen}__{size}.npz", **{f"c{i}": c for i, c in enumerate(clones)})
    return {"rows": rows, "instrument": inst, "seconds": time.time() - t0, "section": pr.name, "dataset": pr.dataset,
            "n_genes_by_class": pd.Series(pr.gene_class).value_counts().to_dict(), "n_orm_removed": int((~keep_orm).sum())}


def instrument_sets(pr: prep.Prepared, cfg: dict, path, data_state: str = "as_released", n_sets: int = 20) -> list[dict]:
    """Instrument check of the set-based tests T3 and T4: ``n_sets`` sets of mutually disjoint scattered labels.

    Independent scattered clones are almost never disjoint, so the greedy sets used for compact clones yield too
    few sets here (first attempt: one to three sets per section, sampling error larger than the 3-7% window).
    This check draws the sets directly and uses its own random stream, so the main stream is unchanged."""
    N, k = pr.Y.shape[0], cfg["clone_set_size"]
    n = min(100, N // (2 * k))
    if n < 5:
        return []
    rng = np.random.default_rng([cfg["seed"], 303, e2.hash_name(path.stem) % (2**31), int(data_state != "as_released")])
    res = [stats.t3_t4_scramble(pr.Y, s, rng, cfg["n_scramble_t3"]) for s in cl.gen_scattered_sets(N, n, k, n_sets, rng)]
    out = []
    for t, key in (("T3", "p_t3"), ("T4", "p_t4")):
        p = np.vstack([r[key] for r in res])
        per_set = (p < 0.05).mean(1)
        rate = float(per_set.mean())
        se = float(per_set.std(ddof=1) / np.sqrt(len(per_set)))
        out.append({"dataset": pr.dataset, "section": pr.name, "platform": pr.platform, "test": t, "fpr05": rate, "n_tests": int(p.size),
                    "data_state": data_state, "passed": bool(0.03 <= rate <= 0.07), "n_sets": n_sets, "clone_size": n, "se_over_sets": se})
    return out


def instrument_sets_for(path, cfg: dict, alt_counts=None, data_state: str = "as_released") -> list[dict]:
    """The same check for a section given by path (used to complete parts written before the check existed)."""
    pr = prep.prepare(io.read_section(path), cfg, e2.section_rng(cfg, path))
    if alt_counts is not None:
        pr = prep.with_counts(pr, alt_counts, data_state)
    return instrument_sets(pr, cfg, path, data_state)


def sections_for_level(level: str) -> list:
    per = LEVELS[level]["per_dataset"]
    return [p for ds in e2.SUBSTRATES for p in sorted((DATA / "processed" / ds).glob("*.h5ad"))[:per]]


def choose_level(pilot_seconds_l2: float, cfg: dict, used_core_hours: float) -> tuple[str, dict]:
    """Highest ladder level whose projected cost fits E3's share of the budget (pilot timed at L2 on one section)."""
    share = cfg["budget_shares"]["E3"] * cfg["budget_core_hours"] * (1 - cfg["finaliser_reserve"])
    rel = {"L3": 2.2, "L2": 1.0, "L1": 0.25}                    # cost per section relative to L2 (generators x sizes x tests)
    proj = {lv: pilot_seconds_l2 * rel[lv] * len(sections_for_level(lv)) / 3600 for lv in LEVELS}
    for lv in ("L3", "L2", "L1"):
        if proj[lv] <= share:
            return lv, {"share_core_hours": share, "projected_core_hours": proj}
    return "L1", {"share_core_hours": share, "projected_core_hours": proj, "note": "even L1 exceeds the share: run until the share is spent"}


def save(results: list[dict], level: str, scale: dict) -> None:
    tab = outdir("E3")
    rows = []
    for res in results:
        mode = res.get("mode", "as_released")
        for r in res["rows"]:
            if mode != "as_released" and r["data_state"].startswith("orm_filter"):
                continue                                         # the filter arms are defined on the released counts only
            rows.append(r)
    fpr = pd.DataFrame(rows)
    inst = pd.DataFrame([r for res in results for r in res["instrument"]])
    # a test that failed its instrument check on a substrate is dropped from that substrate's rows (protocol E3 step 0)
    bad = inst[~inst["passed"]][["section", "test", "data_state"]].drop_duplicates()
    if len(bad) and len(fpr):
        key = fpr[["section", "test", "data_state"]].merge(bad.assign(_bad=True), how="left", on=["section", "test", "data_state"])["_bad"].fillna(False).to_numpy(bool)
        fpr[key].to_parquet(tab / "fpr_dropped_tests.parquet")
        fpr = fpr[~key].reset_index(drop=True)
    fpr.to_parquet(tab / "fpr.parquet")
    inst.to_csv(tab / "instrument_check.tsv", sep="\t", index=False)
    derive_tables(fpr)
    rel = [r for r in results if r.get("mode", "as_released") == "as_released"]
    (tab / "scale.json").write_text(json.dumps({"level": level, **scale, "sections": [f"{r['dataset']}/{r['section']}" for r in rel],
                                                 "arms": sorted({r.get("mode", "as_released") for r in results}),
                                                 "seconds_per_task": {f"{r['section']}[{r.get('mode', 'as_released')}]": round(r["seconds"], 1) for r in results},
                                                 "genes_by_class": {r["section"]: r["n_genes_by_class"] for r in rel},
                                                 "orm_removed": {r["section"]: r["n_orm_removed"] for r in rel}}, indent=1))


def derive_tables(fpr: pd.DataFrame) -> None:
    """fdr_hits.parquet and direction.tsv (protocol E3 'Writes'), both views of fpr.parquet."""
    tab = outdir("E3")
    if fpr.empty:
        return
    keys = ["dataset", "section", "platform", "data_state", "generator", "size", "test", "gene_class"]
    fpr[keys + ["n_clones", "bh_hits_median", "bh_hits_p90", "clones_with_hit", "n_genes"]].to_parquet(tab / "fdr_hits.parquet")
    d = fpr[(fpr["test"].isin(["T1", "T2"])) & fpr["gene_class"].isin(["foreign", "foreign_score"]) & fpr["share_lower_among_sig"].notna()].copy()
    d["n_sig"] = d["fpr05"] * d["n_tests"]
    d["n_lower"] = d["share_lower_among_sig"] * d["n_sig"]
    g = d.groupby(["platform", "data_state", "test", "generator", "size", "gene_class"]).agg(n_sig=("n_sig", "sum"), n_lower=("n_lower", "sum"), n_sections=("section", "nunique")).reset_index()
    g["share_lower"] = g["n_lower"] / g["n_sig"].where(g["n_sig"] > 0)
    g.to_csv(tab / "direction.tsv", sep="\t", index=False)
