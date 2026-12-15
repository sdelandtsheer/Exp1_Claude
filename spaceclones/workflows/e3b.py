"""E3 supplement (an addition to the protocol, exploratory): variance inflation and effective sample size.

For a gene with spatial autocorrelation the mean over a compact clone varies more from place to place than the
mean over the same number of randomly chosen cells. The ratio of the two variances is the variance inflation
factor (VIF); n / VIF is the clone's effective sample size for that gene. If clone means are roughly normal,
a test that assumes independent cells has a false-positive rate of 2 * Phi(-z_alpha / sqrt(VIF)), which this
step compares with the rate observed for the same null clones.
"""
from __future__ import annotations

import time

import numpy as np
import pandas as pd
from scipy import stats as sps

from spaceclones import clones as cl
from spaceclones import io, prep, stats
from spaceclones.config import outdir

import e2
import e3
import e4

GENERATORS = ["scattered", "fpp", "fpp_d25", "fpp_d50", "transplant_D6"]
SCORE_CUTS = (1.5, 2.0, 3.0)


def clone_scores(pr: prep.Prepared, cfg: dict, path) -> list[dict]:
    """Clone score of Kinsler 2026 (range of clone means over its mean under scrambled labels) for sets of 20
    disjoint null clones: how often does a null set exceed the published effect-size threshold of 2?

    The published rule also asks for a Bonferroni-adjusted empirical p below 0.01, which needs about 100 x genes
    scrambles; with the 1,000 scrambles used here the smallest attainable p is 1/1,001, so the p-value part is
    reported as 'the observed range exceeds every scramble'."""
    k, N, G = cfg["clone_set_size"], pr.Y.shape[0], pr.Y.shape[1]
    rng = np.random.default_rng([cfg["seed"], 707, e2.hash_name(path.stem) % (2**31)])
    floor = 1.0 / (cfg["n_scramble_t3"] + 1)
    rows = []
    for gen in ("scattered", "fpp", "transplant_D6"):
        for size in (25, 100, 400):
            if gen == "scattered":
                n = min(size, N // (2 * k))
                sets = cl.gen_scattered_sets(N, n, k, 8, rng) if n == size else []
            else:
                sets = e3.disjoint_sets(e4.load_clones(pr, gen, size, 10**6), k, max_sets=8)
            if not sets:
                continue
            res = [stats.t3_t4_scramble(pr.Y, s, rng, cfg["n_scramble_t3"]) for s in sets]
            sc, p3 = np.vstack([r["clone_score"] for r in res]), np.vstack([r["p_t3"] for r in res])
            for c in list(pd.unique(pr.gene_class)) + ["all"]:
                cols = np.ones(G, bool) if c == "all" else pr.gene_class == c
                v, pv = sc[:, cols], p3[:, cols]
                row = {"dataset": pr.dataset, "section": pr.name, "platform": pr.platform, "generator": gen, "size": size, "gene_class": c,
                       "n_sets": len(sets), "n_tests": int(v.size), "score_median": float(np.median(v)), "score_p95": float(np.percentile(v, 95)),
                       "score_p99": float(np.percentile(v, 99)), "score_max": float(v.max()), "share_p_at_floor": float((pv <= floor + 1e-12).mean())}
                for cut in SCORE_CUTS:
                    row[f"share_score_ge_{cut}"] = float((v >= cut).mean())
                    row[f"share_score_ge_{cut}_and_p_floor"] = float(((v >= cut) & (pv <= floor + 1e-12)).mean())
                rows.append(row)
    return rows


def run_section(path, cfg: dict) -> dict:
    t0 = time.time()
    pr = prep.prepare(io.read_section(path), cfg, e2.section_rng(cfg, path))
    N, G = pr.Y.shape
    mi = prep.morans_i(pr.adj, pr.Y)
    s2 = pr.Y.var(0, ddof=1, dtype=np.float64)
    z = sps.norm.isf(cfg["alpha"] / 2)
    rows = []
    for gen in GENERATORS:
        for size in (25, 100, 400, 1600):
            clones = e4.load_clones(pr, gen, size, 10**6)
            if len(clones) < 50:
                continue
            means, sizes = stats.clone_means(cl.indicator(clones, N), pr.Y)
            expected = s2 / size * (N - size) / (N - 1)
            with np.errstate(divide="ignore", invalid="ignore"):
                vif = np.where(expected > 0, means.var(0, ddof=1) / expected, np.nan)
            obs = (stats.t2_normal(means, sizes, pr.Y) < cfg["alpha"]).mean(0)
            pred = 2 * sps.norm.sf(z / np.sqrt(np.where(vif > 0, vif, np.nan)))
            for g in range(G):
                rows.append({"dataset": pr.dataset, "section": pr.name, "platform": pr.platform, "generator": gen, "size": size, "n_clones": len(clones),
                             "gene": str(pr.genes[g]), "gene_class": str(pr.gene_class[g]), "moran_i": float(mi[g]), "vif": float(vif[g]),
                             "n_eff": float(size / vif[g]) if vif[g] > 0 else float("nan"), "fpr_observed": float(obs[g]), "fpr_predicted": float(pred[g])})
    return {"rows": rows, "scores": clone_scores(pr, cfg, path), "seconds": time.time() - t0, "section": pr.name}


def run(cfg: dict) -> dict:
    import json

    scale = json.loads((outdir("E3") / "scale.json").read_text())
    done = {s.split("/")[1] for s in scale["sections"]}
    paths = [p for p in e3.sections_for_level(scale["level"]) if p.stem.split("__", 1)[1] in done]
    res = [run_section(p, cfg) for p in paths]
    tab = pd.DataFrame([r for x in res for r in x["rows"]])
    tab.to_parquet(outdir("E3") / "variance_inflation.parquet")
    pd.DataFrame([r for x in res for r in x["scores"]]).to_csv(outdir("E3") / "clone_score_null.tsv", sep="\t", index=False)
    ok = tab[np.isfinite(tab["vif"]) & (tab["generator"] != "scattered")]
    summ = ok.groupby(["platform", "generator", "size", "gene_class"]).agg(n_genes=("gene", "size"), n_sections=("section", "nunique"), vif_median=("vif", "median"),
                                                                           n_eff_median=("n_eff", "median"), fpr_observed=("fpr_observed", "mean"),
                                                                           fpr_predicted=("fpr_predicted", "mean")).reset_index()
    summ.to_csv(outdir("E3") / "variance_inflation_summary.tsv", sep="\t", index=False)
    rho = {}
    for (gen, size), d in ok.groupby(["generator", "size"]):
        d = d[np.isfinite(d["fpr_predicted"])]
        if len(d) > 20:
            rho[f"{gen}_{size}"] = {"spearman_observed_vs_predicted": float(sps.spearmanr(d["fpr_observed"], d["fpr_predicted"]).statistic),
                                    "spearman_vif_vs_moran": float(sps.spearmanr(d["vif"], d["moran_i"]).statistic),
                                    "mean_abs_error_points": float(100 * np.mean(np.abs(d["fpr_observed"] - d["fpr_predicted"]))), "n_gene_sections": int(len(d))}
    (outdir("E3") / "variance_inflation_fit.json").write_text(json.dumps(rho, indent=1))
    return {"seconds": sum(r["seconds"] for r in res), "n_rows": len(tab), "fit": rho}
