"""E4: geometry-preserving nulls: calibration, misspecification, power, rule-based selection (protocol section 8)."""
from __future__ import annotations

import json
import time

import numpy as np
import pandas as pd
from scipy import sparse
from scipy import stats as sps

from spaceclones import clones as cl
from spaceclones import io, nulls, prep, stats
from spaceclones.config import outdir

import e2
import e3

NULLS = ["N0", "N1", "N2", "N3", "N4"]
EFFECTS = [0.05, 0.10, 0.20, 0.40]
HIST_BINS = np.linspace(0, 1, 21)


def corrupt(clone: np.ndarray, adj: sparse.csr_matrix, rng, frac: float = 0.10) -> np.ndarray:
    """Swap a fraction of the clone's cells for graph neighbours outside the clone (label noise)."""
    clone = clone.copy()
    inside = set(clone.tolist())
    for k in rng.choice(len(clone), size=max(1, int(round(frac * len(clone)))), replace=False):
        nb = [int(v) for v in adj.indices[adj.indptr[clone[k]]:adj.indptr[clone[k] + 1]] if int(v) not in inside]
        if nb:
            new = nb[int(rng.integers(len(nb)))]
            inside.discard(int(clone[k]))
            inside.add(new)
            clone[k] = new
    return clone


class Section:
    """Everything the nulls need for one section, with per-size caches."""

    def __init__(self, pr: prep.Prepared, cfg: dict, rng):
        self.pr, self.cfg, self.rng = pr, cfg, rng
        self.B = cfg["mc_draws"]
        self.mu = pr.Y.mean(0, dtype=np.float64)
        self._perm, self._pool = {}, {}
        ng = pr.counts.shape[1]
        intr = np.flatnonzero(np.isin(pr.gene_class[:ng], ["intrinsic_high", "intrinsic_low"]))
        self.spike_genes = np.sort(rng.choice(intr, size=min(50, len(intr)), replace=False))
        # smoothed expectation: mean count over the cell and its graph neighbours
        A = pr.adj + sparse.identity(pr.adj.shape[0], format="csr", dtype=np.float32)
        deg = np.asarray(A.sum(1)).ravel()
        self.smooth = (sparse.diags(1.0 / deg) @ A @ pr.counts[:, self.spike_genes]).toarray()
        self.target = float(np.median(pr.totals[pr.totals > 0]))

    def perm_null(self, n: int) -> np.ndarray:
        """Sorted absolute deviations of the mean of n random cells (shared by all clones of size n)."""
        if n not in self._perm:
            N, P = self.pr.Y.shape[0], self.cfg["n_perm_t2"]
            sub = np.concatenate([self.rng.choice(N, size=n, replace=False) for _ in range(P)])
            ind = sparse.csr_matrix((np.ones(sub.size, np.float32), (np.repeat(np.arange(P), n), sub)), shape=(P, N))
            self._perm[n] = np.sort(np.abs(np.asarray(ind @ self.pr.Y) / n - self.mu), axis=0)
        return self._perm[n]

    def p_n0(self, obs: np.ndarray, n: int) -> np.ndarray:
        null = self.perm_null(n)
        P = null.shape[0]
        dev = np.abs(obs - self.mu)
        ge = np.array([P - np.searchsorted(null[:, g], dev[g] - 1e-12, side="left") for g in range(len(dev))])
        return (1 + ge) / (P + 1)

    def fpp_pool(self, n: int):
        if n not in self._pool:
            self._pool[n] = nulls.reference_means(cl.gen_fpp(self.pr.adj, n, self.B, self.rng), self.pr.Y)
        return self._pool[n]

    def spiked_obs(self, clone: np.ndarray, obs: np.ndarray, effect: float) -> np.ndarray:
        """Clone mean after adding Poisson(effect * smoothed expectation) counts to the spike genes in clone cells."""
        add = self.rng.poisson(effect * self.smooth[clone])
        c = self.pr.counts[clone][:, self.spike_genes].toarray() + add
        scale = np.divide(self.target, self.pr.totals[clone], out=np.zeros(len(clone)), where=self.pr.totals[clone] > 0)
        out = obs.copy()
        out[self.spike_genes] = np.log1p(c * scale[:, None]).mean(0)
        return out, add

    def test_clone(self, clone: np.ndarray, which=NULLS, power: bool = False) -> dict:
        pr = self.pr
        n = len(clone)
        obs = pr.Y[clone].mean(0, dtype=np.float64)
        refs = {}
        if "N1" in which:
            refs["N1"] = nulls.n1_from_pool(self.fpp_pool(n), B=self.B)
        if "N2" in which:
            refs["N2"] = nulls.n2_transplant(clone, pr.xy, pr.tree, pr.unit, pr.Y, self.rng, B=self.B, rotate=True)
        if "N3" in which:
            refs["N3"] = nulls.n2_transplant(clone, pr.xy, pr.tree, pr.unit, pr.Y, self.rng, B=self.B, rotate=False)
        out = {"p": {}, "n_ref": {k: len(v) for k, v in refs.items()}}
        if "N0" in which:
            out["p"]["N0"] = self.p_n0(obs, n)
        for k, ref in refs.items():
            out["p"][k] = nulls.mc_two_sided(obs, ref) if len(ref) >= self.B // 2 else np.full(len(obs), np.nan)
        ctrl = None
        if "N4" in which:
            out["p"]["N4"], ctrl = n4_with_controls(clone, pr, self.rng)
        if power:
            out["power"] = {}
            for eff in EFFECTS:
                so, add = self.spiked_obs(clone, obs, eff)
                d = {}
                if "N0" in which:
                    d["N0"] = self.p_n0(so, n)[self.spike_genes]
                for k, ref in refs.items():
                    d[k] = nulls.mc_two_sided(so, ref)[self.spike_genes] if len(ref) >= self.B // 2 else np.full(len(self.spike_genes), np.nan)
                if ctrl is not None:
                    c = pr.counts[clone][:, self.spike_genes].toarray() + add
                    scale = np.divide(self.target, pr.totals[clone], out=np.zeros(n), where=pr.totals[clone] > 0)
                    diff = np.log1p(c * scale[:, None]) - pr.Y[ctrl][:, self.spike_genes].astype(np.float64)
                    sd = diff.std(0, ddof=1)
                    with np.errstate(divide="ignore", invalid="ignore"):
                        t = np.where(sd > 0, diff.mean(0) / (sd / np.sqrt(n)), 0.0)
                    d["N4"] = 2 * sps.t.sf(np.abs(t), n - 1)
                elif "N4" in which:
                    d["N4"] = np.full(len(self.spike_genes), np.nan)       # no ring of matched controls around this clone
                out["power"][eff] = d
        return out


def n4_with_controls(clone, pr, rng):
    """N4 p-values plus the matched control cells (needed to re-test spiked data)."""
    from scipy.spatial import cKDTree

    xy, unit = pr.xy, pr.unit
    inside = np.zeros(len(xy), bool)
    inside[clone] = True
    outer = max(6.0, float(np.sqrt(len(clone)))) * unit
    near = np.unique(np.concatenate(pr.tree.query_ball_point(xy[clone], outer)))
    near = near[~inside[near]]
    if near.size:
        d, _ = cKDTree(xy[clone]).query(xy[near], k=1)
        near = near[d >= 1.5 * unit]
    if near.size < len(clone):
        return np.full(pr.Y.shape[1], np.nan), None
    if pr.covars is None:
        ctrl = rng.choice(near, size=len(clone), replace=False)
    else:
        sd = pr.covars[near].std(0)
        sd = np.where(sd > 0, sd, 1.0)
        a, b = pr.covars[clone] / sd, pr.covars[near] / sd
        free = np.ones(near.size, bool)
        ctrl = np.empty(len(clone), int)
        for i in rng.permutation(len(clone)):
            j = int(np.argmin(np.where(free, ((b - a[i]) ** 2).sum(1), np.inf)))
            free[j] = False
            ctrl[i] = near[j]
    diff = pr.Y[clone].astype(np.float64) - pr.Y[ctrl].astype(np.float64)
    sd = diff.std(0, ddof=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(sd > 0, diff.mean(0) / (sd / np.sqrt(len(clone))), 0.0)
    return 2 * sps.t.sf(np.abs(t), len(clone) - 1), ctrl


def summarise(P: np.ndarray, gclass: np.ndarray, base: dict) -> list[dict]:
    rows = []
    for c in list(pd.unique(gclass)) + ["all"]:
        cols = np.ones(len(gclass), bool) if c == "all" else gclass == c
        m = P[:, cols]
        v = m[np.isfinite(m)]
        if v.size == 0:
            continue
        rows.append({**base, "gene_class": c, "n_tests": int(v.size), "fpr05": float(np.mean(v <= 0.05)), "fpr01": float(np.mean(v <= 0.01)),
                     "ks": float(sps.kstest(v, "uniform").statistic), "p_hist": json.dumps(np.histogram(v, HIST_BINS)[0].tolist()),
                     "n_clones_tested": int(np.isfinite(m).any(1).sum()),
                     "rej_units": json.dumps(np.nansum(m <= 0.05, axis=1).astype(int).tolist()), "tests_units": json.dumps(np.isfinite(m).sum(1).astype(int).tolist())})
    return rows


def load_clones(pr: prep.Prepared, gen: str, size: int, n: int) -> list:
    f = e3.CLONE_DIR / f"{pr.dataset}__{pr.name}__{gen}__{size}.npz"
    if not f.exists():
        return []
    z = np.load(f)
    return [z[f"c{i}"] for i in range(min(n, len(z.files)))]


def run_section(path, cfg: dict, n_obs: int = 80, reduced: bool = False, deadline: float | None = None) -> dict:
    t0 = time.time()
    a = io.read_section(path)
    rng = e2.section_rng(cfg, path)
    pr = prep.prepare(a, cfg, rng)
    del a
    S = Section(pr, cfg, np.random.default_rng([cfg["seed"], 404, e2.hash_name(path.stem) % (2**31)]))
    which = ["N0", "N2"] if reduced else NULLS
    base0 = {"dataset": pr.dataset, "section": pr.name, "platform": pr.platform}
    cal, power = [], []
    plan = [("fpp", 100, "matched", True), ("transplant_D6", 100, "matched", True), ("fpp", 400, "matched", False),
            ("transplant_D6", 25, "matched", False), ("fpp", 25, "matched", False)]
    if not reduced:
        plan += [("fpp_d25", 100, "misspec_dispersed", False), ("fpp", 100, "misspec_label_noise", False)]
    for gen, size, scenario, do_power in plan:
        if deadline is not None and time.time() > deadline:
            break
        if gen == "fpp_d25":
            base = load_clones(pr, "fpp", size, n_obs)
            clones = [cl.disperse(c, 0.25, pr.xy, pr.tree, cfg["disperse_radius_units"] * pr.unit, S.rng) for c in base]
        else:
            clones = load_clones(pr, gen, size, n_obs)
            if scenario == "misspec_label_noise":
                clones = [corrupt(c, pr.adj, S.rng) for c in clones]
        if len(clones) < 20:
            continue
        res = [S.test_clone(c, which, power=do_power) for c in clones]
        for k in which:
            P = np.vstack([r["p"][k] for r in res])
            cal += summarise(P, pr.gene_class, {**base0, "null": k, "generator": gen, "size": size, "scenario": scenario, "n_clones": len(clones)})
        if do_power:
            for eff in EFFECTS:
                for k in which:
                    v = np.vstack([r["power"][eff][k] for r in res])
                    v = v[np.isfinite(v)]
                    power.append({**base0, "null": k, "generator": gen, "size": size, "effect": eff, "n_tests": int(v.size),
                                  "detected": float(np.mean(v <= 0.05)) if v.size else float("nan")})
    return {"cal": cal, "power": power, "seconds": time.time() - t0, "section": pr.name, "dataset": pr.dataset}


def select(cal: pd.DataFrame, power: pd.DataFrame) -> dict:
    """Step 5: rule-based selection. A null is calibrated if its pooled false-positive rate (all genes, alpha 0.05)
    lies within 3-7% on every platform and in every scenario; approximate if within 2-10%."""
    allg = cal[cal["gene_class"] == "all"].copy()
    allg["k"] = allg["fpr05"] * allg["n_tests"]
    g = allg.groupby(["null", "platform", "scenario", "generator"]).agg(k=("k", "sum"), n=("n_tests", "sum")).reset_index()
    g["fpr"] = g["k"] / g["n"]
    out = {"table": g.round(4).to_dict("records"), "quality": {}, "power20": {}}
    for null, d in g.groupby("null"):
        lo, hi = d["fpr"].min(), d["fpr"].max()
        out["quality"][null] = "calibrated" if (lo >= 0.03 and hi <= 0.07) else ("approximate" if (lo >= 0.02 and hi <= 0.10) else "none")
        out.setdefault("range", {})[null] = [float(lo), float(hi)]
    pw = power[(power["effect"] == 0.20) & (power["size"] == 100)]
    for null, d in pw.groupby("null"):
        out["power20"][null] = float(np.average(d["detected"], weights=d["n_tests"]))
    order = ["N2", "N3", "N4", "N1", "N5"]
    sel, quality = None, "none"
    for q in ("calibrated", "approximate"):
        cands = [n for n in order if out["quality"].get(n) == q]
        if cands:
            best = max(out["power20"].get(n, 0) for n in cands)
            sel = next(n for n in cands if out["power20"].get(n, 0) >= best - 0.02)     # ties within 2 points: earlier in the order
            quality = q
            break
    out.update(selected_null=sel, null_quality=quality)
    # Transparency, not part of the rule: the same rates split by clone size. The rule above pools clone sizes
    # within a platform, scenario and generator; a null can pass it and still fail at one size.
    s = allg.groupby(["null", "platform", "scenario", "generator", "size"]).agg(k=("k", "sum"), n=("n_tests", "sum"), n_sections=("section", "nunique")).reset_index()
    s["fpr"] = s["k"] / s["n"]
    out["table_by_size"] = s.round(4).to_dict("records")
    out["range_by_size"] = {null: [float(d["fpr"].min()), float(d["fpr"].max())] for null, d in s.groupby("null")}
    out["size_specific_violation"] = {null: bool(out["quality"][null] != "none" and (d["fpr"].min() < 0.02 or d["fpr"].max() > 0.10)) for null, d in s.groupby("null")}
    return out


def derive_tables() -> None:
    """misspecification.parquet and comparator.parquet (protocol E4 'Writes'), both views of existing tables.

    Misspecification rows: the two misspecified scenarios, plus scenario (b) of the protocol, lesion-shaped clones
    tested with the growth-model null N1. Comparator rows: the spatial regression T6 (with and without the
    neighbour covariate) on the null clones of E3; smiDE's own models need R and were not run."""
    from spaceclones.config import RESULTS

    tab = outdir("E4")
    cal = pd.read_parquet(tab / "calibration.parquet")
    mis = cal[(cal["scenario"] != "matched") | ((cal["null"] == "N1") & cal["generator"].str.startswith("transplant"))].copy()
    mis.loc[mis["scenario"] == "matched", "scenario"] = "misspec_growth_model_for_lesion_shapes"
    mis.to_parquet(tab / "misspecification.parquet")
    f = RESULTS / "E3" / "tables" / "fpr.parquet"
    if f.exists():
        fpr = pd.read_parquet(f)
        fpr[fpr["test"].isin(["T6", "T6cov"]) & (fpr["generator"] != "scattered_check")].to_parquet(tab / "comparator.parquet")


def transplant_fidelity(cfg: dict, n_obs: int = 10, n_ref: int = 10) -> pd.DataFrame:
    """Diagnostic for N2 (an addition, exploratory): are relocated copies of a clone as compact as the clone?

    For a few observed null clones per section and condition, the same-clone neighbour share of the clone is
    compared with that of its relocated copies. Copies that are less compact vary less in their mean than the
    original would, which makes the relocation null anti-conservative."""
    scale = json.loads((outdir("E3") / "scale.json").read_text())
    done = {s.split("/")[1] for s in scale["sections"]}
    rows = []
    for path in [p for p in e3.sections_for_level(scale["level"]) if p.stem.split("__", 1)[1] in done]:
        pr = prep.prepare(io.read_section(path), cfg, e2.section_rng(cfg, path))
        rng = np.random.default_rng([cfg["seed"], 808, e2.hash_name(path.stem) % (2**31)])
        for gen, size in (("fpp", 25), ("fpp", 100), ("fpp", 400), ("transplant_D6", 100)):
            for c in load_clones(pr, gen, size, n_obs):
                refs = cl.gen_transplant([cl.make_template(pr.xy[c], pr.unit)], pr.xy, pr.tree, pr.unit, n_ref, rng, rotate=True, max_placements=60 * n_ref)
                if not refs:
                    continue
                rows.append({"dataset": pr.dataset, "section": pr.name, "platform": pr.platform, "generator": gen, "size": size, "n_copies": len(refs),
                             "same_clone_frac_observed": cl.same_clone_frac(c, pr.adj),
                             "same_clone_frac_copies": float(np.mean([cl.same_clone_frac(r, pr.adj) for r in refs])),
                             "overlap_with_observed": float(np.mean([np.isin(r, c).mean() for r in refs]))})
    tab = pd.DataFrame(rows)
    tab.to_csv(outdir("E4") / "transplant_fidelity.tsv", sep="\t", index=False)
    return tab
