"""Analyses added in revision.

A  ``relabel``  Real clones. The control lesions of the Perturb-map sections share one genotype; every split of
                them into two groups is a comparison without a genotype effect. A spot-level test (spots as
                replicates) and a lesion-level test (lesions as replicates) are run on every split, and on the
                real comparison of Tgfbr2-knockout against control lesions.
B  ``roc``      Power at matched actual error. Label permutation and the relocation nulls are run on the same
                null clones without and with a spiked effect; p-values are kept so that power can be read at the
                error rate a test really has.
C  ``design``   Power of clone-level tests by number of clones and cells per clone, for a one-against-rest and a
                group-against-group design, next to the cell-level test of the same design.
"""
from __future__ import annotations

import itertools
from math import comb
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy import sparse
from scipy import stats as sps

from spaceclones import io, nulls, prep
from spaceclones.config import DATA, outdir

import e2
import e4

STROMAL = ["Col1a1", "Col1a2", "Col3a1", "Dcn", "Lum"]
ALPHA = 0.05


# ----------------------------------------------------------------------------- helpers
def _ranks(Y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Mid-ranks per column and the tie term sum(t^3 - t) of each column."""
    R = sps.rankdata(Y, axis=0).astype(np.float32)
    tie = np.empty(Y.shape[1])
    for j in range(Y.shape[1]):
        c = np.unique(Y[:, j], return_counts=True)[1].astype(np.float64)
        tie[j] = (c**3 - c).sum()
    return R, tie


def _wilcoxon_z(W: np.ndarray, n1: np.ndarray, N: int, tie: np.ndarray) -> np.ndarray:
    """Normal-approximation z of the rank sum W (splits x genes) of a group of n1 (splits,) among N."""
    n1 = n1[:, None].astype(np.float64)
    n2 = N - n1
    var = n1 * n2 / 12.0 * ((N + 1) - tie[None, :] / (N * (N - 1.0)))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(var > 0, (W - n1 * (N + 1) / 2.0) / np.sqrt(var), 0.0)


def _welch(m1, v1, n1, m2, v2, n2):
    """Two-sided Welch p-value from group means, variances and sizes (arrays broadcast)."""
    se2 = v1 / n1 + v2 / n2
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(se2 > 0, (m1 - m2) / np.sqrt(se2), 0.0)
        df = np.where(se2 > 0, se2**2 / ((v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1)), 1.0)
    return 2 * sps.t.sf(np.abs(t), df)


def _group_moments(S: np.ndarray, M: np.ndarray):
    """Mean and variance (ddof 1) over the lesions selected by each row of the 0/1 matrix S (splits x lesions)."""
    k = S.sum(1)[:, None]
    m = (S @ M) / k
    v = ((S @ M**2) - k * m**2) / (k - 1)
    return m, np.maximum(v, 0.0), k


def _bh_count(P: np.ndarray, q: float = ALPHA) -> np.ndarray:
    """Number of Benjamini-Hochberg discoveries in each row of P."""
    G = P.shape[1]
    ok = np.sort(P, axis=1) <= q * np.arange(1, G + 1) / G
    return np.where(ok.any(1), G - np.argmax(ok[:, ::-1], axis=1), 0)


# ----------------------------------------------------------------------------- A: relabelled lesions
def _load_lesions(min_detect: float = 0.10):
    les = pd.read_csv(outdir("E6") / "lesions.tsv", sep="\t")[["section", "lesion", "knockout", "n_spots"]]
    les = les[les.knockout.isin(["KP", "Tgfbr2"])].reset_index(drop=True)
    parts, genes, keep_gene = [], None, None
    for sec, grp in les.groupby("section", sort=True):
        a = io.read_section(DATA / "processed" / "D6" / f"D6__{sec}.h5ad")
        X = sparse.csr_matrix(a.X)
        lab = a.obs["clone_id"].astype(object).to_numpy()
        tot = np.asarray(X.sum(1)).ravel()
        g = np.asarray(a.var_names)
        assert genes is None or np.array_equal(g, genes), "gene lists differ between sections"
        genes = g
        sel = np.isin(lab, grp.lesion.to_numpy()) & a.obs["eligible"].to_numpy()
        ctrl = np.isin(lab, grp.lesion[grp.knockout == "KP"].to_numpy()) & sel
        det = np.asarray((X[ctrl] > 0).mean(0)).ravel() if ctrl.any() else np.ones(len(g))
        keep_gene = det >= min_detect if keep_gene is None else keep_gene & (det >= min_detect)
        parts.append((sec, X[sel], tot[sel], lab[sel]))
    rows, Y, lesion_of = [], [], []
    for sec, X, tot, lab in parts:
        target = float(np.median(tot[tot > 0]))
        y = np.log1p(X[:, keep_gene].toarray() * (target / np.maximum(tot, 1))[:, None]).astype(np.float32)
        Y.append(y)
        lesion_of.extend((sec, x) for x in lab)
    Y = np.vstack(Y)
    key = pd.MultiIndex.from_tuples(lesion_of)
    les["idx"] = np.arange(len(les))
    code = pd.Series(les.idx.to_numpy(), index=pd.MultiIndex.from_frame(les[["section", "lesion"]])).reindex(key).to_numpy()
    assert not np.isnan(code).any()
    return les, genes[keep_gene], Y, code.astype(int), np.array([s for s, _ in lesion_of])


def _centre(Y, sec_of, mask):
    """Subtract, per section and gene, the mean over the spots in ``mask``."""
    out = Y.copy()
    for s in np.unique(sec_of):
        m = (sec_of == s)
        ref = m & mask
        out[m] -= Y[ref].mean(0) if ref.any() else Y[m].mean(0)
    return out


def _lesion_stats(Yc, code, ids):
    """Rank sums, sizes and mean expression of the lesions ``ids`` among their pooled spots."""
    spots = np.isin(code, ids)
    Ys, cs = Yc[spots], code[spots]
    R, tie = _ranks(Ys)
    ind = sparse.csr_matrix((np.ones(len(cs), np.float32), (np.searchsorted(ids, cs), np.arange(len(cs)))), shape=(len(ids), len(cs)))
    n = np.asarray(ind.sum(1)).ravel()
    return dict(L=np.asarray(ind @ R, dtype=np.float64), n=n, M=np.asarray(ind @ Ys, dtype=np.float64) / n[:, None], N=len(cs), tie=tie)


def _all_splits(n: int, k: int) -> np.ndarray:
    S = np.zeros((comb(n, k), n))
    for i, c in enumerate(itertools.combinations(range(n), k)):
        S[i, list(c)] = 1
    return S


def _strata(Y, code, sec_of, ids) -> list:
    """Per section: within-section mid-ranks of the spots of the lesions ``ids``, summed per lesion."""
    out = []
    for s in np.unique(sec_of):
        m = (sec_of == s) & np.isin(code, ids)
        if not m.any():
            continue
        cs = code[m]
        R, tie = _ranks(Y[m])
        les_s = np.unique(cs)
        ind = sparse.csr_matrix((np.ones(len(cs), np.float32), (np.searchsorted(les_s, cs), np.arange(len(cs)))), shape=(len(les_s), len(cs)))
        out.append(dict(cols=np.searchsorted(ids, les_s), L=np.asarray(ind @ R, dtype=np.float64), n=np.asarray(ind.sum(1)).ravel(), N=len(cs), tie=tie))
    return out


def _stratified_z(S: np.ndarray, strata: list) -> np.ndarray:
    """Van Elteren statistic (splits x genes): rank sums within sections, weights 1 / (N_s + 1), normal approximation
    with tie correction. A section whose spots all fall in one group contributes nothing."""
    T, V = 0.0, 0.0
    for st in strata:
        Ss = S[:, st["cols"]]
        N = st["N"]
        n1 = (Ss @ st["n"])[:, None].astype(np.float64)
        w = 1.0 / (N + 1)
        T = T + w * (Ss @ st["L"] - n1 * (N + 1) / 2.0)
        V = V + w**2 * n1 * (N - n1) / 12.0 * ((N + 1) - st["tie"][None, :] / (N * (N - 1.0)))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(V > 0, T / np.sqrt(V), 0.0)


def _split_tests(S, Yc, code, sec_of, ids):
    """p-values (splits x genes) of the three tests for every split of the lesions ``ids``."""
    z = _stratified_z(S, _strata(Yc, code, sec_of, ids))
    st = _lesion_stats(Yc, code, ids)
    p_pool = 2 * sps.norm.sf(np.abs(_wilcoxon_z(S @ st["L"], S @ st["n"], st["N"], st["tie"])))
    m1, v1, k1 = _group_moments(S, st["M"])
    m2, v2, k2 = _group_moments(1 - S, st["M"])
    return 2 * sps.norm.sf(np.abs(z)), p_pool, _welch(m1, v1, k1, m2, v2, k2), st


def relabel(n_shuffles: int = 5, seed: int = 5) -> dict:
    out = outdir("R1")
    rng = np.random.default_rng(seed)
    les, genes, Y, code, sec_of = _load_lesions()
    ctrl_ids = np.sort(les.idx[les.knockout == "KP"].to_numpy())
    ko_ids = np.sort(les.idx[les.knockout == "Tgfbr2"].to_numpy())
    k, G = len(ko_ids), len(genes)
    is_ctrl_spot = np.isin(code, ctrl_ids)

    # (1) every split of the lesions without knockout into k and the rest
    Yctrl = _centre(Y, sec_of, is_ctrl_spot)                       # centring matters for lesion means and the pooled test only
    S = _all_splits(len(ctrl_ids), k)
    p_spot, p_pool, p_les, st = _split_tests(S, Yctrl, code, sec_of, ctrl_ids)
    counts = pd.DataFrame({"split": np.arange(len(S)), "spots_group1": (S @ st["n"]).astype(int),
                           "disc_spot": _bh_count(p_spot), "disc_lesion": _bh_count(p_les), "disc_pooled": _bh_count(p_pool),
                           "fpr_spot": (p_spot < ALPHA).mean(1), "fpr_lesion": (p_les < ALPHA).mean(1), "fpr_pooled": (p_pool < ALPHA).mean(1)})
    counts.to_csv(out / "relabel_splits.tsv", sep="\t", index=False)
    per_gene = pd.DataFrame({"gene": genes, "fpr_spot": (p_spot < ALPHA).mean(0), "fpr_lesion": (p_les < ALPHA).mean(0)})
    fpr = {"spot": float((p_spot < ALPHA).mean()), "lesion": float((p_les < ALPHA).mean()), "pooled": float((p_pool < ALPHA).mean())}
    del p_spot, p_pool, p_les

    # variance of lesion means against the variance expected if the spots of a section were independent draws
    within = np.zeros(G)
    for s in np.unique(sec_of):
        m = (sec_of == s) & is_ctrl_spot
        within += Yctrl[m].var(0, ddof=1, dtype=np.float64) * (m.sum() - 1)
    within /= is_ctrl_spot.sum() - len(np.unique(sec_of[is_ctrl_spot]))
    n_h = len(ctrl_ids) / (1.0 / st["n"]).sum()                    # harmonic mean lesion size
    with np.errstate(divide="ignore", invalid="ignore"):
        per_gene["var_ratio"] = np.where(within > 0, st["M"].var(0, ddof=1) / (within / n_h), np.nan)
    per_gene.to_parquet(out / "relabel_genes.parquet", index=False)

    # negative control: spots shuffled among the lesions of their section (lesion sizes kept)
    shuf_rows = []
    for _ in range(n_shuffles):
        shuf = code.copy()
        for s in np.unique(sec_of):
            m = np.flatnonzero((sec_of == s) & is_ctrl_spot)
            shuf[m] = code[rng.permutation(m)]
        a, b, c, _st = _split_tests(S, Yctrl, shuf, sec_of, ctrl_ids)
        shuf_rows.append({"fpr_spot": float((a < ALPHA).mean()), "fpr_pooled": float((b < ALPHA).mean()), "fpr_lesion": float((c < ALPHA).mean()),
                          "disc_spot_median": float(np.median(_bh_count(a)))})
        del a, b, c
    shuf_df = pd.DataFrame(shuf_rows)
    shuf_df.to_csv(out / "relabel_negative_control.tsv", sep="\t", index=False)

    # (2) the real comparison: knockout lesions against lesions without knockout
    ids = np.sort(np.r_[ctrl_ids, ko_ids])
    Yall = _centre(Y, sec_of, np.ones(len(code), bool))            # centring independent of the labels that are permuted
    strata = _strata(Yall, code, sec_of, ids)
    real = np.isin(ids, ko_ids).astype(float)[None, :]
    z_real = _stratified_z(real, strata)[0]
    S2 = _all_splits(len(ids), k)
    ge = np.zeros(G)
    for i in range(0, len(S2), 400):                               # exact permutation of the knockout label among lesions
        ge += (np.abs(_stratified_z(S2[i:i + 400], strata)) >= np.abs(z_real) - 1e-9).sum(0)
    st2 = _lesion_stats(Yall, code, ids)
    a1, b1, c1 = _group_moments(real, st2["M"])
    a2, b2, c2 = _group_moments(1 - real, st2["M"])
    rg = pd.DataFrame({"gene": genes, "z_spot": z_real, "p_spot": 2 * sps.norm.sf(np.abs(z_real)),
                       "p_lesion_welch": _welch(a1, b1, c1, a2, b2, c2)[0], "p_lesion_perm": ge / len(S2),
                       "diff_lesion_means": (a1 - a2)[0]})
    for c in ("p_spot", "p_lesion_welch", "p_lesion_perm"):
        rg["q_" + c[2:]] = _bh_q(rg[c].to_numpy())
    rg.to_parquet(out / "real_comparison.parquet", index=False)

    summ = {"n_genes": int(G), "n_control_lesions": int(len(ctrl_ids)), "n_knockout_lesions": int(k),
            "n_splits": int(len(S)), "n_control_spots": int(st["N"]), "n_spots_real": int(st2["N"]),
            "n_lesion_permutations": int(len(S2)), "min_perm_p": 1.0 / len(S2),
            "lesions_per_section": les.groupby(["section", "knockout"]).size().unstack(fill_value=0).to_dict("index"),
            "fpr_spot": fpr["spot"], "fpr_lesion": fpr["lesion"], "fpr_pooled": fpr["pooled"],
            "disc_spot_median": float(np.median(counts.disc_spot)), "disc_spot_min": int(counts.disc_spot.min()),
            "disc_spot_max": int(counts.disc_spot.max()), "disc_pooled_median": float(np.median(counts.disc_pooled)),
            "disc_lesion_median": float(np.median(counts.disc_lesion)), "disc_lesion_max": int(counts.disc_lesion.max()),
            "splits_with_discovery_spot": float((counts.disc_spot > 0).mean()),
            "splits_with_discovery_lesion": float((counts.disc_lesion > 0).mean()),
            "fpr_spot_split_min": float(counts.fpr_spot.min()), "fpr_spot_split_max": float(counts.fpr_spot.max()),
            "var_ratio_median": float(np.nanmedian(per_gene.var_ratio)), "var_ratio_share_above_2": float((per_gene.var_ratio > 2).mean()),
            "shuffled_fpr_spot": float(shuf_df.fpr_spot.mean()), "shuffled_fpr_pooled": float(shuf_df.fpr_pooled.mean()),
            "shuffled_fpr_lesion": float(shuf_df.fpr_lesion.mean()), "shuffled_disc_spot_median_max": float(shuf_df.disc_spot_median.max()),
            "n_shuffles": int(n_shuffles),
            "real_disc_spot": int((rg.q_spot < ALPHA).sum()), "real_disc_lesion_welch": int((rg.q_lesion_welch < ALPHA).sum()),
            "real_disc_lesion_perm": int((rg.q_lesion_perm < ALPHA).sum()),
            "real_p05_spot": int((rg.p_spot < ALPHA).sum()), "real_p05_lesion_welch": int((rg.p_lesion_welch < ALPHA).sum()),
            "real_p05_lesion_perm": int((rg.p_lesion_perm < ALPHA).sum()),
            "real_spot_exceeds_share_of_splits": float((counts.disc_spot >= int((rg.q_spot < ALPHA).sum())).mean()),
            "real_lesion_exceeds_n_splits": int((counts.disc_lesion >= int((rg.q_lesion_welch < ALPHA).sum())).sum()),
            "stromal": rg[rg.gene.isin(STROMAL)].round(6).to_dict("records")}
    pd.Series(summ).to_json(out / "relabel_summary.json", indent=1)
    return summ


def _bh_q(p: np.ndarray) -> np.ndarray:
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(len(p))
    out[o] = np.minimum(q, 1.0)
    return out


# ----------------------------------------------------------------------------- B: power at matched error
ROC_NULLS = ["N0", "N0z", "N1", "N3"]     # N0z: label permutation by its normal approximation (continuous p-values)
ROC_DIR = DATA / "derived" / "R2"


def _clone_pvalues(S, clone) -> dict:
    """p-values of one clone for the spike genes, without and with each spiked effect; every method sees the same spike."""
    pr, n, g = S.pr, len(clone), S.spike_genes
    obs = pr.Y[clone].mean(0, dtype=np.float64)
    refs = {"N1": nulls.n1_from_pool(S.fpp_pool(n), B=S.B),
            "N3": nulls.n2_transplant(clone, pr.xy, pr.tree, pr.unit, pr.Y, S.rng, B=S.B, rotate=False)}
    sd = np.sqrt((S.perm_null(n) ** 2).mean(0))                   # s.d. of the mean of n random cells

    def pv(o):
        with np.errstate(divide="ignore", invalid="ignore"):
            z = np.where(sd > 0, np.abs(o - S.mu) / sd, 0.0)
        d = {"N0": S.p_n0(o, n)[g], "N0z": (2 * sps.norm.sf(z))[g]}
        for k, ref in refs.items():
            d[k] = nulls.mc_two_sided(o, ref)[g] if len(ref) >= S.B // 2 else np.full(len(g), np.nan)
        return d

    out = {"null": pv(obs)}
    for e in e4.EFFECTS:
        out[e] = pv(S.spiked_obs(clone, obs, e)[0])
    return out


def _roc_task(args):
    path, cfg, n_obs, size = args
    a = io.read_section(path)
    pr = prep.prepare(a, cfg, e2.section_rng(cfg, path))
    S = e4.Section(pr, cfg, np.random.default_rng([cfg["seed"], 707, e2.hash_name(path.stem) % (2**31)]))
    done = []
    for gen in ("fpp", "transplant_D6"):
        clones = e4.load_clones(pr, gen, size, n_obs)
        if len(clones) < 20:
            continue
        P = {f"null_{k}": [] for k in ROC_NULLS} | {f"eff{int(100 * e)}_{k}": [] for e in e4.EFFECTS for k in ROC_NULLS}
        for c in clones:
            r = _clone_pvalues(S, c)
            for k in ROC_NULLS:
                P[f"null_{k}"].append(r["null"][k])
                for e in e4.EFFECTS:
                    P[f"eff{int(100 * e)}_{k}"].append(r[e][k])
        ROC_DIR.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(ROC_DIR / f"{pr.dataset}__{pr.name}__{gen}__{size}.npz", platform=pr.platform,
                            **{k: np.asarray(v, dtype=np.float32) for k, v in P.items()})
        done.append(gen)
    return pr.name, done


def roc_run(cfg: dict, n_obs: int = 80, size: int = 100, workers: int = 2) -> list:
    tasks = [(p, cfg, n_obs, size) for p in e2.section_files()]
    with ProcessPoolExecutor(workers) as ex:
        return list(ex.map(_roc_task, tasks))


def _roc_curve(p0: np.ndarray, p1: np.ndarray, grid: np.ndarray):
    p0, p1 = np.sort(p0[np.isfinite(p0)]), np.sort(p1[np.isfinite(p1)])
    return np.searchsorted(p0, grid, side="right") / len(p0), np.searchsorted(p1, grid, side="right") / len(p1)


def _matched(p0, p1, target=ALPHA):
    """Power read from the ROC curve at an actual false-positive rate of ``target`` (linear interpolation)."""
    grid = np.unique(np.r_[0.0, p0[np.isfinite(p0)], p1[np.isfinite(p1)], 1.0])
    f, t = _roc_curve(p0, p1, grid)
    return float(np.interp(target, f, t)), float(np.interp(target, f, grid))


def roc_tables(n_boot: int = 300, seed: int = 11) -> pd.DataFrame:
    out = outdir("R2")
    rng = np.random.default_rng(seed)
    files = sorted(ROC_DIR.glob("*.npz"))
    data = []
    for f in files:
        z = np.load(f)
        ds, sec, gen, size = f.stem.split("__")
        data.append(dict(section=sec, gen=gen, platform=str(z["platform"]), z={k: z[k] for k in z.files if k != "platform"}))
    grid = np.r_[np.arange(0.001, 0.02, 0.001), np.arange(0.02, 1.0001, 0.01)]
    roc_rows, rows = [], []
    groups = sorted({(d["platform"], d["gen"]) for d in data}) + sorted({("all", d["gen"]) for d in data})
    for plat, gen in groups:
        ds = [d for d in data if d["gen"] == gen and plat in ("all", d["platform"])]
        for eff in e4.EFFECTS:
            for k in ROC_NULLS:
                n0 = [d["z"][f"null_{k}"] for d in ds]
                n1 = [d["z"][f"eff{int(100 * eff)}_{k}"] for d in ds]
                p0, p1 = np.concatenate([x.ravel() for x in n0]), np.concatenate([x.ravel() for x in n1])
                f, t = _roc_curve(p0, p1, grid)
                if eff == 0.20:
                    roc_rows += [dict(platform=plat, gen=gen, null=k, threshold=g, fpr=a, tpr=b) for g, a, b in zip(grid, f, t)]
                pw, thr = _matched(p0, p1)
                boot = []
                for _ in range(n_boot if eff == 0.20 else 0):                             # resample clones within section; a clone keeps its genes
                    b0, b1 = [], []
                    for x0, x1 in zip(n0, n1):
                        i = rng.integers(len(x0), size=len(x0))
                        b0.append(x0[i].ravel()), b1.append(x1[i].ravel())
                    boot.append(_matched(np.concatenate(b0), np.concatenate(b1))[0])
                rows.append(dict(platform=plat, gen=gen, effect=eff, null=k, n_sections=len(ds), n_clones=int(sum(len(x) for x in n0)),
                                 fpr_nominal=float(np.nanmean(p0 < ALPHA)), power_nominal=float(np.nanmean(p1 < ALPHA)),
                                 power_matched=pw, power_matched_lo=float(np.percentile(boot, 2.5)) if boot else np.nan,
                                 power_matched_hi=float(np.percentile(boot, 97.5)) if boot else np.nan, threshold_matched=thr))
    pd.DataFrame(roc_rows).to_csv(out / "roc.tsv", sep="\t", index=False)
    res = pd.DataFrame(rows)
    res.to_csv(out / "matched_power.tsv", sep="\t", index=False)
    return res


# ----------------------------------------------------------------------------- C: design power
def _pooled(m, v, n):
    """Mean and variance (ddof 1) of the pooled cells of equal-sized clones with means m and variances v (clones x genes)."""
    K = m.shape[0]
    gm = m.mean(0)
    var = ((n - 1) * v.sum(0) + n * ((m - gm) ** 2).sum(0)) / (K * n - 1)
    return gm, var, K * n


def _disjoint(order, clones, need):
    used, pick = set(), []
    for i in order:
        c = clones[i]
        if used.isdisjoint(c):
            pick.append(i)
            used |= c
            if len(pick) == need:
                return np.array(pick)
    return None


def _design_task(args):
    path, cfg, n_draws = args
    a = io.read_section(path)
    pr = prep.prepare(a, cfg, e2.section_rng(cfg, path))
    rng = np.random.default_rng([cfg["seed"], 808, e2.hash_name(path.stem) % (2**31)])
    S = e4.Section(pr, cfg, rng)
    g = S.spike_genes
    hi = pr.gene_class[g] == "intrinsic_high"
    rows = []
    for n in (25, 100, 400):
        clones = e4.load_clones(pr, "fpp", n, 200)
        if len(clones) < 40:
            continue
        sets = [set(c.tolist()) for c in clones]
        scale = [np.divide(S.target, pr.totals[c], out=np.zeros(len(c)), where=pr.totals[c] > 0)[:, None] for c in clones]
        mom = {}
        for eff in (0.0, 0.2, 0.4):
            m, v = [], []
            for c, sc in zip(clones, scale):
                cnt = pr.counts[c][:, g].toarray().astype(np.float64)
                if eff > 0:
                    cnt = cnt + rng.poisson(eff * S.smooth[c])
                y = np.log1p(cnt * sc)
                m.append(y.mean(0)), v.append(y.var(0, ddof=1))
            mom[eff] = (np.array(m), np.array(v))
        m0, v0 = mom[0.0]
        for K in (3, 5, 10, 20):
            acc, n_ok = {}, 0
            for _ in range(n_draws):
                pick = _disjoint(rng.permutation(len(clones)), sets, 2 * K)
                if pick is None:
                    continue
                n_ok += 1
                A, B = pick[:K], pick[K:]
                for eff in (0.0, 0.2, 0.4):
                    m1, v1 = mom[eff]
                    # group design: K treated clones against K control clones
                    p_cl = _welch(m1[A].mean(0), m1[A].var(0, ddof=1), K, m0[B].mean(0), m0[B].var(0, ddof=1), K)
                    ga, va, na = _pooled(m1[A], v1[A], n)
                    gb, vb, nb = _pooled(m0[B], v0[B], n)
                    p_ce = _welch(ga, va, na, gb, vb, nb)
                    # one clone against the other K - 1 clones of a set of K
                    rest = A[1:]
                    sd2 = m0[rest].var(0, ddof=1) * (1 + 1 / (K - 1))
                    with np.errstate(divide="ignore", invalid="ignore"):
                        t = np.where(sd2 > 0, (m1[A[0]] - m0[rest].mean(0)) / np.sqrt(sd2), 0.0)
                    p_one = 2 * sps.t.sf(np.abs(t), K - 2)
                    gr, vr, nr = _pooled(m0[rest], v0[rest], n)
                    p_one_ce = _welch(m1[A[0]], v1[A[0]], n, gr, vr, nr)
                    for name, p in (("group|clone", p_cl), ("group|cell", p_ce), ("one|clone", p_one), ("one|cell", p_one_ce)):
                        for cls, msk in (("high", hi), ("low", ~hi)):
                            key = (name, eff, cls)
                            s = acc.setdefault(key, [0, 0])
                            s[0] += int((p[msk] < ALPHA).sum())
                            s[1] += int(msk.sum())
            for (name, eff, cls), (r, t) in acc.items():
                design, unit = name.split("|")
                rows.append(dict(dataset=pr.dataset, section=pr.name, platform=pr.platform, n_cells=n, n_clones=K, design=design,
                                 unit=unit, effect=eff, gene_class=cls, rejections=r, tests=t, draws=n_ok))
    return rows


def design_run(cfg: dict, n_draws: int = 300, workers: int = 2) -> pd.DataFrame:
    tasks = [(p, cfg, n_draws) for p in e2.section_files()]
    with ProcessPoolExecutor(workers) as ex:
        rows = [r for part in ex.map(_design_task, tasks) for r in part]
    df = pd.DataFrame(rows)
    df.to_csv(outdir("R3") / "design_power.tsv", sep="\t", index=False)
    return df
