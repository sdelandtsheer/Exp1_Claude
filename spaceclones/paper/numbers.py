"""Numbers of the revision analyses quoted in the paper: reports/claims_revision.tsv (key, text, value, what, source)."""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from spaceclones.config import PROJECT, RESULTS

ROWS = []


def add(key, text, value, what, source):
    ROWS.append(dict(key=key, text=text, value=value, what=what, source=source))


def pct(x, d=1):
    return f"{x:.{d}f}%"


def rng_(a, b, d=1):
    return f"{a:.{d}f} to {b:.{d}f}%"


def run() -> pd.DataFrame:
    ROWS.clear()
    # ---- R1: relabelled lesions
    src = "results/R1/tables/relabel_summary.json"
    s = json.load(open(RESULTS / "R1" / "tables" / "relabel_summary.json"))
    sp = pd.read_csv(RESULTS / "R1" / "tables" / "relabel_splits.tsv", sep="\t")
    for k, key, what in (("n_genes", "r1_genes", "genes tested"), ("n_control_lesions", "r1_lesions", "lesions without an assigned knockout"),
                         ("n_knockout_lesions", "r1_ko", "Tgfbr2-knockout lesions"), ("n_splits", "r1_splits", "splits of the lesions"),
                         ("n_control_spots", "r1_spots", "spots of those lesions"), ("n_spots_real", "r1_spots_real", "spots in the real comparison"),
                         ("disc_spot_min", "r1_disc_spot_min", "fewest genes called, spots as replicates"),
                         ("disc_spot_max", "r1_disc_spot_max", "most genes called, spots as replicates"),
                         ("disc_lesion_max", "r1_disc_lesion_max", "most genes called, lesions as replicates"),
                         ("real_disc_spot", "r1_real_spot", "genes called in the real comparison, spots as replicates"),
                         ("real_disc_lesion_welch", "r1_real_lesion", "genes called in the real comparison, lesions as replicates"),
                         ("n_lesion_permutations", "r1_perm_n", "relabellings of the 17 lesions"),
                         ("real_p05_lesion_perm", "r1_perm_p05", "genes with exact lesion-permutation p <= 0.05")):
        add(key, f"{int(s[k]):,}", s[k], what, src)
    add("r1_disc_spot_median", f"{int(round(s['disc_spot_median'])):,}", s["disc_spot_median"], "median genes called per split, spots as replicates", src)
    add("r1_disc_spot_median_pct", pct(100 * s["disc_spot_median"] / s["n_genes"], 0), 100 * s["disc_spot_median"] / s["n_genes"], "the same as a share of tested genes", src)
    add("r1_fpr_spot", pct(100 * s["fpr_spot"]), 100 * s["fpr_spot"], "false-positive rate, spots as replicates, all splits and genes", src)
    add("r1_fpr_spot_range", rng_(100 * s["fpr_spot_split_min"], 100 * s["fpr_spot_split_max"]), "", "range of that rate over splits", src)
    add("r1_fpr_lesion", pct(100 * s["fpr_lesion"]), 100 * s["fpr_lesion"], "false-positive rate, lesions as replicates", src)
    add("r1_fpr_pooled", pct(100 * s["fpr_pooled"]), 100 * s["fpr_pooled"], "false-positive rate, spots as replicates without stratification by section", src)
    add("r1_disc_pooled_median", f"{int(round(s['disc_pooled_median'])):,}", s["disc_pooled_median"], "median genes called per split, spots pooled over sections", src)
    add("r1_shuf_spot", pct(100 * s["shuffled_fpr_spot"]), 100 * s["shuffled_fpr_spot"], "negative control (spots shuffled among lesions): stratified spot-level test", src)
    add("r1_shuf_pooled", pct(100 * s["shuffled_fpr_pooled"]), 100 * s["shuffled_fpr_pooled"], "negative control: spot-level test pooled over sections", src)
    add("r1_shuf_lesion", pct(100 * s["shuffled_fpr_lesion"]), 100 * s["shuffled_fpr_lesion"], "negative control: lesion-level test", src)
    add("r1_n_shuffles", f"{int(s['n_shuffles'])}", s["n_shuffles"], "shuffles in the negative control", src)
    add("r1_splits_with_discovery_spot", pct(100 * s["splits_with_discovery_spot"], 0), 100 * s["splits_with_discovery_spot"], "splits with at least one gene called, spots as replicates", src)
    add("r1_fpr_lesion_median", pct(100 * sp.fpr_lesion.median()), 100 * sp.fpr_lesion.median(), "median over splits of that rate", "results/R1/tables/relabel_splits.tsv")
    add("r1_fpr_lesion_max", pct(100 * sp.fpr_lesion.max()), 100 * sp.fpr_lesion.max(), "largest rate of a split, lesions as replicates", "results/R1/tables/relabel_splits.tsv")
    add("r1_disc_lesion_any", pct(100 * s["splits_with_discovery_lesion"]), 100 * s["splits_with_discovery_lesion"], "splits with at least one gene called, lesions as replicates", src)
    add("r1_real_spot_share", pct(100 * s["real_spot_exceeds_share_of_splits"], 1), 100 * s["real_spot_exceeds_share_of_splits"], "splits calling at least as many genes as the real comparison, spots", src)
    n0 = int((sp.disc_spot == 0).sum())
    add("r1_splits_without_discovery_spot", f"{n0}", n0, "splits without any gene called, spots as replicates", "results/R1/tables/relabel_splits.tsv")
    add("r1_real_perm", f"{int(s['real_disc_lesion_perm']):,}", s["real_disc_lesion_perm"], "genes called in the real comparison by exact lesion permutation", src)
    n_ge = int((sp.disc_lesion >= s["real_disc_lesion_welch"]).sum())
    add("r1_real_lesion_n", f"{n_ge}", n_ge, "splits calling at least as many genes as the real comparison, lesions", "results/R1/tables/relabel_splits.tsv")
    add("r1_real_lesion_share", pct(100 * n_ge / len(sp)), 100 * n_ge / len(sp), "the same as a share of splits", "results/R1/tables/relabel_splits.tsv")
    add("r1_perm_minp", f"{s['min_perm_p']:.5f}", s["min_perm_p"], "smallest attainable lesion-permutation p", src)
    add("r1_perm_p05_pct", pct(100 * s["real_p05_lesion_perm"] / s["n_genes"]), 100 * s["real_p05_lesion_perm"] / s["n_genes"], "genes with exact lesion-permutation p <= 0.05, share", src)
    add("r1_var_ratio_median", f"{s['var_ratio_median']:.1f}", s["var_ratio_median"], "median ratio of the variance of lesion means to that of independent spots", src)
    add("r1_var_ratio_above2", pct(100 * s["var_ratio_share_above_2"], 0), 100 * s["var_ratio_share_above_2"], "genes with that ratio above 2", src)
    lps = s["lesions_per_section"]
    add("r1_lesions_per_section", ", ".join(str(v["KP"]) for v in lps.values()), "", "lesions without knockout per section", src)
    st = {r["gene"]: r for r in s["stromal"]}
    for g in ("Col1a1", "Col1a2", "Col3a1"):
        add(f"r1_{g.lower()}_welch", f"{st[g]['p_lesion_welch']:.3f}", st[g]["p_lesion_welch"], f"{g}, Welch p with lesions as replicates", src)
        add(f"r1_{g.lower()}_perm", f"{st[g]['p_lesion_perm']:.5f}".rstrip("0"), st[g]["p_lesion_perm"], f"{g}, exact lesion-permutation p", src)
    zmin = min(abs(st[g]["z_spot"]) for g in ("Col1a1", "Col1a2", "Col3a1"))
    from scipy import stats as sps
    lg = -(sps.norm.logsf(zmin) + np.log(2)) / np.log(10)
    add("r1_col_spot_log", f"{int(np.floor(lg))}", lg, "three collagen genes: -log10 of the largest spot-level p (floor)", src)

    # ---- R2: power at matched actual error
    src = "results/R2/tables/matched_power.tsv"
    mp = pd.read_csv(RESULTS / "R2" / "tables" / "matched_power.tsv", sep="\t")

    def row(plat, gen, null, eff=0.2):
        return mp[(mp.platform == plat) & (mp.gen == gen) & (mp.null == null) & (np.isclose(mp.effect, eff))].iloc[0]

    for gen, gk in (("fpp", "g"), ("transplant_D6", "l")):
        for plat, pk in (("all", "all"), ("Xenium", "xen"), ("bead array", "bead"), ("Visium", "vis")):
            for null, nk in (("N0", "n0"), ("N0z", "n0z"), ("N1", "n1"), ("N3", "n3")):
                r = row(plat, gen, null)
                base = f"r2_{gk}_{pk}_{nk}"
                what = f"{null}, {gen}, {plat}, 20% effect"
                add(base + "_fpr", pct(100 * r.fpr_nominal), 100 * r.fpr_nominal, what + ": actual false-positive rate at p < 0.05", src)
                add(base + "_pow", pct(100 * r.power_nominal), 100 * r.power_nominal, what + ": detection at p < 0.05", src)
                add(base + "_m", pct(100 * r.power_matched), 100 * r.power_matched, what + ": detection at 5% actual error", src)
                add(base + "_mci", f"{100 * r.power_matched:.1f}% (95% interval {100 * r.power_matched_lo:.1f} to {100 * r.power_matched_hi:.1f}%)", 100 * r.power_matched,
                    what + ": detection at 5% actual error with interval", src)
    r = row("all", "fpp", "N0")
    add("r2_clones", f"{int(r.n_clones):,}", int(r.n_clones), "null clones per generator in the matched-error analysis", src)
    for eff, ek in ((0.4, "e40"),):
        for null, nk in (("N0z", "n0z"), ("N3", "n3")):
            rr = row("all", "fpp", null, eff)
            add(f"r2_g_all_{nk}_{ek}_m", pct(100 * rr.power_matched), 100 * rr.power_matched, f"{null}, fpp, all, 40% effect: detection at 5% actual error", src)

    # ---- R3: power by number of clones and cells per clone
    src = "results/R3/tables/design_power.tsv"
    dp = pd.read_csv(RESULTS / "R3" / "tables" / "design_power.tsv", sep="\t")
    g = dp.groupby(["design", "platform", "n_cells", "n_clones", "unit", "effect"], as_index=False)[["rejections", "tests"]].sum()
    g["rate"] = 100 * g.rejections / g.tests

    def val(design, plat, n, K, unit, eff):
        d = g[(g.design == design) & (g.platform == plat) & (g.n_cells == n) & (g.n_clones == K) & (g.unit == unit) & np.isclose(g.effect, eff)]
        return float(d.rate.iloc[0])

    def span(design, plat, n, unit, eff):
        d = g[(g.design == design) & (g.platform == plat) & (g.n_cells == n) & (g.unit == unit) & np.isclose(g.effect, eff)]
        return float(d.rate.min()), float(d.rate.max())

    add("r3_draws", "300", 300, "random groupings per section, size and number of clones", src)
    for key, (plat, n) in (("xen100", ("Xenium", 100)), ("xen400", ("Xenium", 400)), ("bead100", ("bead array", 100)), ("vis25", ("Visium", 25))):
        a, b = span("group", plat, n, "cell", 0.0)
        add(f"r3_group_cell_fpr_{key}", rng_(a, b), "", f"group design, cells as replicates, no effect, {plat}, {n} cells: range over clones per group", src)
        a, b = span("group", plat, n, "clone", 0.0)
        add(f"r3_group_clone_fpr_{key}", rng_(a, b), "", f"group design, clones as replicates, no effect, {plat}, {n} cells: range over clones per group", src)
    d = g[(g.design == "group") & (g.unit == "clone") & (g.effect == 0.0)]
    add("r3_group_clone_fpr_all", rng_(d.rate.min(), d.rate.max()), "", "group design, clones as replicates, no effect: range over all conditions", src)
    d = g[(g.design == "one") & (g.unit == "clone") & (g.effect == 0.0)]
    add("r3_one_clone_fpr_all", rng_(d.rate.min(), d.rate.max()), "", "one against rest, clones as replicates, no effect: range over all conditions", src)
    for K in (3, 5, 10, 20):
        add(f"r3_pow_xen100_40_k{K}", pct(val("group", "Xenium", 100, K, "clone", 0.4)), val("group", "Xenium", 100, K, "clone", 0.4), f"group design, clone-level power, Xenium, 100 cells, 40% effect, {K} clones per group", src)
    add("r3_pow_xen100_20_k20", pct(val("group", "Xenium", 100, 20, "clone", 0.2)), val("group", "Xenium", 100, 20, "clone", 0.2), "group design, clone-level power, Xenium, 100 cells, 20% effect, 20 clones", src)
    add("r3_pow_xen400_40_k20", pct(val("group", "Xenium", 400, 20, "clone", 0.4)), val("group", "Xenium", 400, 20, "clone", 0.4), "group design, clone-level power, Xenium, 400 cells, 40% effect, 20 clones", src)
    add("r3_pow_xen25_40_k20", pct(val("group", "Xenium", 25, 20, "clone", 0.4)), val("group", "Xenium", 25, 20, "clone", 0.4), "group design, clone-level power, Xenium, 25 cells, 40% effect, 20 clones", src)
    add("r3_pow_xen400_40_k5", pct(val("group", "Xenium", 400, 5, "clone", 0.4)), val("group", "Xenium", 400, 5, "clone", 0.4), "group design, clone-level power, Xenium, 400 cells, 40% effect, 5 clones", src)
    add("r3_pow_xen400_20_k5", pct(val("group", "Xenium", 400, 5, "clone", 0.2)), val("group", "Xenium", 400, 5, "clone", 0.2), "group design, clone-level power, Xenium, 400 cells, 20% effect, 5 clones", src)
    add("r3_pow_bead100_40_k20", pct(val("group", "bead array", 100, 20, "clone", 0.4)), val("group", "bead array", 100, 20, "clone", 0.4), "group design, clone-level power, bead array, 100 cells, 40% effect, 20 clones", src)
    add("r3_pow_vis25_40_k5", pct(val("group", "Visium", 25, 5, "clone", 0.4)), val("group", "Visium", 25, 5, "clone", 0.4), "group design, clone-level power, Visium, 25 spots, 40% effect, 5 clones", src)
    add("r3_cellpow_xen100_40_k20", pct(val("group", "Xenium", 100, 20, "cell", 0.4)), val("group", "Xenium", 100, 20, "cell", 0.4), "group design, cell-level detection, Xenium, 100 cells, 40% effect, 20 clones", src)
    a, b = span("one", "Xenium", 100, "cell", 0.0)
    add("r3_one_cell_fpr_xen100", rng_(a, b), "", "one against rest, cells as replicates, no effect, Xenium, 100 cells: range over set size", src)
    add("r3_one_cell_fpr_xen100_k20", pct(val("one", "Xenium", 100, 20, "cell", 0.0)), val("one", "Xenium", 100, 20, "cell", 0.0), "the same with 20 clones in the set", src)
    a, b = span("one", "Xenium", 100, "clone", 0.4)
    add("r3_one_pow_xen100_40", rng_(a, b), "", "one against rest, clone-level power, Xenium, 100 cells, 40% effect: range over set size", src)
    add("r3_one_pow_xen100_40_k20", pct(val("one", "Xenium", 100, 20, "clone", 0.4)), val("one", "Xenium", 100, 20, "clone", 0.4), "the same with 20 clones in the set", src)
    add("r3_one_pow_xen400_40_k20", pct(val("one", "Xenium", 400, 20, "clone", 0.4)), val("one", "Xenium", 400, 20, "clone", 0.4), "one against rest, clone-level power, Xenium, 400 cells, 40% effect, 20 clones", src)
    out = pd.DataFrame(ROWS)
    assert out.key.is_unique
    out.to_csv(PROJECT / "reports" / "claims_revision.tsv", sep="\t", index=False)
    return out
