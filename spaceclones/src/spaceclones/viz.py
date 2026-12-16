"""Figures of protocol section 9. One function per figure; each returns (figure, table behind it).

Every function reads only result tables, so a figure whose tables are missing raises and is listed as omitted
by the caller. Colours and markers come from style.py: naive tests orange, geometry-preserving nulls blue.
"""
from __future__ import annotations

import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import gates, style
from .config import PROJECT, RESULTS, outdir
from .style import CLASS_LABEL, DARK, GENERATOR_LABEL, GREY, METHOD, PLATFORM_MARKER, SIZES

W2 = 7.2                                                       # full page width in inches
CLASSES = ["foreign", "foreign_score", "intrinsic_high", "intrinsic_low"]
PLATFORMS = ["Xenium", "bead array", "Visium"]


# ----------------------------------------------------------------------------- helpers
def save(fig, exp: str, name: str, table: pd.DataFrame | None = None) -> str:
    """Write results/<exp>/figures/<name>.png and the table behind it; return the path relative to the project."""
    f = outdir(exp, "figures") / f"{name}.png"
    fig.savefig(f)
    if table is not None:
        table.to_csv(outdir(exp) / f"{name}_data.tsv", sep="\t", index=False)
    plt.close(fig)
    return str(f.relative_to(PROJECT))


def pooled(d: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    """Pooled false-positive rate (percent) with a 95% interval per group (see gates._pooled)."""
    rows = []
    for key, g in d.groupby(by, sort=False):
        r, lo, hi, ns = gates._pooled(g)
        key = key if isinstance(key, tuple) else (key,)
        rows.append({**dict(zip(by, key)), "rate": 100 * r, "lo": 100 * lo, "hi": 100 * hi, "n_sections": ns, "n_tests": int(g["n_tests"].sum())})
    return pd.DataFrame(rows)


def pp_curve(hists) -> tuple[np.ndarray, np.ndarray]:
    """Cumulative share of p-values below each bin edge from 20-bin histograms (a P-P curve against uniform)."""
    h = np.sum([np.asarray(json.loads(x) if isinstance(x, str) else x, float) for x in hists], axis=0)
    return np.linspace(0, 1, len(h) + 1), np.r_[0, np.cumsum(h) / h.sum()]


def _heat(ax, M: np.ndarray, rows: list[str], cols: list[str], vmax: float = 60, cmap: str = "Oranges", fmt: str = "{:.0f}"):
    im = ax.imshow(M, cmap=cmap, vmin=0, vmax=vmax, aspect="auto")
    ax.set_xticks(range(len(cols)), cols)
    ax.set_yticks(range(len(rows)), rows)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(M[i, j]):
                ax.text(j, i, fmt.format(M[i, j]), ha="center", va="center", fontsize=SIZES[1], color="white" if M[i, j] > 0.55 * vmax else DARK)
            else:
                ax.text(j, i, "–", ha="center", va="center", fontsize=SIZES[1], color=GREY)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    return im


def short_name(section: str) -> str:
    """Section names short enough for an axis."""
    import re

    s = re.sub(r"^GSM\d+_", "", section).replace("Xenium_breast_", "breast ").replace("_spatial", "").replace("NSCLC_5k_", "lung ")
    s = re.sub(r"_(L\d)$", "", s).replace("Mouse_xenograft", "xenograft").replace("Proximal_stomach", "stomach").replace("BE_section", "Barrett ").replace("CRC", "colorectal")
    return s.replace("_", " ")


def _released(fpr: pd.DataFrame) -> pd.DataFrame:
    return fpr[fpr["data_state"] == "as_released"]


# ----------------------------------------------------------------------------- Figure 1: toy
def fig1_toy() -> tuple[plt.Figure, pd.DataFrame]:
    """Shows: the toy tissue with one compact and one scattered label, misassigned stromal counts, and the naive
    false-positive rate by gene type, misassignment rate, architecture and clone size (E0)."""
    from .sim import Toy, ToyParams

    style.apply()
    ref = json.loads((RESULTS / "E0" / "tables" / "port.json").read_text())
    lab = ref["labels"]
    p = ToyParams()
    toy = Toy(p)
    stroma = None
    while True:                                                 # one regional tissue with a large enough component
        stroma = toy.make_tissue("regional")
        order = toy.grow_orders(stroma, 1)
        if order is not None:
            break
    epi = ~stroma
    clone = order[0, :100]
    scattered = toy.rng.choice(np.flatnonzero(epi), 100, replace=False)
    true = np.where(stroma, toy.rng.poisson(100.0, p.N), 0).astype(np.int64)      # stromal marker, G = 5
    obs = toy.spill(true, 0.10).astype(float)

    fig = plt.figure(figsize=(W2, 5.4))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.0], hspace=0.62, wspace=0.5, width_ratios=[1, 1, 0.8])
    ax = fig.add_subplot(gs[0, 0])
    img = np.where(stroma, 0.72, 1.0).reshape(p.H, p.W)
    ax.imshow(img, cmap="gray", vmin=0, vmax=1, interpolation="nearest")
    yy, xx = np.divmod(clone, p.W)
    ax.scatter(xx, yy, s=5, marker="s", color=DARK, lw=0, label="compact clone")
    yy, xx = np.divmod(scattered, p.W)
    ax.scatter(xx, yy, s=9, marker="o", facecolor="none", edgecolor=style.PURPLE, lw=0.8, label="scattered label")
    ax.set_xticks([]), ax.set_yticks([])
    ax.scatter([], [], s=9, marker="s", color="#B8B8B8", lw=0, label="stromal cell")
    ax.set_title("Two labels of 100 cells")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=1, handletextpad=0.2, markerscale=1.4, borderaxespad=0.3)
    for s in ax.spines.values():
        s.set_visible(True), s.set_linewidth(0.5)
    style.letter(ax, "a", dx=-0.08)

    ax = fig.add_subplot(gs[0, 1])
    shown = np.where(epi, obs, np.nan).reshape(p.H, p.W)
    cm = plt.get_cmap("Oranges").copy()
    cm.set_bad("#B8B8B8")
    im = ax.imshow(shown, cmap=cm, vmin=0, vmax=np.nanpercentile(shown, 99), interpolation="nearest")
    inside = np.zeros(p.N, bool)
    inside[clone] = True
    ax.contour(inside.reshape(p.H, p.W).astype(float), levels=[0.5], colors=DARK, linewidths=0.8)
    ax.set_xticks([]), ax.set_yticks([])
    ax.set_title("Stromal marker in epithelium")
    cb = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.05, pad=0.04)
    cb.set_label("misassigned counts per cell", fontsize=SIZES[1])
    cb.ax.tick_params(labelsize=SIZES[2], length=2)
    for s in ax.spines.values():
        s.set_visible(True), s.set_linewidth(0.5)
    style.letter(ax, "b", dx=-0.08)

    # d: rate against clone size at rho = 0.10
    ax = fig.add_subplot(gs[0, 2])
    rows = []
    marks = {"G=5 10x": "o", "G=5 marker": "s"}
    ends = []
    for arch, ls in (("regional", "-"), ("blobs", "--")):
        tab = np.asarray(ref[arch]["naive_FPR_pct_by_gene_x_size_rho10"])
        for g, m in marks.items():
            y = tab[lab["genes"].index(g)]
            ax.plot(lab["sizes"], y, ls=ls, marker=m, color=style.ORANGE, mfc=style.ORANGE if arch == "regional" else "white")
            ends.append([y[-1], f"{'marker' if 'marker' in g else 'graded'}, {'regional' if arch == 'regional' else 'patches'}"])
            rows += [{"panel": "d", "architecture": arch, "gene": g, "clone_size": s, "rho": 0.10, "naive_fpr_pct": v} for s, v in zip(lab["sizes"], y)]
    ends.sort()
    ypos = [e[0] for e in ends]
    for i in range(1, len(ypos)):                               # keep the direct labels at least 7 points apart
        ypos[i] = max(ypos[i], ypos[i - 1] + 7)
    for (y, text), yl in zip(ends, ypos):
        ax.annotate(text, (lab["sizes"][-1], y), xytext=(lab["sizes"][-1] * 1.18, yl), textcoords="data", va="center", fontsize=SIZES[1], color="#A84A02",
                    arrowprops=dict(arrowstyle="-", lw=0.4, color="#A84A02", shrinkA=0, shrinkB=2))
    ax.set_xscale("log")
    ax.set_xticks(lab["sizes"], [str(s) for s in lab["sizes"]])
    ax.minorticks_off()
    ax.set_xlim(20, 520), ax.set_ylim(0, 86)
    style.nominal(ax)
    ax.set_xlabel("cells per clone"), ax.set_ylabel("naive false-positive rate (%)")
    ax.set_title("Clone size")
    style.letter(ax, "d", dx=-0.34)

    # c: heat maps by gene type x rho for both architectures
    sub = gs[1, :].subgridspec(1, 2, wspace=0.34)
    names = [f"{'graded' if k == '10x' else 'marker'}, {G} gene{'s' if G > 1 else ''}" for G, k in p.genes]
    for j, arch in enumerate(("blobs", "regional")):
        ax = fig.add_subplot(sub[0, j])
        M = np.asarray(ref[arch]["naive_FPR_pct_by_gene_x_rho_n100"])
        im = _heat(ax, M, names if j == 0 else [""] * len(names), [f"{int(100 * r)}%" for r in lab["rho"]], vmax=65)
        ax.set_xlabel("share of transcripts misassigned to a neighbour")
        ax.set_title(f"{'Stroma in patches' if arch == 'blobs' else 'Stromal density varies by region'}: naive rate (%)")
        rows += [{"panel": "c", "architecture": arch, "gene": lab["genes"][i], "clone_size": 100, "rho": lab["rho"][k], "naive_fpr_pct": M[i, k]}
                 for i in range(M.shape[0]) for k in range(M.shape[1])]
        if j == 0:
            style.letter(ax, "c", dx=-0.42, dy=1.06)
    return fig, pd.DataFrame(rows)


# ----------------------------------------------------------------------------- Figure 2: geometry and misassignment
def fig2_regime() -> tuple[plt.Figure, pd.DataFrame]:
    """Shows: compactness of real clones against toy and null clones (E1), foreign counts against the share of
    other-type neighbours, and the effective misassignment rate per section (E2)."""
    style.apply()
    geo = pd.read_parquet(RESULTS / "E1" / "tables" / "clone_geometry.parquet")
    geo = geo[geo["n_cells"] >= 25]
    sp = pd.read_csv(RESULTS / "E2" / "tables" / "spillover.tsv", sep="\t")
    e0 = json.loads((RESULTS / "E0" / "tables" / "e0_summary.json").read_text())["toy_same_clone_frac_median"]
    rows = []
    fig, axes = plt.subplots(1, 3, figsize=(W2, 2.9), gridspec_kw={"wspace": 0.85, "width_ratios": [1.0, 1.05, 0.85]})

    ax = axes[0]
    rng = np.random.default_rng(1)
    names = {"D1": "in-vitro\nclusters", "D6": "tumour\nlesions"}
    for i, ds in enumerate(["D1", "D6"]):
        v = geo.loc[geo["dataset"] == ds, "same_clone_frac"].to_numpy()
        if not len(v):
            continue
        ax.scatter(i + rng.uniform(-0.16, 0.16, len(v)), v, s=7, color=DARK, alpha=0.55, lw=0, marker="o" if ds == "D1" else "s")
        ax.plot([i - 0.26, i + 0.26], [np.median(v)] * 2, color=DARK, lw=1.6)
        ax.text(i, 1.02, f"n = {len(v)}", ha="center", va="bottom", fontsize=SIZES[1], color=GREY)
        rows += [{"panel": "a", "dataset": ds, "value": x, "what": "same_clone_frac of a real clone (>= 25 cells)"} for x in v]
    for arch, n in (("regional", "100"), ("blobs", "100")):
        y = e0[arch][n]
        ax.plot([1.55, 1.85], [y, y], color=GREY, lw=1.2)
        rows.append({"panel": "a", "dataset": f"toy_{arch}_{n}", "value": y, "what": "median same_clone_frac of toy clones"})
    ax.text(1.7, max(e0["regional"]["100"], e0["blobs"]["100"]) + 0.03, "lattice\nmodel", ha="center", va="bottom", fontsize=SIZES[1], color=GREY)
    ax.set_xticks([0, 1], [names["D1"], names["D6"]])
    ax.set_xlim(-0.5, 2.05), ax.set_ylim(0, 1.12)
    ax.set_ylabel("share of a cell's neighbours\nin the same clone")
    ax.set_title("Real clones")
    style.letter(ax, "a", dx=-0.34)

    ax = axes[1]
    edges = np.array([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    for _, r in sp.iterrows():
        if not isinstance(r.get("share_by_hetero_bin"), str):
            continue
        y, n = np.asarray(json.loads(r["share_by_hetero_bin"]), float), np.asarray(json.loads(r["cells_by_hetero_bin"]), float)
        x = np.array([0.0, 0.125, 0.375, 0.625, 0.875])            # bins of e2.metrics: no such neighbour, then quarters
        if len(y) != len(x):
            continue
        ok = np.isfinite(y) & (n >= 50)
        if ok.sum() < 3:
            continue
        ax.plot(x[ok], 100 * y[ok], marker=PLATFORM_MARKER.get(r["platform"], "o"), ms=3, lw=0.9, color=DARK, alpha=0.8,
                ls={"Xenium": "-", "bead array": "--", "Visium": ":"}.get(r["platform"], "-"))
        rows += [{"panel": "b", "dataset": r["dataset"], "section": r["section"], "platform": r["platform"], "hetero_bin_mid": a, "value": 100 * b, "n_cells": c,
                  "what": "foreign share of counts (%)"} for a, b, c in zip(x[ok], y[ok], n[ok])]
    handles = [plt.Line2D([], [], color=DARK, marker=PLATFORM_MARKER[p], ms=3, lw=0.9, ls={"Xenium": "-", "bead array": "--", "Visium": ":"}[p], label=p)
               for p in PLATFORMS if p in set(sp["platform"])]
    ax.legend(handles=handles, loc="lower right", bbox_to_anchor=(1.02, 0.22), handlelength=2.4, borderaxespad=0.0)
    ax.set_yscale("log")
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0], ["0", "0.25", "0.5", "0.75", "1"])
    ax.set_xlabel("share of neighbours of another type"), ax.set_ylabel("foreign genes, % of a cell's counts")
    ax.set_title("Foreign counts")
    style.letter(ax, "b", dx=-0.34)

    ax = axes[2]
    d = sp[sp["effective_rho"].notna()].reset_index(drop=True)
    d = d.sort_values(["platform", "effective_rho"]).reset_index(drop=True)
    for i, r in d.iterrows():
        ax.errorbar(100 * r["effective_rho"], i, xerr=[[100 * (r["effective_rho"] - r["effective_rho_lo"])], [100 * (r["effective_rho_hi"] - r["effective_rho"])]],
                    fmt=PLATFORM_MARKER.get(r["platform"], "o"), color=DARK, ms=4, lw=0.9, capsize=1.5)
        rows.append({"panel": "c", "dataset": r["dataset"], "section": r["section"], "platform": r["platform"], "value": 100 * r["effective_rho"],
                     "lo": 100 * r["effective_rho_lo"], "hi": 100 * r["effective_rho_hi"], "what": "effective misassignment rate (%)"})
    ax.set_yticks(range(len(d)), [short_name(r["section"]) for _, r in d.iterrows()])
    for arch_rho in (5, 10, 20):
        ax.axvline(arch_rho, color=GREY, lw=0.5, ls=":")
    ax.set_xscale("log")
    ax.set_xticks([5, 10, 20, 40], ["5", "10", "20", "40"])
    ax.minorticks_off()
    ax.set_ylim(-0.6, len(d) - 0.4)
    ax.set_xlabel("effective misassignment\nrate (%)")
    ax.set_title("Per section")
    style.letter(ax, "c", dx=-0.62)
    return fig, pd.DataFrame(rows)


# ----------------------------------------------------------------------------- Figure 3: naive tests on real tissue
def fig3_naive() -> tuple[plt.Figure, pd.DataFrame]:
    """Shows: false-positive rates of naive and model-based tests for null clones on real tissue, by test, gene
    class and platform; genes passing 5% FDR for one null clone; P-P curves; rate against clone size and compactness (E3)."""
    style.apply()
    fpr = _released(pd.read_parquet(RESULTS / "E3" / "tables" / "fpr.parquet"))
    rows = []
    fig = plt.figure(figsize=(W2, 8.0))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.2, 1.0, 1.0], hspace=0.55)
    row2 = gs[1].subgridspec(1, 2, width_ratios=[2.3, 1], wspace=0.3)
    row3 = gs[2].subgridspec(1, 3, wspace=0.62)
    LS = {"Xenium": "-", "bead array": "--", "Visium": ":"}

    # a: heat map test x (platform, class), growth-model clones of 100 cells
    ax = fig.add_subplot(gs[0])
    tests = [t for t in ["T1", "T2", "T3", "T4", "T5", "T6", "T6cov"] if (fpr["test"] == t).any()]
    d100 = fpr[(fpr["size"] == 100) & (fpr["generator"] == "fpp")]
    plats = [p for p in PLATFORMS if (d100["platform"] == p).any()]
    cols = [(p, c) for p in plats for c in CLASSES]
    P = pooled(d100[d100["gene_class"].isin(CLASSES)], ["test", "platform", "gene_class"])
    M = np.full((len(tests), len(cols)), np.nan)
    for _, r in P.iterrows():
        if r["test"] in tests and (r["platform"], r["gene_class"]) in cols:
            M[tests.index(r["test"]), cols.index((r["platform"], r["gene_class"]))] = r["rate"]
            rows.append({"panel": "a", **r.to_dict(), "generator": "fpp", "size": 100})
    short = {"foreign": "foreign\ngenes", "foreign_score": "foreign\nscores", "intrinsic_high": "intrinsic\nhigh I", "intrinsic_low": "intrinsic\nlow I"}
    _heat(ax, M, [METHOD[t][3] for t in tests], [short[c] for _, c in cols], vmax=70)
    for k, p in enumerate(plats):
        n_sec = d100[d100["platform"] == p]["section"].nunique()
        ax.text(k * 4 + 1.5, -0.75, f"{p} ({n_sec} section{'s' if n_sec != 1 else ''})", ha="center", va="bottom", fontsize=SIZES[0])
        if k:
            ax.axvline(k * 4 - 0.5, color="white", lw=3)
    ax.set_title("False-positive rate (%) at α = 0.05, growth-model null clones of 100 cells (nominal: 5)", pad=20)
    style.letter(ax, "a", dx=-0.3, dy=1.16)

    # b: genes passing 5% FDR for one null clone
    ax = fig.add_subplot(row2[0])
    b = fpr[(fpr["test"] == "T2") & (fpr["gene_class"] == "all") & (fpr["size"] == 100) & fpr["generator"].isin(["scattered", "fpp", "transplant_D6"])]
    secs = b[["platform", "dataset", "section"]].drop_duplicates()
    secs["o"] = secs["platform"].map({"Visium": 0, "Xenium": 1, "bead array": 2})
    secs = secs.sort_values(["o", "dataset", "section"]).reset_index(drop=True)
    off = {"scattered": -0.24, "fpp": 0.0, "transplant_D6": 0.24}
    gm = {"scattered": ("o", "white", "scattered"), "fpp": ("s", style.ORANGE, "growth model"), "transplant_D6": ("D", "white", "lesion shapes")}
    for g in ("scattered", "fpp", "transplant_D6"):
        d = b[b["generator"] == g]
        x = d["section"].map({s: i for i, s in enumerate(secs["section"])}).to_numpy() + off[g]
        pct, p90 = 100 * d["bh_hits_median"] / d["n_genes"], 100 * d["bh_hits_p90"] / d["n_genes"]
        ax.vlines(x, pct, p90, color=style.ORANGE, lw=0.9)
        ax.scatter(x, pct, marker=gm[g][0], s=15, facecolor=gm[g][1], edgecolor=style.ORANGE, lw=0.9, zorder=3, label=gm[g][2])
        rows += [{"panel": "b", "section": s, "platform": p, "generator": g, "test": "T2", "size": 100, "bh_hits_median": m, "bh_hits_p90": q, "n_genes": n}
                 for s, p, m, q, n in zip(d["section"], d["platform"], d["bh_hits_median"], d["bh_hits_p90"], d["n_genes"])]
    for p, t_ in secs.groupby("platform", sort=False):
        ax.text(t_.index.to_numpy().mean(), -0.3, p, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=SIZES[1])
        if t_.index.min():
            ax.axvline(t_.index.min() - 0.5, color=GREY, lw=0.4)
    ax.set_xticks(range(len(secs)), [short_name(s).replace("breast ", "br ").replace("lung ", "lu ").replace("xenograft", "xeno").replace("colorectal", "CRC").replace("stomach", "stom").replace("Barrett", "BE")
                                    for s in secs["section"]], rotation=45, ha="right", rotation_mode="anchor")
    ax.set_ylabel("genes passing 5% FDR for one\nnull clone (% of tested genes)")
    ax.set_ylim(-2, None)
    ax.legend(loc="upper right", handletextpad=0.2, borderaxespad=0.2)
    ax.set_title("Genes called for one null clone (correct value: 0)")
    style.letter(ax, "b", dx=-0.2)

    # c: P-P curves, growth-model clones of 100 cells, all sections
    ax = fig.add_subplot(row2[1])
    c = fpr[(fpr["size"] == 100) & (fpr["generator"] == "fpp") & (fpr["gene_class"] == "all")]
    for t in ["T2", "T6", "T5"]:
        dd = c[c["test"] == t]
        if dd.empty:
            continue
        x, y = pp_curve(dd["p_hist"])
        col, mk, ls, lab = METHOD[t]
        ax.plot(x, y, color=col, ls=ls, marker=mk, ms=2.5, markevery=4, label=lab.split(" (")[0])
        rows += [{"panel": "c", "test": t, "p": a_, "share_below": v} for a_, v in zip(x, y)]
    ax.plot([0, 1], [0, 1], color=DARK, lw=0.7, ls=(0, (4, 3)))
    ax.set_xlim(0, 1), ax.set_ylim(0, 1.02)
    ax.set_xlabel("p-value"), ax.set_ylabel("share of null tests below")
    ax.legend(loc="lower right", handletextpad=0.3, borderaxespad=0.2)
    ax.set_title("Null p-values")
    style.letter(ax, "c", dx=-0.36)

    # d: rate against clone size (growth-model clones)
    ax = fig.add_subplot(row3[0])
    dsz = fpr[(fpr["test"] == "T2") & (fpr["generator"] == "fpp") & (fpr["gene_class"] == "all")]
    Pz = pooled(dsz, ["platform", "size"])
    for p, d in Pz.groupby("platform"):
        d = d.sort_values("size")
        ax.errorbar(d["size"], d["rate"], yerr=[d["rate"] - d["lo"], d["hi"] - d["rate"]], color=style.ORANGE, marker=PLATFORM_MARKER[p], ms=4, ls=LS[p], capsize=1.5,
                    mfc="white" if p != "Xenium" else style.ORANGE, label=p)
        rows += [{"panel": "d", **r} for r in d.to_dict("records")]
    ax.set_xscale("log")
    sizes = sorted(dsz["size"].unique())
    ax.set_xticks(sizes, [f"{int(s):,}" for s in sizes])
    ax.minorticks_off()
    ax.set_xlim(18, 2300)
    style.nominal(ax)
    ax.legend(loc="upper left", handletextpad=0.3, borderaxespad=0.0)
    ax.set_ylim(0, None)
    ax.set_xlabel("cells per clone"), ax.set_ylabel("false-positive rate (%)")
    ax.set_title("Clone size")
    style.letter(ax, "d", dx=-0.34)

    # e: rate against compactness, one point per section x generator
    ax = fig.add_subplot(row3[1])
    e = fpr[(fpr["test"] == "T2") & (fpr["gene_class"] == "all") & (fpr["size"] == 100)]
    for p in [q for q in PLATFORMS if (e["platform"] == q).any()]:
        d = e[e["platform"] == p]
        ax.scatter(d["same_clone_frac"], 100 * d["fpr05"], marker=PLATFORM_MARKER[p], s=13, facecolor="none", edgecolor=style.ORANGE, lw=0.8, label=p)
        rows += [{"panel": "e", "platform": p, "section": s, "generator": g, "same_clone_frac": x, "rate": 100 * y}
                 for s, g, x, y in zip(d["section"], d["generator"], d["same_clone_frac"], d["fpr05"])]
    style.nominal(ax)
    ax.set_xlim(-0.04, 1.0), ax.set_ylim(0, None)
    ax.set_xlabel("share of neighbours in the same clone")
    ax.set_ylabel("false-positive rate (%)")
    ax.legend(loc="upper left", handletextpad=0.1, borderaxespad=0.1)
    ax.set_title("Compactness")
    style.letter(ax, "e", dx=-0.34)

    # f: by gene class, both compact generators
    ax = fig.add_subplot(row3[2])
    f = fpr[(fpr["test"] == "T2") & (fpr["size"] == 100) & fpr["generator"].isin(["transplant_D6", "fpp"]) & fpr["gene_class"].isin(CLASSES)]
    Pf = pooled(f, ["generator", "gene_class"])
    for g in ("fpp", "transplant_D6"):
        d = Pf[Pf["generator"] == g].set_index("gene_class").reindex(CLASSES).dropna(subset=["rate"])
        y = np.array([CLASSES.index(k) for k in d.index]) + (-0.15 if g == "fpp" else 0.15)
        ax.errorbar(d["rate"], y, xerr=[d["rate"] - d["lo"], d["hi"] - d["rate"]], fmt=gm[g][0], color=style.ORANGE, mfc=gm[g][1], ms=4, capsize=1.5, label=gm[g][2])
        rows += [{"panel": "f", "generator": g, "gene_class": k, **r} for k, r in d.to_dict("index").items()]
    ax.set_yticks(range(len(CLASSES)), [short[c] for c in CLASSES])
    ax.invert_yaxis()
    style.nominal(ax, axis="x")
    ax.set_xlim(0, None)
    ax.set_xlabel("false-positive rate (%)")
    ax.legend(loc="lower right", handletextpad=0.2, borderaxespad=0.1)
    ax.set_title("Gene class")
    style.letter(ax, "f", dx=-0.5)
    return fig, pd.DataFrame(rows)


# ----------------------------------------------------------------------------- Figure 4: mechanism
def fig4_mechanism() -> tuple[plt.Figure, pd.DataFrame]:
    """Shows: the false-positive rate in three data states (as released, thinned to nucleus depth, nucleus only),
    foreign against intrinsic genes per section, and the variance inflation of clone means: against Moran's I,
    as a predictor of each gene's false-positive rate, and as effective sample size against clone size (E3)."""
    style.apply()
    fpr = pd.read_parquet(RESULTS / "E3" / "tables" / "fpr.parquet")
    gen = "transplant_D6"
    d = fpr[(fpr["size"] == 100) & (fpr["generator"] == gen)]
    rows = []
    vif_f = RESULTS / "E3" / "tables" / "variance_inflation.parquet"
    has_vif = vif_f.exists()
    fig = plt.figure(figsize=(W2, 5.9 if has_vif else 2.9))
    gs = fig.add_gridspec(2 if has_vif else 1, 3, hspace=0.62, wspace=0.62)
    arms = [("as_released", "T2", "released"), ("depth_matched", "T2", "thinned"), ("nucleus_only", "T2", "nucleus\nonly")]
    nuc_secs = sorted(d[d["data_state"] == "nucleus_only"]["section"].unique())
    for j, (classes, title) in enumerate(((["foreign", "foreign_score"], "Foreign genes and scores"), (["intrinsic_high"], "Intrinsic, high Moran's I"))):
        ax = fig.add_subplot(gs[0, j])
        for k, sec in enumerate(nuc_secs):
            ys = []
            for st_, t_, _ in arms:
                g = d[(d["section"] == sec) & (d["data_state"] == st_) & (d["test"] == t_) & d["gene_class"].isin(classes)]
                r = gates._pooled(g)
                ys.append(100 * r[0] if r[3] else np.nan)
                rows.append({"panel": "a", "section": sec, "arm": st_, "test": t_, "classes": "+".join(classes), "rate": ys[-1], "n_tests": int(g["n_tests"].sum())})
            ax.plot(range(len(arms)), ys, marker="os"[k % 2], color=style.ORANGE, mfc="white" if k else style.ORANGE, label=short_name(sec))
        ax.set_xticks(range(len(arms)), [a_[2] for a_ in arms])
        ax.set_xlim(-0.35, len(arms) - 0.65)
        ax.legend(loc="upper right", handletextpad=0.3, borderaxespad=0.0)
        style.nominal(ax)
        ax.set_ylim(0, None)
        ax.set_ylabel("false-positive rate (%)")
        ax.set_title(title)
        if j == 0:
            style.letter(ax, "a", dx=-0.3)

    ax = fig.add_subplot(gs[0, 2])
    rel = d[(d["data_state"] == "as_released") & (d["test"] == "T2")]
    k = 0
    for sec, g in rel.groupby("section"):
        if not g["gene_class"].isin(["foreign"]).any():
            continue
        f = gates._pooled(g[g["gene_class"] == "foreign"])[0]
        i = gates._pooled(g[g["gene_class"].isin(["intrinsic_high", "intrinsic_low"])])[0]
        p = g["platform"].iloc[0]
        ax.plot([0, 1], [100 * f, 100 * i], marker=PLATFORM_MARKER[p], color=style.ORANGE, lw=0.8, ms=4, mfc="white")
        rows.append({"panel": "b", "section": sec, "platform": p, "foreign": 100 * f, "intrinsic": 100 * i})
        k += 1
    ax.set_xticks([0, 1], ["foreign\ngenes", "intrinsic\ngenes"])
    ax.set_xlim(-0.35, 1.35)
    style.nominal(ax)
    ax.set_ylim(0, None)
    ax.set_ylabel("false-positive rate (%)")
    handles = [plt.Line2D([], [], color=style.ORANGE, marker=PLATFORM_MARKER[p], mfc="white", ms=4, lw=0.8, label=p) for p in PLATFORMS if p in set(rel["platform"])]
    ax.legend(handles=handles, loc="upper left", handletextpad=0.3, borderaxespad=0.0)
    ax.set_title(f"By section (n = {k})")
    style.letter(ax, "b", dx=-0.3)
    if not has_vif:
        return fig, pd.DataFrame(rows)

    v = pd.read_parquet(vif_f)
    v = v[np.isfinite(v["vif"]) & (v["vif"] > 0)]
    v100 = v[(v["generator"] == "fpp") & (v["size"] == 100)]
    ax = fig.add_subplot(gs[1, 0])
    for p in [q for q in PLATFORMS if (v100["platform"] == q).any()]:
        dd = v100[v100["platform"] == p]
        ax.scatter(dd["moran_i"], dd["vif"], s=3, marker=PLATFORM_MARKER[p], facecolor="none", edgecolor=DARK, lw=0.35, alpha=0.55, label=p, rasterized=True)
    ax.axhline(1, color=DARK, lw=0.7, ls=(0, (4, 3)))
    ax.set_yscale("log")
    ax.set_xlabel("Moran's I of the gene"), ax.set_ylabel("variance inflation factor")
    ax.legend(loc="lower right", handletextpad=0.1, borderaxespad=0.1, markerscale=2.5)
    ax.set_title("Autocorrelation")
    style.letter(ax, "c", dx=-0.3)
    rows += [{"panel": "c", "section": s, "gene_class": c, "moran_i": m, "vif": x} for s, c, m, x in zip(v100["section"], v100["gene_class"], v100["moran_i"], v100["vif"])]

    ax = fig.add_subplot(gs[1, 1])
    pcol = "fpr_predicted_both" if "fpr_predicted_both" in v100.columns else "fpr_predicted"
    ok = v100[np.isfinite(v100[pcol])]
    ax.scatter(100 * ok[pcol], 100 * ok["fpr_observed"], s=3, facecolor="none", edgecolor=style.ORANGE, lw=0.35, alpha=0.55, rasterized=True)
    lim = 103.0
    ax.plot([0, lim], [0, lim], color=DARK, lw=0.7, ls=(0, (4, 3)))
    ax.set_xlim(0, lim), ax.set_ylim(0, lim)
    ax.set_xlabel("predicted rate (%)"), ax.set_ylabel("observed false-positive rate (%)")
    ax.set_title("Prediction per gene")
    style.letter(ax, "d", dx=-0.3)
    rows += [{"panel": "d", "section": s, "gene": g, "fpr_predicted": 100 * a_, "fpr_observed": 100 * b_, "prediction": pcol} for s, g, a_, b_ in zip(ok["section"], ok["gene"], ok[pcol], ok["fpr_observed"])]

    ax = fig.add_subplot(gs[1, 2])
    e = v[(v["generator"] == "fpp") & v["gene_class"].isin(["intrinsic_high", "intrinsic_low"]) & v["dataset"].isin(["S2", "D5"])]
    med = e.groupby(["dataset", "gene_class", "size"])["n_eff"].median().reset_index()
    names = {"S2": "breast Xenium", "D5": "bead array"}
    for (ds, cls_), dd in med.groupby(["dataset", "gene_class"]):
        dd = dd.sort_values("size")
        ax.plot(dd["size"], dd["n_eff"], color=DARK, marker="o" if ds == "S2" else "^", ms=4, ls="-" if cls_ == "intrinsic_high" else "--",
                mfc=DARK if cls_ == "intrinsic_high" else "white")
        ax.annotate(f"{names[ds]}, {'high' if cls_ == 'intrinsic_high' else 'low'} I", (dd["size"].iloc[-1], dd["n_eff"].iloc[-1]), xytext=(4, 0), textcoords="offset points",
                    va="center", fontsize=SIZES[1], color=GREY)
        rows += [{"panel": "e", "dataset": ds, "gene_class": cls_, "size": s, "n_eff_median": x} for s, x in zip(dd["size"], dd["n_eff"])]
    sizes = sorted(med["size"].unique())
    ax.plot(sizes, sizes, color=DARK, lw=0.7, ls=(0, (4, 3)))
    ax.set_xscale("log"), ax.set_yscale("log")
    ax.set_xticks(sizes, [f"{int(s):,}" for s in sizes])
    ax.minorticks_off()
    ax.set_xlim(sizes[0] * 0.8, sizes[-1] * 18)
    ax.set_xlabel("cells per clone"), ax.set_ylabel("effective sample size")
    ax.set_title("What a clone is worth")
    style.letter(ax, "e", dx=-0.3)
    return fig, pd.DataFrame(rows)


# ----------------------------------------------------------------------------- Figure 5: nulls
COND_LABEL = {"fpp 25": "growth\n25", "fpp 100": "growth\n100", "fpp 400": "growth\n400", "transplant_D6 25": "lesion\n25", "transplant_D6 100": "lesion\n100",
              "misspec_dispersed": "25%\ndispersed", "misspec_label_noise": "10%\nnoise"}


def fig5_nulls() -> tuple[plt.Figure, pd.DataFrame]:
    """Shows: P-P curves of null p-values per null; false-positive rates per condition (pooled, with the 3-7% band)
    and per platform (heat map); power against the spiked effect; compactness of relocated copies (E4)."""
    from matplotlib.patches import Rectangle

    style.apply()
    cal = pd.read_parquet(RESULTS / "E4" / "tables" / "calibration.parquet")
    power = pd.read_parquet(RESULTS / "E4" / "tables" / "power.parquet")
    nulls_ = [n for n in ["N0", "N1", "N2", "N3", "N4"] if (cal["null"] == n).any()]
    filled = {"N0": True, "N1": False, "N2": False, "N3": False, "N4": True}
    rows = []
    fig = plt.figure(figsize=(W2, 8.4))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.0, 0.95, 1.0], hspace=0.6)
    row1 = gs[0].subgridspec(1, 2, width_ratios=[1, 2.2], wspace=0.32)
    row3 = gs[2].subgridspec(1, 3, wspace=0.5)

    # a: P-P curves, clones of 100 cells
    ax = fig.add_subplot(row1[0])
    a = cal[(cal["gene_class"] == "all") & (cal["scenario"] == "matched") & (cal["size"] == 100)]
    for n in nulls_:
        d = a[a["null"] == n]
        if d.empty:
            continue
        x, y = pp_curve(d["p_hist"])
        col, mk, ls, lab = METHOD[n]
        ax.plot(x, y, color=col, ls=ls, marker=mk, ms=2.8, mfc=col if filled[n] else "white", markevery=(nulls_.index(n) % 4, 4), label=n)
        rows += [{"panel": "a", "null": n, "p": u, "share_below": v} for u, v in zip(x, y)]
    ax.plot([0, 1], [0, 1], color=DARK, lw=0.7, ls=(0, (4, 3)))
    ax.set_xlim(0, 1), ax.set_ylim(0, 1.02)
    ax.set_xlabel("p-value"), ax.set_ylabel("share of null tests below")
    ax.legend(loc="lower right", handletextpad=0.3, borderaxespad=0.1)
    ax.set_title("Null p-values, 100 cells")
    style.letter(ax, "a", dx=-0.34)

    # b: rate by condition, all sections pooled
    ax = fig.add_subplot(row1[1])
    b = cal[cal["gene_class"] == "all"].copy()
    b["cond"] = b["scenario"].where(b["scenario"] != "matched", b["generator"] + " " + b["size"].astype(str))
    conds = [c for c in COND_LABEL if (b["cond"] == c).any()]
    Pb = pooled(b, ["null", "cond"])
    ax.axhspan(3, 7, color="#DDDDDD", zorder=0)
    for n in nulls_:
        d = Pb[Pb["null"] == n].set_index("cond").reindex(conds)
        x = np.arange(len(conds)) + (nulls_.index(n) - (len(nulls_) - 1) / 2) * 0.15
        col, mk, ls, lab = METHOD[n]
        ok = d["rate"].notna().to_numpy()
        ax.errorbar(x[ok], d["rate"][ok], yerr=[(d["rate"] - d["lo"])[ok], (d["hi"] - d["rate"])[ok]], fmt=mk, color=col, ms=4, capsize=1.2, lw=0.8,
                    mfc=col if filled[n] else "white", label=lab)
        rows += [{"panel": "b", "null": n, "condition": c, **r} for c, r in d[ok].to_dict("index").items()]
    ax.set_yscale("log")
    ax.set_yticks([2, 3, 5, 7, 10, 20, 30], ["2", "3", "5", "7", "10", "20", "30"])
    ax.minorticks_off()
    ax.set_xticks(range(len(conds)), [COND_LABEL[c] for c in conds])
    ax.set_ylabel("false-positive rate (%)")
    ax.set_title("All sections pooled (grey band: 3–7%)")
    style.letter(ax, "b", dx=-0.13)

    # c: heat map null x (platform, condition)
    ax = fig.add_subplot(gs[1])
    plats = [p for p in PLATFORMS if (b["platform"] == p).any()]
    cols = [(p, c) for p in plats for c in conds if ((b["platform"] == p) & (b["cond"] == c)).any()]
    Pc = pooled(b, ["null", "platform", "cond"])
    M = np.full((len(nulls_), len(cols)), np.nan)
    for _, r in Pc.iterrows():
        if (r["platform"], r["cond"]) in cols:
            M[nulls_.index(r["null"]), cols.index((r["platform"], r["cond"]))] = r["rate"]
            rows.append({"panel": "c", **r.to_dict()})
    _heat(ax, M, [METHOD[n][3] for n in nulls_], [COND_LABEL[c].replace("\n", " ") for _, c in cols], vmax=30, fmt="{:.1f}")
    plt.setp(ax.get_xticklabels(), rotation=40, ha="right", rotation_mode="anchor")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(M[i, j]) and not (2 <= M[i, j] <= 10):
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec=DARK, lw=0.9))
    start = 0
    for p in plats:
        n_c = sum(1 for q, _ in cols if q == p)
        n_sec = b[b["platform"] == p]["section"].nunique()
        ax.text(start + (n_c - 1) / 2, -0.75, f"{p} ({n_sec} sections)", ha="center", va="bottom", fontsize=SIZES[0])
        if start:
            ax.axvline(start - 0.5, color="white", lw=3)
        start += n_c
    ax.set_title("False-positive rate (%) by platform; outlined: outside 2–10%", pad=20)
    style.letter(ax, "c", dx=-0.36, dy=1.2)

    # d: power by effect, per generator
    gens = [g for g in ["fpp", "transplant_D6"] if (power["generator"] == g).any()]
    for j, g in enumerate(gens):
        ax = fig.add_subplot(row3[j])
        d = power[(power["generator"] == g) & (power["size"] == 100)]
        for n in nulls_:
            dd = d[d["null"] == n]
            if dd.empty:
                continue
            y = dd.groupby("effect").apply(lambda t: np.average(t["detected"], weights=t["n_tests"]), include_groups=False)
            col, mk, ls, lab = METHOD[n]
            ax.plot(100 * y.index, 100 * y.values, color=col, ls=ls, marker=mk, ms=4, mfc=col if filled[n] else "white", label=n)
            rows += [{"panel": "d", "generator": g, "null": n, "effect_pct": 100 * e, "detected_pct": 100 * v} for e, v in y.items()]
        ax.set_xticks([5, 10, 20, 40])
        ax.set_xlim(2, 43), ax.set_ylim(0, None)
        ax.set_xlabel("spiked increase in expression (%)")
        ax.set_ylabel("spiked genes detected (%)")
        ax.set_title(f"Power: {'growth-model' if g == 'fpp' else 'lesion-shaped'} clones")
        if j == 0:
            ax.legend(loc="upper left", ncol=2, handletextpad=0.3, columnspacing=0.8, borderaxespad=0.1)
            style.letter(ax, "d", dx=-0.3)

    # e: compactness of relocated copies against the original clone
    f = RESULTS / "E4" / "tables" / "transplant_fidelity.tsv"
    if f.exists():
        ax = fig.add_subplot(row3[2])
        tf = pd.read_csv(f, sep="\t")
        mk_ = {("fpp", 25): ("o", "growth 25"), ("fpp", 100): ("s", "growth 100"), ("fpp", 400): ("^", "growth 400"), ("transplant_D6", 100): ("D", "lesion 100")}
        for (g, s), d in tf.groupby(["generator", "size"]):
            if (g, s) in mk_:
                ax.scatter(d["same_clone_frac_observed"], d["same_clone_frac_copies"], marker=mk_[(g, s)][0], s=9, facecolor="none", edgecolor=style.BLUE, lw=0.6, alpha=0.7, label=mk_[(g, s)][1])
        ax.plot([0, 1], [0, 1], color=DARK, lw=0.7, ls=(0, (4, 3)))
        ax.set_xlim(0, 1), ax.set_ylim(0, 1)
        ax.set_xlabel("original clone"), ax.set_ylabel("relocated copies")
        ax.legend(loc="upper left", handletextpad=0.1, borderaxespad=0.1)
        ax.set_title("Same-clone share (N2)")
        style.letter(ax, "e", dx=-0.3)
        rows += [{"panel": "e", **r} for r in tf.to_dict("records")]
    return fig, pd.DataFrame(rows)


# ----------------------------------------------------------------------------- Figure 6: positive control
def fig6_control() -> tuple[plt.Figure, pd.DataFrame]:
    """Shows: for each Perturb-map lesion, the p-value of the stromal score under label permutation and under
    relocation nulls and matched local controls, and the share of genes called per lesion (E6)."""
    style.apply()
    les = pd.read_csv(RESULTS / "E6" / "tables" / "lesions.tsv", sep="\t")
    ret = pd.read_csv(RESULTS / "E6" / "tables" / "retention.tsv", sep="\t")
    sel = str(ret["selected_null"].iloc[0])
    shown = list(dict.fromkeys(["N0", sel, "N2", "N4"]))
    les["grp"] = les["knockout"].map(lambda k: 0 if k == "Tgfbr2" else (2 if k.startswith("KP") else 1))
    les = les.sort_values(["grp", "knockout", "section", "lesion"]).reset_index(drop=True)
    fig, axes = plt.subplots(1, 2, figsize=(W2, 0.2 * len(les) + 1.5), gridspec_kw={"wspace": 0.1}, sharey=True)
    y = np.arange(len(les))
    filled = {"N0": True, "N1": False, "N2": False, "N3": False, "N4": True}
    logp = {n: -np.log10(les[f"p_score_{n}"].clip(lower=1e-3)) for n in shown}
    ax = axes[0]
    ax.hlines(y, np.nanmin(np.vstack(list(logp.values())), 0), np.nanmax(np.vstack(list(logp.values())), 0), color=GREY, lw=0.6, zorder=1)
    for n in shown:
        col, mk, ls, lab = METHOD[n]
        ax.scatter(logp[n], y, marker=mk, s=18, facecolor=col if filled[n] else "white", edgecolor=col, lw=0.9, zorder=3, label=lab)
    ax.axvline(-np.log10(0.05), color=DARK, lw=0.7, ls=(0, (4, 3)))
    ax.set_yticks(y, [f"{r['lesion']} ({r['n_spots']} spots)" for _, r in les.iterrows()])
    for g_, name in ((0, "Tgfbr2"), (1, "other"), (2, "no knockout (KP)")):
        idx = np.flatnonzero(les["grp"].to_numpy() == g_)
        if len(idx):
            ax.text(-0.52, idx.mean(), name, transform=ax.get_yaxis_transform(), rotation=90, ha="center", va="center", fontsize=SIZES[1], color=GREY)
            if idx.min() > 0:
                for a_ in axes:
                    a_.axhline(idx.min() - 0.5, color=GREY, lw=0.4)
    ax.invert_yaxis()
    ax.set_xlabel("−log10 p of the stromal score (dashed: p = 0.05)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.14), ncol=2, handletextpad=0.2, columnspacing=1.0)
    ax.set_title("Collagen and fibroblast score per lesion")
    style.letter(ax, "a", dx=-0.62)
    ax = axes[1]
    share = {n: (100 * les[f"genes_p05_{n}"] / les["n_genes_tested"]).where(les[f"p_score_{n}"].notna()) for n in shown}
    ax.hlines(y, np.nanmin(np.vstack(list(share.values())), 0), np.nanmax(np.vstack(list(share.values())), 0), color=GREY, lw=0.6, zorder=1)
    for n in shown:
        col, mk, ls, lab = METHOD[n]
        ax.scatter(share[n], y, marker=mk, s=18, facecolor=col if filled[n] else "white", edgecolor=col, lw=0.9, zorder=3)
    ax.axvline(5, color=DARK, lw=0.7, ls=(0, (4, 3)))
    ax.set_xlim(0, None)
    ax.set_xlabel("genes with p ≤ 0.05 (% of tested genes; dashed: 5%)")
    ax.set_title("Genes differing per lesion")
    style.letter(ax, "b", dx=-0.06)
    return fig, les.drop(columns=["grp"])


# ----------------------------------------------------------------------------- extended data
def figS1_instrument() -> tuple[plt.Figure, pd.DataFrame]:
    """Shows: the false-positive rate of every test for scattered labels, per section (instrument check, E3 step 0)."""
    style.apply()
    inst = pd.read_csv(RESULTS / "E3" / "tables" / "instrument_check.tsv", sep="\t")
    inst = inst[inst["data_state"] == "as_released"]
    tests = [t for t in ["T1", "T2", "T3", "T4", "T5", "T6", "T6cov"] if (inst["test"] == t).any()]
    fig, ax = plt.subplots(figsize=(4.6, 2.8))
    ax.axhspan(3, 7, color="#DDDDDD", zorder=0)
    rng = np.random.default_rng(3)
    for i, t in enumerate(tests):
        d = inst[inst["test"] == t]
        col, mk, ls, lab = METHOD[t]
        for p, dd in d.groupby("platform"):
            ax.scatter(i + rng.uniform(-0.2, 0.2, len(dd)), 100 * dd["fpr05"], marker=PLATFORM_MARKER[p], s=14, facecolor="none", edgecolor=col, lw=0.8)
    style.nominal(ax)
    ax.set_xticks(range(len(tests)), tests)
    ax.set_ylim(0, 10)
    ax.set_ylabel("false-positive rate (%), scattered labels")
    handles = [plt.Line2D([], [], color=DARK, marker=PLATFORM_MARKER[p], mfc="none", ms=4, lw=0, label=p) for p in PLATFORMS if p in set(inst["platform"])]
    ax.legend(handles=handles, loc="upper left", ncol=3, handletextpad=0.1, columnspacing=0.8, borderaxespad=0.0)
    ax.set_title(f"Negative control: one point per section (n = {inst['section'].nunique()}); grey band 3–7%")
    return fig, inst


# ----------------------------------------------------------------------------- Figure: relabelled lesions (revision)
def fig_relabel() -> tuple[plt.Figure, pd.DataFrame]:
    """Shows: real lesions without an assigned knockout, split at random into two groups (715 splits), tested with
    spots (Wilcoxon test stratified by section) or with lesions as replicates; and the real comparison of
    Tgfbr2-knockout lesions against them."""
    from scipy import stats as sps

    style.apply()
    T = RESULTS / "R1" / "tables"
    sp = pd.read_csv(T / "relabel_splits.tsv", sep="\t")
    summ = json.load(open(T / "relabel_summary.json"))
    rg = pd.read_parquet(T / "real_comparison.parquet")
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.45), gridspec_kw={"wspace": 0.62, "width_ratios": [1.15, 0.9, 1.0]})
    SPOT, LES = (style.ORANGE, "s", "spots as replicates"), (GREY, "D", "lesions as replicates")
    rows = []

    # a: share of splits with at least x genes called
    ax = axs[0]
    x = np.unique(np.r_[np.arange(1, 10), np.round(np.logspace(1, np.log10(summ["n_genes"]), 160))]).astype(int)
    for col, (c, mk, lab), real in (("disc_spot", SPOT, summ["real_disc_spot"]), ("disc_lesion", LES, summ["real_disc_lesion_welch"])):
        y = np.array([100 * (sp[col] >= v).mean() for v in x])
        ax.step(x, y, where="post", color=c, lw=1.2, label=lab)
        yr = 100 * (sp[col] >= real).mean()
        ax.plot([real], [yr], marker=mk, ms=5, mfc="white", mec=c, mew=1.2, ls="none", zorder=5)
        ax.annotate(f"knockout:\n{real:,} genes", (real, yr), xytext=(-10, 26) if col == "disc_spot" else (-8, 10), textcoords="offset points",
                    ha="right", va="bottom", fontsize=SIZES[1], color=c if c != GREY else DARK,
                    arrowprops=dict(arrowstyle="-", lw=0.5, color=DARK, shrinkA=0, shrinkB=3))
        rows += [{"panel": "a", "test": lab, "genes_called_at_least": int(v), "share_of_splits_pct": float(s)} for v, s in zip(x, y)]
    ax.set_xscale("log")
    ax.set_xlim(0.8, summ["n_genes"] * 1.3), ax.set_ylim(-3, 112)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_xlabel(f"genes called at 5% FDR (of {summ['n_genes']:,})")
    ax.set_ylabel("splits with at least\nthis many genes (%)")
    hs = ax.get_legend_handles_labels()[0]
    ax.legend(hs, ["spots", "lesions"], title="replicates", title_fontsize=SIZES[1], alignment="left", loc="center left", bbox_to_anchor=(0.0, 0.55),
              handlelength=1.2, handletextpad=0.4, borderaxespad=0.2)
    ax.set_title("Random groups of lesions")
    style.letter(ax, "a", dx=-0.32)

    # b: false-positive rate of each split
    ax = axs[1]
    rng = np.random.default_rng(5)
    for i, (col, (c, mk, lab)) in enumerate((("fpr_spot", SPOT), ("fpr_lesion", LES))):
        v = 100 * sp[col].to_numpy()
        ax.scatter(i + rng.uniform(-0.25, 0.25, len(v)), v, s=3, color=c, alpha=0.25, lw=0, rasterized=True)
        ax.plot([i - 0.33, i + 0.33], [np.median(v)] * 2, color=DARK, lw=1.6, solid_capstyle="butt")
        rows += [{"panel": "b", "test": lab, "median_pct": float(np.median(v)), "min_pct": float(v.min()), "max_pct": float(v.max())}]
    style.nominal(ax)
    ax.set_xticks([0, 1], ["spots", "lesions"])
    ax.set_xlim(-0.6, 1.6), ax.set_ylim(0, None)
    ax.set_xlabel("replicate"), ax.set_ylabel("false-positive rate (%)")
    ax.set_title(f"Per split (n = {len(sp)})")
    style.letter(ax, "b", dx=-0.36)

    # c: the real comparison, gene by gene
    ax = axs[2]
    lx = -np.log10(np.clip(rg["p_lesion_welch"].to_numpy(), 1e-300, 1))
    ly = -(sps.norm.logsf(np.abs(rg["z_spot"].to_numpy())) + np.log(2)) / np.log(10)
    ax.scatter(lx, ly, s=2, color=GREY, alpha=0.35, lw=0, rasterized=True)
    lim = float(np.ceil(lx.max()))
    ax.plot([0, lim], [0, lim], color=DARK, lw=0.7, ls=(0, (4, 3)))
    off = {"Col1a1": (10, 2), "Col1a2": (12, -8), "Col3a1": (12, -6)}
    for g_, o in off.items():
        m = (rg["gene"] == g_).to_numpy()
        if m.any():
            ax.scatter(lx[m], ly[m], s=16, facecolor="white", edgecolor=style.ORANGE, lw=1.1, zorder=4)
            ax.annotate(g_, (lx[m][0], ly[m][0]), xytext=o, textcoords="offset points", fontsize=SIZES[1], style="italic", va="center",
                        arrowprops=dict(arrowstyle="-", lw=0.5, color=DARK, shrinkA=0, shrinkB=3))
    ax.set_xlim(0, lim), ax.set_ylim(0, None)
    ax.set_xlabel("−log10 p, lesions as replicates"), ax.set_ylabel("−log10 p, spots as replicates")
    ax.set_title("Knockout against other lesions")
    style.letter(ax, "c", dx=-0.3)
    rows += [{"panel": "c", "test": "n_genes", "median_pct": float(len(rg))}]
    return fig, pd.DataFrame(rows)



# ----------------------------------------------------------------------------- Figure: power (revision)
def fig_power() -> tuple[plt.Figure, pd.DataFrame]:
    """Shows: detection of a spiked 20% effect against the false-positive rate a test really has (ROC), and the
    error rate and power of tests on groups of clones by number of clones and cells per clone."""
    style.apply()
    roc = pd.read_csv(RESULTS / "R2" / "tables" / "roc.tsv", sep="\t")
    mp = pd.read_csv(RESULTS / "R2" / "tables" / "matched_power.tsv", sep="\t")
    dp = pd.read_csv(RESULTS / "R3" / "tables" / "design_power.tsv", sep="\t")
    g = dp.groupby(["design", "platform", "n_cells", "n_clones", "unit", "effect"], as_index=False)[["rejections", "tests"]].sum()
    g["rate"] = 100 * g["rejections"] / g["tests"]
    CELL, CLONE = style.ORANGE, DARK
    fig = plt.figure(figsize=(7.2, 4.9))
    gs = fig.add_gridspec(2, 1, hspace=0.6)
    top = gs[0].subgridspec(1, 3, wspace=0.34)
    bot = gs[1].subgridspec(1, 4, wspace=0.72)
    rows = []

    # a: ROC per platform, growth-model clones of 100 cells, 20% effect
    for j, plat in enumerate(PLATFORMS):
        ax = fig.add_subplot(top[j])
        r = roc[(roc["platform"] == plat) & (roc["gen"] == "fpp")]
        for k, lab in (("N0z", "label permutation"), ("N1", "re-grown clones (N1)"), ("N3", "own shape, moved (N3)")):
            col, mk, ls, _ = METHOD["N0" if k == "N0z" else k]
            d = r[r["null"] == k].sort_values("threshold")
            ax.plot(np.r_[0, 100 * d["fpr"]], np.r_[0, 100 * d["tpr"]], color=col, ls=ls, lw=1.2, label=lab)
            m = mp[(mp["platform"] == plat) & (mp["gen"] == "fpp") & (mp["effect"] == 0.2) & (mp["null"] == k)].iloc[0]
            ax.plot([100 * m["fpr_nominal"]], [100 * m["power_nominal"]], marker=mk, ms=5, mfc="white", mec=col, mew=1.1, ls="none", zorder=5)
            rows.append({"panel": "a", "platform": plat, "method": lab, "fpr_at_p05": 100 * m["fpr_nominal"], "power_at_p05": 100 * m["power_nominal"],
                         "power_at_5pct_error": 100 * m["power_matched"]})
        ax.axvline(5, color=DARK, lw=0.7, ls=(0, (4, 3)), zorder=0.5)
        ax.set_xlim(0, 30), ax.set_ylim(0, 100 if plat == "Visium" else 56)
        ax.set_xlabel("actual false-positive rate (%)")
        ax.set_title(f"{plat} ({int(mp[(mp['platform'] == plat) & (mp['gen'] == 'fpp')]['n_sections'].iloc[0])} sections)")
        if j == 0:
            ax.set_ylabel("spiked genes detected (%)")
            style.letter(ax, "a", dx=-0.3)
            ax.legend(loc="upper left", bbox_to_anchor=(0.12, 1.0), handlelength=2.0, handletextpad=0.4, borderaxespad=0.0)

    def line(ax, sel, **kw):
        d = g
        for c, v in sel.items():
            d = d[d[c] == v]
        d = d.sort_values("n_clones")
        ax.plot(d["n_clones"], d["rate"], **kw)
        rows.extend({"panel": kw.get("gid", ""), **sel, "n_clones": int(a), "rate": float(b)} for a, b in zip(d["n_clones"], d["rate"]))

    def kaxis(ax, xlabel="clones per group"):
        ax.set_xscale("log"), ax.set_xticks([3, 5, 10, 20], ["3", "5", "10", "20"]), ax.minorticks_off()
        ax.set_xlim(2.5, 24), ax.set_xlabel(xlabel)

    # b: groups of null clones, error rate
    ax = fig.add_subplot(bot[0])
    for plat in ("Xenium", "bead array"):
        mk, ls = PLATFORM_MARKER[plat], {"Xenium": "-", "bead array": "--"}[plat]
        line(ax, dict(design="group", platform=plat, n_cells=100, unit="cell", effect=0.0), color=CELL, marker=mk, ms=4, ls=ls,
             mfc=CELL if plat == "Xenium" else "white", gid="b")
        line(ax, dict(design="group", platform=plat, n_cells=100, unit="clone", effect=0.0), color=CLONE, marker=mk, ms=4, ls=ls,
             mfc=CLONE if plat == "Xenium" else "white", gid="b")
    style.nominal(ax)
    kaxis(ax)
    ax.set_ylim(0, 32), ax.set_ylabel("false-positive rate (%)")
    ax.annotate("cells as\nreplicates", (0.98, 17.9), xycoords=("axes fraction", "data"), ha="right", va="center", fontsize=SIZES[1], color="#A84A02")
    ax.annotate("clones as\nreplicates", (0.98, 12.5), xycoords=("axes fraction", "data"), ha="right", va="center", fontsize=SIZES[1], color=CLONE)
    handles = [plt.Line2D([], [], color=DARK, marker=PLATFORM_MARKER[p], ms=4, ls=l, mfc=DARK if p == "Xenium" else "white", label=p)
               for p, l in (("Xenium", "-"), ("bead array", "--"))]
    ax.legend(handles=handles, loc="upper left", handlelength=2.0, handletextpad=0.3, borderaxespad=0.0)
    ax.set_title("No effect")
    style.letter(ax, "b", dx=-0.42)

    # c: power of the clone-level test by clones per group and cells per clone
    ax = fig.add_subplot(bot[1])
    for n, mk, ls in ((400, "D", "-"), (100, "s", "--"), (25, "o", ":")):
        line(ax, dict(design="group", platform="Xenium", n_cells=n, unit="clone", effect=0.4), color=CLONE, marker=mk, ms=4, ls=ls, mfc="white", label=f"{n}", gid="c")
    kaxis(ax)
    ax.set_ylim(0, 100), ax.set_ylabel("power (%)")
    ax.legend(loc="upper left", title="cells per clone", title_fontsize=SIZES[1], alignment="left", handlelength=2.0, handletextpad=0.3, borderaxespad=0.0)
    ax.set_title("40% effect")
    style.letter(ax, "c", dx=-0.42)

    # d: the same number of cells in 5 or in 20 clones
    ax = fig.add_subplot(bot[2])
    pairs = [(500, (5, 100), (20, 25)), (2000, (5, 400), (20, 100))]
    for i, (tot, few, many) in enumerate(pairs):
        for eff, dx, col in ((0.2, -0.16, GREY), (0.4, 0.16, CLONE)):
            v = []
            for K, n in (few, many):
                d = g[(g["design"] == "group") & (g["platform"] == "Xenium") & (g["n_cells"] == n) & (g["n_clones"] == K) & (g["unit"] == "clone") & (g["effect"] == eff)]
                v.append(float(d["rate"].iloc[0]))
            ax.plot([i + dx, i + dx], v, color=col, lw=1.0)
            ax.plot([i + dx], [v[0]], marker="o", ms=5, mfc="white", mec=col, mew=1.1)
            ax.plot([i + dx], [v[1]], marker="o", ms=5, mfc=col, mec=col)
            rows.append({"panel": "d", "cells_per_group": tot, "effect": eff, "power_5_clones": v[0], "power_20_clones": v[1]})
    ax.set_xticks([0, 1], ["500", "2,000"]), ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0, 100), ax.set_xlabel("cells per group"), ax.set_ylabel("power (%)")
    handles = [plt.Line2D([], [], color=CLONE, marker="o", ms=5, mfc="white", ls="none", label="5 clones"),
               plt.Line2D([], [], color=CLONE, marker="o", ms=5, mfc=CLONE, ls="none", label="20 clones"),
               plt.Line2D([], [], color=GREY, lw=1.0, label="20% effect"), plt.Line2D([], [], color=CLONE, lw=1.0, label="40% effect")]
    ax.legend(handles=handles, loc="upper left", handlelength=1.4, handletextpad=0.4, borderaxespad=0.0)
    ax.set_title("Cells or clones")
    style.letter(ax, "d", dx=-0.42)

    # e: one clone against the other clones of a set
    ax = fig.add_subplot(bot[3])
    line(ax, dict(design="one", platform="Xenium", n_cells=100, unit="cell", effect=0.0), color=CELL, marker="s", ms=4, ls="-", label="error, cells", gid="e")
    line(ax, dict(design="one", platform="Xenium", n_cells=100, unit="clone", effect=0.0), color=CLONE, marker="D", ms=4, ls="-", label="error, clones", gid="e")
    line(ax, dict(design="one", platform="Xenium", n_cells=100, unit="clone", effect=0.4), color=CLONE, marker="D", ms=4, ls="--", mfc="white", label="power, clones", gid="e")
    style.nominal(ax)
    kaxis(ax, "clones in the set")
    ax.set_ylim(0, 60), ax.set_ylabel("tests with p < 0.05 (%)")
    ax.legend(loc="upper left", handlelength=2.0, handletextpad=0.3, borderaxespad=0.0)
    ax.set_title("One against the rest")
    style.letter(ax, "e", dx=-0.42)
    return fig, pd.DataFrame(rows)



FIGURES = [("fig1", "E0", fig1_toy), ("fig2", "E1", fig2_regime), ("fig3", "E3", fig3_naive), ("fig4", "E3", fig4_mechanism),
           ("fig5", "E4", fig5_nulls), ("fig6", "E6", fig6_control), ("figS1", "E3", figS1_instrument),
           ("fig_relabel", "R1", fig_relabel), ("fig_power", "R2", fig_power)]


def make_all() -> dict:
    """Draw every figure whose tables exist; return {name: path} and {name: reason} for those omitted."""
    done, omitted = {}, {}
    for name, exp, fn in FIGURES:
        try:
            fig, tab = fn()
            done[name] = save(fig, exp, name, tab)
        except Exception as e:                                  # a figure must never stop the finaliser
            plt.close("all")
            omitted[name] = f"{type(e).__name__}: {str(e)[:200]}"
    return {"done": done, "omitted": omitted}
