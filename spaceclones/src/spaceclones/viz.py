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

    fig = plt.figure(figsize=(W2, 5.0))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.02], hspace=0.5, wspace=0.42)
    ax = fig.add_subplot(gs[0, 0])
    img = np.where(stroma, 0.72, 1.0).reshape(p.H, p.W)
    ax.imshow(img, cmap="gray", vmin=0, vmax=1, interpolation="nearest")
    yy, xx = np.divmod(clone, p.W)
    ax.scatter(xx, yy, s=5, marker="s", color=DARK, lw=0, label="compact clone")
    yy, xx = np.divmod(scattered, p.W)
    ax.scatter(xx, yy, s=9, marker="o", facecolor="none", edgecolor=style.PURPLE, lw=0.8, label="scattered label")
    ax.set_xticks([]), ax.set_yticks([])
    ax.set_title("Two labels of 100 cells")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=2, columnspacing=0.8, handletextpad=0.2, markerscale=1.4)
    ax.text(0.0, -0.2, "grey: stromal cells; white: epithelial cells", transform=ax.transAxes, fontsize=SIZES[1], color=GREY)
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
    ax.set_title("Stromal marker counted in epithelial cells")
    cb = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.05, pad=0.04)
    cb.set_label("misassigned counts per cell (10% misassignment)", fontsize=SIZES[1])
    cb.ax.tick_params(labelsize=SIZES[2], length=2)
    for s in ax.spines.values():
        s.set_visible(True), s.set_linewidth(0.5)
    style.letter(ax, "b", dx=-0.08)

    # d: rate against clone size at rho = 0.10
    ax = fig.add_subplot(gs[0, 2])
    rows = []
    marks = {"G=5 10x": "o", "G=5 marker": "s"}
    for arch, ls in (("regional", "-"), ("blobs", "--")):
        tab = np.asarray(ref[arch]["naive_FPR_pct_by_gene_x_size_rho10"])
        for g, m in marks.items():
            y = tab[lab["genes"].index(g)]
            ax.plot(lab["sizes"], y, ls=ls, marker=m, color=style.ORANGE, mfc=style.ORANGE if arch == "regional" else "white")
            ax.annotate(f"{'marker' if 'marker' in g else 'graded'}, {arch}", (lab["sizes"][-1], y[-1]), xytext=(4, 0), textcoords="offset points",
                        va="center", fontsize=SIZES[1], color="#A84A02")
            rows += [{"panel": "d", "architecture": arch, "gene": g, "clone_size": s, "rho": 0.10, "naive_fpr_pct": v} for s, v in zip(lab["sizes"], y)]
    ax.set_xscale("log")
    ax.set_xticks(lab["sizes"], [str(s) for s in lab["sizes"]])
    ax.minorticks_off()
    ax.set_xlim(20, 520), ax.set_ylim(0, 82)
    style.nominal(ax)
    ax.set_xlabel("cells per clone"), ax.set_ylabel("naive false-positive rate (%)")
    ax.set_title("Larger clones, more false calls")
    style.letter(ax, "d", dx=-0.3)

    # c: heat maps by gene type x rho for both architectures
    sub = gs[1, :].subgridspec(1, 2, wspace=0.34)
    names = [f"{'graded' if k == '10x' else 'marker'}, {G} gene{'s' if G > 1 else ''}" for G, k in p.genes]
    for j, arch in enumerate(("blobs", "regional")):
        ax = fig.add_subplot(sub[0, j])
        M = np.asarray(ref[arch]["naive_FPR_pct_by_gene_x_rho_n100"])
        im = _heat(ax, M, names if j == 0 else [""] * len(names), [f"{int(100 * r)}%" for r in lab["rho"]], vmax=65)
        ax.set_xlabel("share of transcripts misassigned to a neighbour")
        ax.set_title(f"{'Stroma in patches' if arch == 'blobs' else 'Stroma density varies by region'}: naive false-positive rate (%)")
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
    fig, axes = plt.subplots(1, 3, figsize=(W2, 2.75), gridspec_kw={"wspace": 0.55, "width_ratios": [1.0, 1.0, 1.05]})

    ax = axes[0]
    rng = np.random.default_rng(1)
    names = {"D1": "barcode clusters\nin vitro (D1)", "D6": "tumour lesions\nin vivo (D6)"}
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
        ax.plot([1.42, 1.62], [y, y], color=GREY, lw=1.2)
        rows.append({"panel": "a", "dataset": f"toy_{arch}_{n}", "value": y, "what": "median same_clone_frac of toy clones"})
    ax.annotate("toy clones\n(100 cells)", (1.52, np.mean([e0["regional"]["100"], e0["blobs"]["100"]])), xytext=(1.52, 0.62), ha="center", va="top",
                fontsize=SIZES[1], color=GREY)
    ax.set_xticks([0, 1], [names["D1"], names["D6"]])
    ax.set_xlim(-0.5, 1.8), ax.set_ylim(0, 1.1)
    ax.set_ylabel("share of a cell's neighbours\nin the same clone")
    ax.set_title("Real clones")
    style.letter(ax, "a", dx=-0.34)

    ax = axes[1]
    edges = np.array([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    for _, r in sp.iterrows():
        if not isinstance(r.get("share_by_hetero_bin"), str):
            continue
        y, n = np.asarray(json.loads(r["share_by_hetero_bin"]), float), np.asarray(json.loads(r["cells_by_hetero_bin"]), float)
        x = np.linspace(0, 1, len(y) + 1)
        x = (x[:-1] + x[1:]) / 2
        ok = np.isfinite(y) & (n >= 50)
        if ok.sum() < 3:
            continue
        ax.plot(x[ok], 100 * y[ok], marker=PLATFORM_MARKER.get(r["platform"], "o"), ms=3, lw=0.9, color=DARK, alpha=0.8,
                ls={"Xenium": "-", "bead array": "--", "Visium": ":"}.get(r["platform"], "-"))
        rows += [{"panel": "b", "dataset": r["dataset"], "section": r["section"], "platform": r["platform"], "hetero_bin_mid": a, "value": 100 * b, "n_cells": c,
                  "what": "foreign share of counts (%)"} for a, b, c in zip(x[ok], y[ok], n[ok])]
    handles = [plt.Line2D([], [], color=DARK, marker=PLATFORM_MARKER[p], ms=3, lw=0.9, ls={"Xenium": "-", "bead array": "--", "Visium": ":"}[p], label=p)
               for p in PLATFORMS if p in set(sp["platform"])]
    ax.legend(handles=handles, loc="upper left", handlelength=2.4)
    ax.set_yscale("log")
    ax.set_xlabel("share of neighbours of another type"), ax.set_ylabel("foreign genes, % of a cell's counts")
    ax.set_title("Foreign counts follow neighbours")
    style.letter(ax, "b", dx=-0.34)

    ax = axes[2]
    d = sp[sp["effective_rho"].notna()].reset_index(drop=True)
    d = d.sort_values(["platform", "effective_rho"]).reset_index(drop=True)
    for i, r in d.iterrows():
        ax.errorbar(100 * r["effective_rho"], i, xerr=[[100 * (r["effective_rho"] - r["effective_rho_lo"])], [100 * (r["effective_rho_hi"] - r["effective_rho"])]],
                    fmt=PLATFORM_MARKER.get(r["platform"], "o"), color=DARK, ms=4, lw=0.9, capsize=1.5)
        rows.append({"panel": "c", "dataset": r["dataset"], "section": r["section"], "platform": r["platform"], "value": 100 * r["effective_rho"],
                     "lo": 100 * r["effective_rho_lo"], "hi": 100 * r["effective_rho_hi"], "what": "effective misassignment rate (%)"})
    short = lambda s: s.replace("Xenium_breast_", "breast ").replace("GSM", "").replace("_spatial", "").replace("_", " ")[:22]
    ax.set_yticks(range(len(d)), [f"{short(r['section'])} ({r['platform']})" for _, r in d.iterrows()])
    for arch_rho in (5, 10, 20):
        ax.axvline(arch_rho, color=GREY, lw=0.5, ls=":")
    ax.set_xscale("log")
    ax.set_xticks([5, 10, 20, 40], ["5", "10", "20", "40"])
    ax.minorticks_off()
    ax.set_ylim(-0.6, len(d) - 0.4)
    ax.set_xlabel("effective misassignment rate (%)\n(dotted: values used in the toy)")
    ax.set_title("Misassignment per section")
    style.letter(ax, "c", dx=-0.95)
    return fig, pd.DataFrame(rows)


# ----------------------------------------------------------------------------- Figure 3: naive tests on real tissue
def fig3_naive() -> tuple[plt.Figure, pd.DataFrame]:
    """Shows: false-positive rates of naive and model-based tests for null clones on real tissue, by test, gene
    class and platform; genes passing 5% FDR for one null clone; P-P curves; rate against clone size and compactness (E3)."""
    style.apply()
    fpr = _released(pd.read_parquet(RESULTS / "E3" / "tables" / "fpr.parquet"))
    rows = []
    fig = plt.figure(figsize=(W2, 6.9))
    gs = fig.add_gridspec(3, 12, height_ratios=[1.2, 1.0, 1.0], hspace=0.62, wspace=2.2)

    # a: heat map test x (platform, class), compact clones of 100 cells (real lesion shapes where they fit, else growth model)
    ax = fig.add_subplot(gs[0, :])
    tests = [t for t in ["T1", "T2", "T3", "T4", "T5", "T6", "T6cov"] if (fpr["test"] == t).any()]
    d100 = fpr[(fpr["size"] == 100) & (fpr["generator"] == "fpp")]
    plats = [p for p in PLATFORMS if (d100["platform"] == p).any()]
    cols, M = [], []
    for p in plats:
        for c in CLASSES:
            cols.append((p, c))
    P = pooled(d100[d100["gene_class"].isin(CLASSES)], ["test", "platform", "gene_class"])
    M = np.full((len(tests), len(cols)), np.nan)
    for _, r in P.iterrows():
        if r["test"] in tests and (r["platform"], r["gene_class"]) in cols:
            M[tests.index(r["test"]), cols.index((r["platform"], r["gene_class"]))] = r["rate"]
            rows.append({"panel": "a", **r.to_dict(), "generator": "fpp", "size": 100})
    short = {"foreign": "foreign\ngenes", "foreign_score": "foreign\nscores", "intrinsic_high": "intrinsic\nhigh I", "intrinsic_low": "intrinsic\nlow I"}
    im = _heat(ax, M, [METHOD[t][3] for t in tests], [short[c] for _, c in cols], vmax=70)
    for k, p in enumerate(plats):
        n_sec = d100[d100["platform"] == p]["section"].nunique()
        ax.text(k * 4 + 1.5, -0.75, f"{p} ({n_sec} section{'s' if n_sec != 1 else ''})", ha="center", va="bottom", fontsize=SIZES[0])
        if k:
            ax.axvline(k * 4 - 0.5, color="white", lw=3)
    ax.set_title("False-positive rate (%) at α = 0.05 for compact null clones of 100 cells; nominal value 5", pad=20)
    style.letter(ax, "a", dx=-0.3, dy=1.16)

    # b: genes passing 5% FDR for one null clone
    ax = fig.add_subplot(gs[1, :5])
    b = fpr[(fpr["test"] == "T2") & (fpr["gene_class"] == "all") & (fpr["size"] == 100) & fpr["generator"].isin(["scattered", "fpp", "transplant_D6"])]
    secs = b[["platform", "dataset", "section"]].drop_duplicates().sort_values(["platform", "dataset", "section"]).reset_index(drop=True)
    off = {"scattered": -0.24, "fpp": 0.0, "transplant_D6": 0.24}
    gm = {"scattered": ("o", "white"), "fpp": ("s", style.ORANGE), "transplant_D6": ("D", style.ORANGE)}
    for g, d in b.groupby("generator"):
        x = d["section"].map({s: i for i, s in enumerate(secs["section"])}).to_numpy() + off[g]
        pct = 100 * d["bh_hits_median"] / d["n_genes"]
        p90 = 100 * d["bh_hits_p90"] / d["n_genes"]
        ax.vlines(x, pct, p90, color=style.ORANGE, lw=0.9)
        ax.scatter(x, pct, marker=gm[g][0], s=16, facecolor=gm[g][1], edgecolor=style.ORANGE, lw=0.9, zorder=3, label=GENERATOR_LABEL[g])
        rows += [{"panel": "b", "section": s, "platform": p, "generator": g, "test": "T2", "size": 100, "bh_hits_median": m, "bh_hits_p90": q, "n_genes": n}
                 for s, p, m, q, n in zip(d["section"], d["platform"], d["bh_hits_median"], d["bh_hits_p90"], d["n_genes"])]
    bounds = secs.groupby("platform", sort=False).apply(lambda t: (t.index.min(), t.index.max()), include_groups=False)
    for p, (i0, i1) in bounds.items():
        ax.text((i0 + i1) / 2, -0.2, p, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=SIZES[1])
        if i0:
            ax.axvline(i0 - 0.5, color=GREY, lw=0.4)
    ax.set_xticks(range(len(secs)), [str(i + 1) for i in range(len(secs))])
    ax.set_xlabel("section", labelpad=12)
    ax.set_ylabel("genes passing 5% FDR for one\nnull clone (% of tested genes)")
    ax.set_ylim(-2, None)
    ax.legend(loc="upper right", handletextpad=0.2, borderaxespad=0.1)
    ax.set_title("What an analyst would see (correct value: 0)")
    style.letter(ax, "b", dx=-0.3)

    # c: P-P curves, Xenium, compact clones of 100 cells
    ax = fig.add_subplot(gs[1, 6:9])
    c = fpr[(fpr["size"] == 100) & (fpr["generator"] == "fpp") & (fpr["gene_class"] == "all")]
    for t in ["T2", "T5", "T6"]:
        dd = c[c["test"] == t]
        if dd.empty:
            continue
        x, y = pp_curve(dd["p_hist"])
        col, mk, ls, lab = METHOD[t]
        ax.plot(x, y, color=col, ls=ls, marker=mk, ms=2.5, markevery=4, label=lab.split(" (")[0])
        rows += [{"panel": "c", "test": t, "p": a, "share_below": v} for a, v in zip(x, y)]
    ax.plot([0, 1], [0, 1], color=DARK, lw=0.7, ls=(0, (4, 3)))
    ax.set_xlim(0, 1), ax.set_ylim(0, 1.02)
    ax.set_xlabel("p-value"), ax.set_ylabel("share of null tests below")
    ax.legend(loc="lower right", handletextpad=0.3, borderaxespad=0.0)
    ax.set_title("Null p-values, all sections")
    style.letter(ax, "c", dx=-0.42)

    # d: rate against clone size (growth-model clones)
    ax = fig.add_subplot(gs[1, 9:])
    dsz = fpr[(fpr["test"] == "T2") & (fpr["generator"] == "fpp") & (fpr["gene_class"] == "all")]
    Pz = pooled(dsz, ["platform", "size"])
    for p, d in Pz.groupby("platform"):
        d = d.sort_values("size")
        ax.errorbar(d["size"], d["rate"], yerr=[d["rate"] - d["lo"], d["hi"] - d["rate"]], color=style.ORANGE, marker=PLATFORM_MARKER[p], ms=4,
                    ls={"Xenium": "-", "bead array": "--", "Visium": ":"}[p], capsize=1.5, label=p)
        rows += [{"panel": "d", **r} for r in d.to_dict("records")]
    ax.set_xscale("log")
    sizes = sorted(dsz["size"].unique())
    ax.set_xticks(sizes, [f"{int(s):,}" for s in sizes])
    ax.minorticks_off()
    style.nominal(ax)
    ax.set_ylim(0, None)
    ax.set_xlabel("cells per clone"), ax.set_ylabel("false-positive rate (%)")
    ax.legend(loc="upper left", handlelength=2.6, borderaxespad=0.0)
    ax.set_title("Clone size")
    style.letter(ax, "d", dx=-0.42)

    # e: rate against compactness, one point per section x generator x size
    ax = fig.add_subplot(gs[2, :6])
    e = fpr[(fpr["test"] == "T2") & (fpr["gene_class"] == "all") & (fpr["size"] == 100)]
    for p, d in e.groupby("platform"):
        ax.scatter(d["same_clone_frac"], 100 * d["fpr05"], marker=PLATFORM_MARKER[p], s=14, facecolor="none", edgecolor=style.ORANGE, lw=0.8, label=p)
        rows += [{"panel": "e", "platform": p, "section": s, "generator": g, "same_clone_frac": x, "rate": 100 * y}
                 for s, g, x, y in zip(d["section"], d["generator"], d["same_clone_frac"], d["fpr05"])]
    style.nominal(ax, label=True)
    ax.set_xlim(-0.03, 1.0), ax.set_ylim(0, None)
    ax.set_xlabel("share of a cell's neighbours in the same clone (mean over the null clones of one condition)")
    ax.set_ylabel("false-positive rate (%)")
    ax.legend(loc="upper left", handletextpad=0.2, borderaxespad=0.0)
    ax.set_title("Compactness: 100-cell null clones from every generator")
    style.letter(ax, "e", dx=-0.2)

    # f: by gene class, primary generator
    ax = fig.add_subplot(gs[2, 7:])
    f = fpr[(fpr["test"] == "T2") & (fpr["size"] == 100) & fpr["generator"].isin(["transplant_D6", "fpp"]) & fpr["gene_class"].isin(CLASSES)]
    Pf = pooled(f, ["generator", "gene_class"])
    for g, d in Pf.groupby("generator"):
        d = d.set_index("gene_class").reindex(CLASSES).dropna(subset=["rate"])
        y = np.array([CLASSES.index(k) for k in d.index]) + (0.14 if g == "fpp" else -0.14)
        ax.errorbar(d["rate"], y, xerr=[d["rate"] - d["lo"], d["hi"] - d["rate"]], fmt=gm[g][0], color=style.ORANGE, ms=4, capsize=1.5, label=GENERATOR_LABEL[g])
        rows += [{"panel": "f", "generator": g, "gene_class": k, **r} for k, r in d.to_dict("index").items()]
    ax.set_yticks(range(len(CLASSES)), [CLASS_LABEL[c] for c in CLASSES])
    ax.invert_yaxis()
    style.nominal(ax, axis="x")
    ax.set_xlim(0, None)
    ax.set_xlabel("false-positive rate (%), label permutation")
    ax.legend(loc="lower right", handletextpad=0.2, borderaxespad=0.0)
    ax.set_title("Gene class, all sections pooled")
    style.letter(ax, "f", dx=-0.62)
    return fig, pd.DataFrame(rows)


# ----------------------------------------------------------------------------- Figure 4: mechanism
def fig4_mechanism() -> tuple[plt.Figure, pd.DataFrame]:
    """Shows: the false-positive rate before and after each correction, one line per section, and foreign
    against intrinsic genes (E3)."""
    style.apply()
    fpr = pd.read_parquet(RESULTS / "E3" / "tables" / "fpr.parquet")
    gen = "transplant_D6"
    d = fpr[(fpr["size"] == 100) & (fpr["generator"] == gen)]
    rows = []
    fig, axes = plt.subplots(1, 3, figsize=(W2, 2.9), gridspec_kw={"wspace": 0.5, "width_ratios": [1.15, 1.15, 0.9]})
    arms = [("as_released", "T2", "as\nreleased"), ("depth_matched", "T2", "thinned to\nnucleus depth"), ("nucleus_only", "T2", "nucleus\nonly")]
    nuc_secs = sorted(d[d["data_state"] == "nucleus_only"]["section"].unique())
    for ax, classes, title, let in ((axes[0], ["foreign", "foreign_score"], "Foreign genes and scores", "a"), (axes[1], ["intrinsic_high"], "Intrinsic genes, high Moran's I", "b")):
        for k, sec in enumerate(nuc_secs):
            ys = []
            for st_, t, _ in arms:
                g = d[(d["section"] == sec) & (d["data_state"] == st_) & (d["test"] == t) & d["gene_class"].isin(classes)]
                r = gates._pooled(g)
                ys.append(100 * r[0] if r[3] else np.nan)
                rows.append({"panel": let, "section": sec, "arm": st_, "test": t, "classes": "+".join(classes), "rate": ys[-1], "n_tests": int(g["n_tests"].sum())})
            ax.plot(range(len(arms)), ys, marker="os"[k % 2], color=style.ORANGE, mfc="white" if k else style.ORANGE)
            ax.annotate(sec.replace("Xenium_breast_", "breast "), (len(arms) - 1, ys[-1]), xytext=(5, 0), textcoords="offset points", va="center", fontsize=SIZES[1], color="#A84A02")
        ax.set_xticks(range(len(arms)), [a[2] for a in arms])
        ax.set_xlim(-0.3, len(arms) - 0.25)
        style.nominal(ax)
        ax.set_ylim(0, None)
        ax.set_ylabel("false-positive rate (%)")
        ax.set_title(title)
        style.letter(ax, let, dx=-0.26)

    ax = axes[2]
    rel = d[(d["data_state"] == "as_released") & (d["test"] == "T2")]
    k = 0
    for sec, g in rel.groupby("section"):
        if not g["gene_class"].isin(["foreign"]).any():
            continue
        f = gates._pooled(g[g["gene_class"] == "foreign"])[0]
        i = gates._pooled(g[g["gene_class"].isin(["intrinsic_high", "intrinsic_low"])])[0]
        p = g["platform"].iloc[0]
        ax.plot([0, 1], [100 * f, 100 * i], marker=PLATFORM_MARKER[p], color=style.ORANGE, lw=0.8, ms=4, mfc="white")
        rows.append({"panel": "c", "section": sec, "platform": p, "foreign": 100 * f, "intrinsic": 100 * i})
        k += 1
    ax.set_xticks([0, 1], ["foreign\ngenes", "intrinsic\ngenes"])
    ax.set_xlim(-0.35, 1.35)
    style.nominal(ax)
    ax.set_ylim(0, None)
    ax.set_ylabel("false-positive rate (%)")
    handles = [plt.Line2D([], [], color=style.ORANGE, marker=PLATFORM_MARKER[p], mfc="white", ms=4, lw=0.8, label=p) for p in PLATFORMS if p in set(rel["platform"])]
    ax.legend(handles=handles, loc="upper left", handletextpad=0.3, borderaxespad=0.0)
    ax.set_title(f"By section (n = {k})")
    style.letter(ax, "c", dx=-0.36)
    return fig, pd.DataFrame(rows)


# ----------------------------------------------------------------------------- Figure 5: nulls
def fig5_nulls() -> tuple[plt.Figure, pd.DataFrame]:
    """Shows: P-P curves of null p-values per null, false-positive rates per platform and scenario with the 3-7%
    band, and power against the spiked effect (E4)."""
    style.apply()
    cal = pd.read_parquet(RESULTS / "E4" / "tables" / "calibration.parquet")
    power = pd.read_parquet(RESULTS / "E4" / "tables" / "power.parquet")
    nulls_ = [n for n in ["N0", "N1", "N2", "N3", "N4"] if (cal["null"] == n).any()]
    rows = []
    fig = plt.figure(figsize=(W2, 5.6))
    gs = fig.add_gridspec(2, 12, hspace=0.55, wspace=3.0, height_ratios=[1, 1.05])

    ax = fig.add_subplot(gs[0, :4])
    a = cal[(cal["gene_class"] == "all") & (cal["scenario"] == "matched") & (cal["size"] == 100)]
    for n in nulls_:
        d = a[a["null"] == n]
        if d.empty:
            continue
        x, y = pp_curve(d["p_hist"])
        col, mk, ls, lab = METHOD[n]
        ax.plot(x, y, color=col, ls=ls, marker=mk, ms=2.5, markevery=(nulls_.index(n) % 4, 4), label=n)
        rows += [{"panel": "a", "null": n, "p": u, "share_below": v} for u, v in zip(x, y)]
    ax.plot([0, 1], [0, 1], color=DARK, lw=0.7, ls=(0, (4, 3)))
    ax.set_xlim(0, 1), ax.set_ylim(0, 1.02)
    ax.set_xlabel("p-value"), ax.set_ylabel("share of null tests below")
    ax.legend(loc="lower right", ncol=1, handletextpad=0.3, borderaxespad=0.0)
    ax.set_title("Null p-values, 100-cell clones")
    style.letter(ax, "a", dx=-0.3)

    # b: rate by scenario and platform
    ax = fig.add_subplot(gs[0, 5:])
    b = cal[cal["gene_class"] == "all"].copy()
    b["cond"] = b["scenario"].where(b["scenario"] != "matched", b["generator"] + " " + b["size"].astype(str))
    conds = [c for c in ["fpp 25", "fpp 100", "fpp 400", "transplant_D6 25", "transplant_D6 100", "misspec_dispersed", "misspec_label_noise"] if (b["cond"] == c).any()]
    cl = {"fpp 25": "growth\n25", "fpp 100": "growth\n100", "fpp 400": "growth\n400", "transplant_D6 25": "lesion\n25", "transplant_D6 100": "lesion\n100",
          "misspec_dispersed": "25%\ndispersed", "misspec_label_noise": "10% label\nnoise"}
    Pb = pooled(b, ["null", "cond"])
    ax.axhspan(3, 7, color="#DDDDDD", zorder=0)
    for n in nulls_:
        d = Pb[Pb["null"] == n].set_index("cond").reindex(conds)
        x = np.arange(len(conds)) + (nulls_.index(n) - (len(nulls_) - 1) / 2) * 0.15
        col, mk, ls, lab = METHOD[n]
        ok = d["rate"].notna().to_numpy()
        ax.errorbar(x[ok], d["rate"][ok], yerr=[(d["rate"] - d["lo"])[ok], (d["hi"] - d["rate"])[ok]], fmt=mk, color=col, ms=4, capsize=1.2, lw=0.8,
                    mfc=col if n in ("N0", "N2", "N4") else "white", label=lab)
        rows += [{"panel": "b", "null": n, "condition": c, **r} for c, r in d[ok].to_dict("index").items()]
    ax.set_yscale("log")
    ax.set_yticks([1, 2, 3, 5, 7, 10, 20, 40], ["1", "2", "3", "5", "7", "10", "20", "40"])
    ax.minorticks_off()
    ax.set_xticks(range(len(conds)), [cl[c] for c in conds])
    ax.set_ylabel("false-positive rate (%)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=2, handletextpad=0.3, columnspacing=1.0)
    ax.set_title("All sections pooled; grey band: 3–7%")
    style.letter(ax, "b", dx=-0.14)

    # c: power by effect, per generator
    gens = [g for g in ["fpp", "transplant_D6"] if (power["generator"] == g).any()]
    for j, g in enumerate(gens):
        ax = fig.add_subplot(gs[1, (0 if j == 0 else 6):(5 if j == 0 else 11)])
        d = power[(power["generator"] == g) & (power["size"] == 100)]
        for n in nulls_:
            dd = d[d["null"] == n]
            if dd.empty:
                continue
            y = dd.groupby("effect").apply(lambda t: np.average(t["detected"], weights=t["n_tests"]), include_groups=False)
            col, mk, ls, lab = METHOD[n]
            ax.plot(100 * y.index, 100 * y.values, color=col, ls=ls, marker=mk, ms=4, mfc=col if n in ("N0", "N2", "N4") else "white", label=n)
            ax.annotate(n, (100 * y.index[-1], 100 * y.values[-1]), xytext=(4, 0), textcoords="offset points", va="center", fontsize=SIZES[1], color=col)
            rows += [{"panel": "c", "generator": g, "null": n, "effect_pct": 100 * e, "detected_pct": 100 * v} for e, v in y.items()]
        ax.set_xticks([5, 10, 20, 40])
        ax.set_xlim(3, 46), ax.set_ylim(0, 102)
        ax.set_xlabel("spiked increase in expression (%)")
        ax.set_ylabel("spiked genes detected (%)")
        ax.set_title(f"Power, 100-cell clones: {GENERATOR_LABEL[g]}")
        if j == 0:
            style.letter(ax, "c", dx=-0.22)
    return fig, pd.DataFrame(rows)


# ----------------------------------------------------------------------------- Figure 6: positive control
def fig6_control() -> tuple[plt.Figure, pd.DataFrame]:
    """Shows: for each Perturb-map lesion, the p-value of the stromal score under label permutation and under
    geometry-preserving nulls, and the number of genes called per lesion (E6)."""
    style.apply()
    les = pd.read_csv(RESULTS / "E6" / "tables" / "lesions.tsv", sep="\t")
    les = les.sort_values(["knockout", "section", "lesion"]).reset_index(drop=True)
    fig, axes = plt.subplots(1, 2, figsize=(W2, 0.19 * len(les) + 1.3), gridspec_kw={"wspace": 0.12}, sharey=True)
    y = np.arange(len(les))
    ax = axes[0]
    for n, dx in (("N0", 0), ("N2", 0), ("N4", 0)):
        col, mk, ls, lab = METHOD[n]
        v = -np.log10(les[f"p_score_{n}"].clip(lower=1e-4))
        ax.scatter(v, y, marker=mk, s=18, facecolor=col if n != "N2" else "white", edgecolor=col, lw=0.9, zorder=3, label=lab)
    lo = -np.log10(les[["p_score_N0", "p_score_N2", "p_score_N4"]].clip(lower=1e-4)).min(1)
    hi = -np.log10(les[["p_score_N0", "p_score_N2", "p_score_N4"]].clip(lower=1e-4)).max(1)
    ax.hlines(y, lo, hi, color=GREY, lw=0.6, zorder=1)
    ax.axvline(-np.log10(0.05), color=DARK, lw=0.7, ls=(0, (4, 3)))
    ax.set_yticks(y, [f"{r['lesion']} · {r['section']} · {r['n_spots']} spots" for _, r in les.iterrows()])
    ax.invert_yaxis()
    ax.set_xlabel("−log10 p, stromal score (dashed: p = 0.05)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.2, -0.16), ncol=1, handletextpad=0.2)
    ax.set_title("Collagen and fibroblast score per lesion")
    style.letter(ax, "a", dx=-0.9)
    ax = axes[1]
    for n in ("N0", "N2", "N4"):
        col, mk, ls, lab = METHOD[n]
        ax.scatter(100 * les[f"genes_bh05_{n}"] / les["n_genes_tested"], y, marker=mk, s=18, facecolor=col if n != "N2" else "white", edgecolor=col, lw=0.9, zorder=3)
    ax.hlines(y, 0, 100 * les[["genes_bh05_N0", "genes_bh05_N2", "genes_bh05_N4"]].max(1) / les["n_genes_tested"], color=GREY, lw=0.6, zorder=1)
    ax.set_xlabel("genes passing 5% FDR (% of tested genes)")
    ax.set_title("Genes called per lesion")
    style.letter(ax, "b", dx=-0.06)
    return fig, les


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
    ax.set_title(f"Instrument check: one point per section (n = {inst['section'].nunique()}); grey band 3–7%")
    return fig, inst


FIGURES = [("fig1", "E0", fig1_toy), ("fig2", "E1", fig2_regime), ("fig3", "E3", fig3_naive), ("fig4", "E3", fig4_mechanism),
           ("fig5", "E4", fig5_nulls), ("fig6", "E6", fig6_control), ("figS1", "E3", figS1_instrument)]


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
