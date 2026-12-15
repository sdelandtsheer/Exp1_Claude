"""One look for every figure (protocol section 9): open frame, three text sizes, the same colour and marker
for the same method everywhere. Naive tests are orange, geometry-preserving nulls blue."""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ORANGE, BLUE, TEAL, PURPLE, GREY, DARK = "#D95F02", "#1F78B4", "#01665E", "#7B3294", "#6B6B6B", "#252525"

# method -> (colour, marker, line style, label)
METHOD = {
    "T1": (ORANGE, "o", "-", "Wilcoxon (T1)"),
    "T2": (ORANGE, "s", "-", "label permutation (T2)"),
    "N0": (ORANGE, "s", "-", "label permutation (N0)"),
    "T3": (ORANGE, "^", "--", "clone score, scrambled labels (T3)"),
    "T4": (ORANGE, "v", "--", "clone-graph Moran's I (T4)"),
    "T5": (GREY, "D", "-", "clone as unit (T5)"),
    "T6": (PURPLE, "P", "-", "spatial regression (T6)"),
    "T6cov": (PURPLE, "X", "--", "spatial regression + neighbour covariate"),
    "N1": (BLUE, "o", ":", "growth-model clones (N1)"),
    "N2": (BLUE, "s", "-", "own shape, moved and rotated (N2)"),
    "N3": (BLUE, "^", "--", "own shape, moved (N3)"),
    "N4": (TEAL, "v", "-", "matched local controls (N4)"),
}
PLATFORM_MARKER = {"Xenium": "o", "Visium": "s", "bead array": "^"}
CLASS_LABEL = {"foreign": "foreign genes", "foreign_score": "foreign scores", "intrinsic_high": "intrinsic, high Moran's I",
               "intrinsic_low": "intrinsic, low Moran's I", "all": "all genes"}
GENERATOR_LABEL = {"scattered": "scattered", "fpp": "compact (growth model)", "fpp_d25": "compact, 25% dispersed", "fpp_d50": "compact, 50% dispersed",
                   "transplant_D6": "real lesion shapes", "transplant_D1": "in-vitro cluster shapes"}
SIZES = (8, 7, 7)                                               # title/axis, legend/annotation, ticks (points)


def apply() -> None:
    base, small, tick = SIZES
    plt.rcParams.update({
        "font.size": base, "axes.titlesize": base, "axes.labelsize": base, "legend.fontsize": small,
        "xtick.labelsize": tick, "ytick.labelsize": tick, "axes.titleweight": "regular", "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
        "xtick.direction": "out", "ytick.direction": "out", "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "legend.frameon": False, "legend.handlelength": 1.6,
        "lines.linewidth": 1.1, "lines.markersize": 4, "figure.dpi": 100, "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42, "axes.grid": False, "font.family": "DejaVu Sans",
    })


def letter(ax, s: str, dx: float = -0.16, dy: float = 1.04) -> None:
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=SIZES[0] + 1, fontweight="bold", va="bottom", ha="left")


def nominal(ax, alpha: float = 5.0, axis: str = "y", label: bool = False) -> None:
    """Dashed line at the nominal rate (in percent)."""
    (ax.axhline if axis == "y" else ax.axvline)(alpha, color=DARK, lw=0.7, ls=(0, (4, 3)), zorder=0.5)
    if label:
        ax.annotate("nominal 5%", (1.0, alpha), xycoords=("axes fraction", "data"), xytext=(-2, 2), textcoords="offset points",
                    ha="right", va="bottom", fontsize=SIZES[1], color=GREY)
