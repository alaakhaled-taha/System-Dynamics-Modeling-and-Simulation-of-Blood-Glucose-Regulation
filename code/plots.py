"""Shared figure style. One font size, one fixed color per entity, PNG at 300 dpi.

Colors are the validated categorical palette (light mode) in fixed slot order;
text stays in neutral inks and series are also direct-labeled, so identity never
relies on color alone.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

FIG_DIR = Path(__file__).resolve().parent.parent / "figures"

# Categorical slots (fixed order, never cycled)
SLOT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
# Ordinal blue ramp, dark -> light (no lighter than step 250 on a white surface)
BLUE_RAMP = ["#0e3d7e", "#1b64be", "#338ced", "#84b9f3"]

TEXT = "#191919"
TEXT_2 = "#666666"
GRID = "#e6e6e6"
REF = "#191919"       # reference solution / basal line
NEUTRAL = "#9c9c9c"   # context series (e.g. healthy curve shown for comparison)

# One fixed color per scenario across every figure
SCENARIO_COLOR = {
    "healthy": SLOT[0],
    "type2": SLOT[1],
    "t1_none": SLOT[2],
    "t1_basal": SLOT[3],
    "t1_bolus": SLOT[4],
}
METHOD_COLOR = {"rk2": SLOT[0], "euler": SLOT[1], "ref": REF}
LEVEL_COLOR = {"L3": SLOT[0], "L2": SLOT[1], "L1": SLOT[2]}

FONT = 9
LW = 1.6

plt.rcParams.update({
    "font.size": FONT,
    "axes.titlesize": FONT + 1,
    "axes.labelsize": FONT,
    "xtick.labelsize": FONT - 1,
    "ytick.labelsize": FONT - 1,
    "legend.fontsize": FONT - 1,
    "axes.edgecolor": TEXT_2,
    "axes.labelcolor": TEXT,
    "xtick.color": TEXT_2,
    "ytick.color": TEXT_2,
    "text.color": TEXT,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
    "lines.linewidth": LW,
    "legend.frameon": False,
    "figure.dpi": 100,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})


def figure(nrows=1, ncols=1, width=7.0, height=None, **kw):
    height = height if height is not None else 2.4 * nrows
    fig, axes = plt.subplots(nrows, ncols, figsize=(width, height), squeeze=False, **kw)
    return fig, axes


def basal_line(ax, value, label=None):
    ax.axhline(value, color=NEUTRAL, lw=0.8, ls=":", zorder=0)
    if label:
        ax.annotate(label, (1.0, value), xycoords=("axes fraction", "data"),
                    xytext=(2, 0), textcoords="offset points", va="center",
                    fontsize=FONT - 2, color=TEXT_2)


def end_label(ax, x, y, text, dy=0.0):
    """Direct label at the right end of a line, in a neutral text ink."""
    ax.annotate(text, (x[-1], y[-1]), xytext=(4, dy), textcoords="offset points",
                va="center", fontsize=FONT - 1, color=TEXT, annotation_clip=False)


def save(fig, name):
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    path = FIG_DIR / f"{name}.png"
    fig.savefig(path)
    plt.close(fig)
    return path
