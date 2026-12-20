"""Causal loop diagram (CLD) and stock-and-flow diagram, drawn with matplotlib.

    python diagrams.py   ->  figures/fig_cld.png, figures/fig_stock_flow.png
"""
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch, Rectangle

import plots as P

POS_COLOR = P.SLOT[0]   # + links
NEG_COLOR = P.SLOT[7]   # - links


# ---------------------------------------------------------------------------
# Causal loop diagram
# ---------------------------------------------------------------------------
class _Node:
    def __init__(self, x, y, w, h):
        self.x, self.y, self.w, self.h = x, y, w, h

    def edge(self, toward, gap=0.12):
        """Point where the ray from the centre toward `toward` leaves the box (plus a gap)."""
        dx, dy = toward[0] - self.x, toward[1] - self.y
        sx = (self.w / 2 + gap) / abs(dx) if dx else float("inf")
        sy = (self.h / 2 + gap) / abs(dy) if dy else float("inf")
        s = min(sx, sy)
        return (self.x + dx * s, self.y + dy * s)


def _var(ax, x, y, text, w, h=0.75, bold=False):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.15",
                                fc="white", ec=P.NEUTRAL, lw=0.7, zorder=3))
    ax.text(x, y, text, ha="center", va="center", fontsize=7, color=P.TEXT, zorder=4,
            fontweight="bold" if bold else "normal")
    return _Node(x, y, w, h)


def _link(ax, A, B, sign, rad=0.0, at=0.78, side=1, dist=0.32):
    """Causal link A -> B with its polarity sign placed near the head, on one side."""
    color = POS_COLOR if sign == "+" else NEG_COLOR
    # aim the end points along the chord, nudged sideways for curved links
    pa, pb = A.edge((B.x, B.y)), B.edge((A.x, A.y))
    ax.add_patch(FancyArrowPatch(pa, pb, connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>",
                                 mutation_scale=8, lw=1.1, color=color, shrinkA=0, shrinkB=0,
                                 zorder=2))
    dx, dy = pb[0] - pa[0], pb[1] - pa[1]
    L = (dx * dx + dy * dy) ** 0.5
    nx, ny = -dy / L, dx / L                       # left normal of the chord
    bulge = -rad * L * 2 * at * (1 - at)           # arc3 offset of the curve at `at`
    x = pa[0] + dx * at + nx * (bulge + side * dist)
    y = pa[1] + dy * at + ny * (bulge + side * dist)
    ax.text(x, y, sign, ha="center", va="center", fontsize=9, fontweight="bold", color=color,
            zorder=5)


def _loop(ax, xy, text):
    ax.text(*xy, text, ha="center", va="center", fontsize=6.5, color=P.TEXT_2, style="italic")


def cld():
    fig, ax = plt.subplots(figsize=(3.5, 3.0))
    ax.set_xlim(0, 11.0)
    ax.set_ylim(-0.3, 9.2)
    ax.set_aspect("equal")
    ax.axis("off")
    G = _var(ax, 5.3, 6.0, "Plasma glucose G", 3.3, bold=True)
    S = _var(ax, 9.3, 6.0, "Insulin\nsecretion", 2.2, 1.0)
    I = _var(ax, 9.3, 2.8, "Plasma insulin I", 3.1, bold=True)
    X = _var(ax, 5.3, 2.8, "Insulin action X", 3.1, bold=True)
    Ud = _var(ax, 1.3, 4.4, "Insulin-\ndependent\nuptake", 2.4, 1.3)
    Ui = _var(ax, 1.3, 8.4, "Insulin-\nindependent\nuptake", 2.4, 1.3)
    Meal = _var(ax, 7.3, 8.5, "Meal (gut)", 2.4)
    Cl = _var(ax, 9.3, 0.3, "Insulin\nclearance", 2.2, 1.0)
    Inj = _var(ax, 5.3, 0.3, "SC injection", 2.6)

    _link(ax, G, S, "+", side=1)
    _link(ax, S, I, "+", side=-1)
    _link(ax, I, X, "+", side=1)
    _link(ax, X, Ud, "+", side=-1)
    _link(ax, Ud, G, "\u2212", at=0.6, side=-1)
    _link(ax, G, Ui, "+", rad=0.35, side=1, dist=0.38)
    _link(ax, Ui, G, "\u2212", rad=0.35, side=1, dist=0.38)
    _link(ax, I, Cl, "+", rad=0.4, at=0.6, side=-1, dist=0.3)
    _link(ax, Cl, I, "\u2212", rad=0.4, at=0.6, side=-1, dist=0.3)
    _link(ax, Meal, G, "+", side=-1)
    _link(ax, Inj, X, "+", side=1)

    _loop(ax, (7.3, 4.4), "B1\nmain loop\n(delayed)")
    _loop(ax, (2.2, 6.55), "B2")
    _loop(ax, (10.75, 1.55), "B3")
    fig.tight_layout(pad=0.05)
    return P.save(fig, "fig_cld")


# ---------------------------------------------------------------------------
# Stock-and-flow diagram
# ---------------------------------------------------------------------------
STOCK_W, STOCK_H = 1.6, 0.9


def _stock(ax, xy, text):
    x, y = xy
    ax.add_patch(Rectangle((x - STOCK_W / 2, y - STOCK_H / 2), STOCK_W, STOCK_H,
                           fc="#eef5fd", ec=P.SLOT[0], lw=1.2, zorder=3))
    ax.text(x, y, text, ha="center", va="center", fontsize=8, fontweight="bold",
            color=P.TEXT, zorder=4)


def _cloud(ax, xy):
    ax.add_patch(Ellipse(xy, 0.75, 0.5, fc="white", ec=P.NEUTRAL, lw=0.8, ls="--", zorder=3))


def _edge(xy, toward):
    """Point on the border of a stock (or cloud) at xy facing `toward`."""
    x, y = xy
    tx, ty = toward
    if abs(tx - x) >= abs(ty - y):
        return (x + (STOCK_W / 2) * (1 if tx > x else -1), y)
    return (x, y + (STOCK_H / 2) * (1 if ty > y else -1))


def _flow(ax, a, b, label, label_side="above", a_cloud=False, b_cloud=False, lx=0, ly=0):
    """Thick flow pipe from a to b with a valve and a rate label."""
    pa = (a[0] + (0.38 if b[0] > a[0] else -0.38 if b[0] < a[0] else 0),
          a[1] + (0.25 if b[1] > a[1] else -0.25 if b[1] < a[1] else 0)) if a_cloud else _edge(a, b)
    pb = (b[0] - (0.38 if b[0] > a[0] else -0.38 if b[0] < a[0] else 0),
          b[1] - (0.25 if b[1] > a[1] else -0.25 if b[1] < a[1] else 0)) if b_cloud else _edge(b, a)
    ax.add_patch(FancyArrowPatch(pa, pb, arrowstyle="-|>", mutation_scale=11, lw=2.4,
                                 color=P.TEXT_2, shrinkA=0, shrinkB=0, zorder=2))
    mx, my = (pa[0] + pb[0]) / 2, (pa[1] + pb[1]) / 2
    ax.add_patch(plt.Circle((mx, my), 0.14, fc="white", ec=P.TEXT_2, lw=1.0, zorder=4))
    horiz = abs(pb[0] - pa[0]) >= abs(pb[1] - pa[1])
    if horiz:
        dy = 0.6 if label_side == "above" else -0.6
        ax.text(mx + lx, my + dy + ly, label, ha="center", va="bottom" if dy > 0 else "top",
                fontsize=6.8, color=P.TEXT)
    else:
        dx = 0.25 if label_side == "right" else -0.25
        ax.text(mx + dx + lx, my + ly, label, ha="left" if dx > 0 else "right", va="center",
                fontsize=6.8, color=P.TEXT)
    return (mx, my)


def _info(ax, a, b, rad=0.3):
    ax.add_patch(FancyArrowPatch(a, b, connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>",
                                 mutation_scale=7, lw=0.8, ls=(0, (3, 2)), color=P.SLOT[1],
                                 shrinkA=4, shrinkB=6, zorder=1))


def stock_flow():
    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    ax.set_xlim(-0.2, 21.2)
    ax.set_ylim(-1.0, 9.0)
    ax.axis("off")

    # Level boxes (L3 is the whole diagram)
    ax.add_patch(FancyBboxPatch((9.4, 1.9), 11.6, 6.8, boxstyle="round,pad=0.05",
                                fc="#f7f7f7", ec=P.NEUTRAL, lw=0.8, ls="--", zorder=0))
    ax.text(20.85, 8.4, "L2 (base, 3 stocks)", ha="right", va="center", fontsize=7,
            color=P.TEXT_2, style="italic")
    ax.add_patch(FancyBboxPatch((9.75, 5.25), 2.1, 1.5, boxstyle="round,pad=0.05",
                                fc="none", ec=P.SLOT[2], lw=1.0, ls="--", zorder=1))
    ax.text(10.8, 5.05, "L1: X frozen at X\u0304", ha="center", va="top", fontsize=6.5,
            color=P.TEXT_2, style="italic")
    ax.text(0.0, 8.6, "L3 (refined, 7 stocks) = L2 + gut stages + SC insulin", ha="left",
            va="center", fontsize=7, color=P.TEXT_2, style="italic")

    GA1, GA2, G = (3.7, 6.0), (7.3, 6.0), (10.8, 6.0)
    X, I = (14.2, 3.7), (18.6, 3.7)
    Isi, Ipi = (3.4, 1.2), (8.3, 1.2)

    for xy, t in ((GA1, "GA1"), (GA2, "GA2"), (G, "G"), (X, "X"), (I, "I"),
                  (Isi, "I_si"), (Ipi, "I_pi")):
        _stock(ax, xy, t)

    # Gut chain -> glucose
    c = (0.5, 6.0); _cloud(ax, c)
    _flow(ax, c, GA1, "Cab\u00b7D_meal / Vg", a_cloud=True, lx=-0.3)
    _flow(ax, GA1, GA2, "GA1 / \u03c1m")
    _flow(ax, GA2, G, "Ra = GA2 / \u03c1m", lx=-0.45)
    c = (10.8, 7.9); _cloud(ax, c)
    _flow(ax, c, G, "EGP = p1\u00b7Gb", a_cloud=True, label_side="right")
    c = (14.6, 6.0); _cloud(ax, c)
    v_up = _flow(ax, G, c, "(p1 + X)\u00b7G", b_cloud=True)

    # Insulin action
    c = (11.0, 3.7); _cloud(ax, c)
    v_x = _flow(ax, c, X, "p3\u00b7(I + I_pi \u2212 Ib)", a_cloud=True, lx=-0.5)
    c = (14.2, 2.4); _cloud(ax, c)
    _flow(ax, X, c, "p2\u00b7X", b_cloud=True, label_side="left")

    # Endogenous insulin
    c = (18.6, 5.9); _cloud(ax, c)
    v_sec = _flow(ax, c, I, "\u03c6\u00b7[n\u00b7Ib + \u03b3\u00b7(G \u2212 h)\u207a]",
                  a_cloud=True, label_side="left")
    c = (18.6, 2.4); _cloud(ax, c)
    _flow(ax, I, c, "n\u00b7I", b_cloud=True, label_side="right")

    # Subcutaneous insulin
    c = (0.4, 1.2); _cloud(ax, c)
    _flow(ax, c, Isi, "I_in / (Icl\u00b7\u03c11)", a_cloud=True, label_side="below", lx=-0.2)
    c = (3.4, -0.45); _cloud(ax, c)
    _flow(ax, Isi, c, "I_si / \u03c11", b_cloud=True, label_side="right")
    c = (5.7, 1.2); _cloud(ax, c)
    v_pi = _flow(ax, c, Ipi, "I_si / \u03c12", a_cloud=True, label_side="below")
    c = (11.3, 1.2); _cloud(ax, c)
    _flow(ax, Ipi, c, "I_pi / \u03c12", b_cloud=True, label_side="below")

    # Information links (dashed)
    _info(ax, (G[0] + 0.8, G[1] + 0.25), v_sec, rad=-0.25)
    _info(ax, (I[0] - 0.8, I[1] - 0.3), v_x, rad=-0.3)
    _info(ax, (Ipi[0] + 0.8, Ipi[1] + 0.3), v_x, rad=-0.15)
    _info(ax, (X[0], X[1] + 0.45), v_up, rad=0.0)
    _info(ax, (Isi[0] + 0.8, Isi[1] + 0.3), v_pi, rad=-0.5)

    # Legend
    lx, ly = 15.6, -0.6
    ax.add_patch(FancyArrowPatch((lx, ly), (lx + 0.9, ly), arrowstyle="-|>", mutation_scale=9,
                                 lw=2.2, color=P.TEXT_2))
    ax.text(lx + 1.05, ly, "flow (rate)", va="center", fontsize=6.8)
    ax.add_patch(FancyArrowPatch((lx + 3.0, ly), (lx + 3.9, ly), arrowstyle="-|>",
                                 mutation_scale=7, lw=0.8, ls=(0, (3, 2)), color=P.SLOT[1]))
    ax.text(lx + 4.05, ly, "information link", va="center", fontsize=6.8)
    fig.tight_layout(pad=0.1)
    return P.save(fig, "fig_stock_flow")


if __name__ == "__main__":
    print(cld())
    print(stock_flow())
