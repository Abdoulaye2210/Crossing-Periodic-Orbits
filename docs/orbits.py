"""Draws docs/orbits.png, the picture at the head of the README: six proved periodic orbits of Chua's circuit
in the double scroll regime, from the Chebyshev coefficients in results/, over a simulated trajectory.

    python3 docs/orbits.py
"""

import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from numpy.polynomial import chebyshev
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
COLOR = {1: "#56B4E9", 2: "#F28C6A", 3: "#7CC47F"}     # regions u1 < -1, |u1| < 1, u1 > 1
PALE, DASH = "#DADFE2", (0, (5, 2.6))
INK, DARK = "#3A3F44", "#667077"                        # letters; reference lines and marks
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
    "font.size": 12, "axes.labelsize": 13, "axes.titlesize": 12.5, "legend.fontsize": 11.5, "xtick.labelsize": 10.5, "ytick.labelsize": 10.5,
    "axes.linewidth": 0.7, "axes.edgecolor": "#8A9095", "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": "#8A9095", "ytick.color": "#8A9095", "xtick.labelcolor": INK, "ytick.labelcolor": INK, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "axes.grid": True, "grid.color": "#E9ECEE", "grid.linewidth": 0.7, "axes.axisbelow": True, "lines.solid_capstyle": "round", "legend.frameon": False})


def panel(fig, left, bottom, width, height):
    """Axes at a place given in inches."""
    w, h = fig.get_size_inches()
    return fig.add_axes([left / w, bottom / h, width / w, height / h])


def legend(fig, handles, y, **options):
    """Legend below the axes; y is its upper side in inches."""
    w, h = fig.get_size_inches()
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.515, y / h), ncols=len(handles), borderaxespad=0, borderpad=0.5, **options)


def direction(ax, x, y, at, color, size=12):
    """Arrow head on the path (x, y), at the point closest to `at`."""
    d = ax.transData.transform(np.column_stack([x, y])) - ax.transData.transform(at)
    i = int(np.clip(np.hypot(*d.T).argmin(), 1, len(x) - 3)); j = min(i + max(2, len(x) // 150), len(x) - 1)
    ax.annotate("", (x[j], y[j]), xytext=(x[i], y[i]), zorder=8, arrowprops=dict(arrowstyle="-|>,head_length=0.72,head_width=0.34", mutation_scale=size, color=color, lw=0, shrinkA=0, shrinkB=0))


def orbit(name, points=500):
    """Arcs of a proved orbit, each with the number of its region, and the period."""
    data = json.loads((ROOT / "results" / f"{name}.json").read_text())
    x = np.array([float.fromhex(v) for v in data["xbar_hex"]])
    pieces, m = sum(s["S"] for s in data["segs"]), data["m"]
    c = x[3 * len(data["segs"]):].reshape(pieces, 3, m).copy(); c[:, :, 1:] *= 2
    scale, t, arcs, k = [float(Fraction(s)) for s in data["scale"]], np.linspace(-1, 1, points), [], 0
    for s in data["segs"]:
        arcs.append((s["region"], np.hstack([[scale[i] * chebyshev.chebval(t, c[p, i]) for i in range(3)] for p in range(k, k + s["S"])]))); k += s["S"]
    return arcs, data["period"]


def trajectory():
    """A trajectory on the double scroll, after 300 time units."""
    def field(t, u, a=9.0, b=100 / 7, m0=-8 / 7, m1=-5 / 7):
        h = m1 * u[0] + 0.5 * (m0 - m1) * (abs(u[0] + 1) - abs(u[0] - 1))
        return [a * (u[1] - u[0] - h), u[0] - u[1] + u[2], -b * u[1]]
    options = dict(method="DOP853", rtol=1e-9, atol=1e-9)
    start = solve_ivp(field, (0, 300), [0.1, 0.0, 0.1], max_step=0.05, **options).y[:, -1]
    return solve_ivp(field, (0, 700), start, max_step=0.03, **options).y


ORBITS = {"D0": ((-2.6, -0.4), (0, -0.8), (2.6, 0.3)), "D1": (None, (0.1, 0.0), (2.2, 0.1)), "D3": (None, (0.0, -0.1), (2.2, 0.15)), "D5": ((-2.25, -0.2), (0, -0.2), (2.2, 0.15)),
          "D9": ((-2.25, -0.2), (0.15, 0.12), (2.2, 0.15)), "D16": ((-2.25, -0.2), (-0.2, 0.3), (2.2, 0.15))}     # places of the arrow heads

fig = plt.figure(figsize=(7.0, 8.75))
scroll = trajectory()
for n, (label, places) in enumerate(ORBITS.items()):
    row, column = divmod(n, 2)
    ax = panel(fig, 0.68 + 3.38 * column, 6.25 - 2.55 * row, 2.82, 2.08)
    ax.plot(scroll[0], scroll[1], color=PALE, lw=0.35, zorder=1, rasterized=True)
    for s in (-1, 1):
        ax.axvline(s, color=DARK, lw=1.0, ls=DASH, zorder=2)
    arcs, period = orbit(label)
    for r, q in arcs:
        ax.plot(q[0], q[1], color=COLOR[r], lw=1.9, zorder=3)
    ax.set(xlim=(-3.2, 3.2), ylim=(-1.1, 1.1) if label == "D0" else (-0.52, 0.52), xticks=range(-3, 4), yticks=[-1, 0, 1] if label == "D0" else [-0.4, -0.2, 0, 0.2, 0.4])
    for r, at in zip((1, 2, 3), places):
        if at:
            q = min((q for k, q in arcs if k == r), key=lambda q: np.hypot(q[0] - at[0], 3 * (q[1] - at[1])).min()); direction(ax, q[0], q[1], at, COLOR[r])
    ax.set_title(f"({'abcdef'[n]}) $\\mathrm{{D}}_{{{label[1:]}}}$, period {period:.3f}", loc="left", fontsize=12)
    ax.set_xlabel("$u_1$" if row == 2 else ""); ax.set_ylabel("$u_2$" if column == 0 else "", labelpad=1)
line = lambda color, label, width=2.2, style="-": Line2D([], [], color=color, lw=width, ls=style, label=label)
legend(fig, [line(COLOR[1], "$u_1<-1$"), line(COLOR[2], "$|u_1|<1$"), line(COLOR[3], "$u_1>1$"), line(DARK, r"planes $u_1=\pm1$", 1.0, DASH), line(PALE, "attractor", 3)], 0.5, columnspacing=1.0, handlelength=1.9)
fig.savefig(ROOT / "docs" / "orbits.png", dpi=240)
