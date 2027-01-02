"""Common style of the figures of both papers: simple plots on a white background, with thin axes and Computer Modern letters, as in the text.

Lines are plain, points are small dots, numbers that belong to integers are dots or bars, and densities are histograms.  The colours have a medium
strength, and a trajectory in the background is one thin gray line.  Short texts with thin arrows name the curves and points on the panels.  The
legend stands in a frame below the panels; it contains every kind of line, point and area of the figure and covers nothing.
The figures are drawn in the size in which the papers print them."""
import logging
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.patheffects import Stroke
from matplotlib.text import Annotation
from matplotlib.transforms import IdentityTransform
for m in ("fontTools", "matplotlib.font_manager"):                  # no messages about the dates and the weights in the font files
    logging.getLogger(m).setLevel(logging.ERROR)

for f in ("cmunrm.ttf", "cmunti.ttf", "cmunbx.ttf"):                # CMU Serif (package fonts-cmu); without it matplotlib takes its own cmr10
    p = os.path.join("/usr/share/fonts/truetype/cmu", f)
    if os.path.exists(p):
        font_manager.fontManager.addfont(p)

TEXT, FRAME, ARROW = "#262626", "#555555", "#4A4A4A"                # letters; frames and ticks; arrows of the texts
matplotlib.rcParams.update({
    "font.family": "serif", "font.serif": ["CMU Serif", "cmr10", "DejaVu Serif"], "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
    "font.size": 9.0, "axes.labelsize": 9.8, "xtick.labelsize": 8.4, "ytick.labelsize": 8.4, "legend.fontsize": 8.8, "axes.titlesize": 9.4,
    "axes.linewidth": 0.6, "lines.linewidth": 1.1, "lines.solid_joinstyle": "round", "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "xtick.major.size": 3.0, "ytick.major.size": 3.0, "xtick.major.width": 0.55, "ytick.major.width": 0.55, "xtick.major.pad": 3.0, "ytick.major.pad": 3.0, "axes.labelpad": 2.5,
    "axes.edgecolor": FRAME, "xtick.color": FRAME, "ytick.color": FRAME, "xtick.labelcolor": TEXT, "ytick.labelcolor": TEXT, "text.color": TEXT, "axes.labelcolor": TEXT, "savefig.dpi": 600, "pdf.fonttype": 42, "ps.fonttype": 42,
})

BLUE, RED, GREEN, ORANGE, PURPLE = "#2F7EC0", "#D24B40", "#3A9A5B", "#E58A33", "#8A60B4"     # medium colours
INK = "#3C3C3C"                      # marked points
GRAY = "#8C8C8C"                     # lines of reference
TRAJ = "#AFAFAF"                     # trajectories in the background
FILL = "#E3E3E3"                     # gray areas
DASH = (0, (4.2, 2.4))
DOT = (0, (1.1, 1.6))
LINE = dict(color=GRAY, lw=0.8, ls=DASH)                            # switching lines, thresholds, reference values
HEAD = "-|>,head_length=0.55,head_width=0.24"                       # head of an arrow on a curve: direction of the motion
LEAD = "-|>,head_length=0.42,head_width=0.15"                       # head of the arrow that belongs to a text


def tint(colour, part):
    """the colour mixed with white; part = 1 gives the colour itself"""
    c = np.array(matplotlib.colors.to_rgb(colour)); return matplotlib.colors.to_hex(1 - part * (1 - c))


def panel(ax, label):
    """the name of a panel, above its axes on the left"""
    ax.set_title(label, loc="left", pad=3.5)


def tag(ax, x, y, text, size=9.2, ha="center", va="center", **kw):
    """words at the point (x, y)"""
    return ax.text(x, y, text, ha=ha, va=va, fontsize=size, zorder=20, **kw)


class Lead(Annotation):
    """a further arrow of a text: drawn from the edge of its words, without repeating the words"""
    def draw(self, renderer):
        self.update_positions(renderer); self.arrow_patch.draw(renderer)


def half_width(ax, name):
    """half of the width of the lines, or the radius of the dots, with this name, in points: there the arrow of a text ends"""
    for l in ax.lines:
        if l.get_gid() == name: return l.get_linewidth() / 2 if l.get_linestyle() != "None" else (l.get_markersize() + l.get_markeredgewidth()) / 2
    for p in ax.patches:
        if p.get_gid() == name: return p.get_linewidth() / 2
    return 0.0


def label(ax, text, name, tip, at, size=8.8, ha="center", va="center", halo=2.2):
    """a text at the point `at` with an arrow that ends at the point `tip` of the curve or dot with the gid `name`, so that it touches its edge; tip may
    be a list of points, for one text with several arrows.  audit_figures.py checks where the arrows end"""
    kw = dict(ha=ha, va=va, fontsize=size, linespacing=1.12); tips = tip if np.ndim(tip) > 1 else [tip]
    ax.text(*at, text, color="#FFFFFF", zorder=19.8, path_effects=[Stroke(linewidth=halo, foreground="#FFFFFF")], gid="halo", **kw)          # a white edge keeps the letters readable over a trajectory
    for i, t in enumerate(tips):
        style = dict(arrowstyle=LEAD, mutation_scale=9.5, lw=0.6, color=ARROW, shrinkA=1.0, shrinkB=max(half_width(ax, name) - 0.1, 0.0))
        a = (Annotation if i == 0 else Lead)(text, xy=t, xytext=at, xycoords="data", textcoords="data", arrowprops=style, zorder=20, color=TEXT, gid="label:" + name, **kw)
        a.set_transform(IdentityTransform()); ax.add_artist(a); a.set_clip_path(None)


def near(ax, x, y, p):
    """the point of the curve (x, y) that is nearest to p on the panel"""
    T = ax.transData.transform; i = int(np.argmin(np.hypot(*(T(np.column_stack([x, y])) - T(p)).T))); return float(x[i]), float(y[i])


def dots(ax, x, y, color, name, ms=1.6, z=3, **kw):
    """one dot for each point"""
    return ax.plot(x, y, ls="none", marker="o", ms=ms, mfc=color, mec=color, mew=0, zorder=z, gid=name, **kw)


def dot(ax, x, y, name, color=INK, ms=3.4, z=9, open_=False):
    """one marked point: a full dot, or a circle"""
    ax.plot([x], [y], ls="none", marker="o", ms=ms, mfc="#FFFFFF" if open_ else color, mec=color, mew=1.0 if open_ else 0, zorder=z, gid=name)


def bars(ax, x, y, color, name, width=0.56):
    """one bar for each integer"""
    for p in ax.bar(x, y, width=width, facecolor=tint(color, 0.62), edgecolor=color, lw=0.6, zorder=3): p.set_gid(name)
    ax.tick_params(axis="x", length=0)


def across(ax, x, y, i, name, length=7.0, lw=1.1, color=INK, z=9):
    """a short bar across the curve (x, y) at its point number i; call it after the size and the limits of the axes are fixed"""
    P = ax.transData.transform(np.column_stack([x[i - 3:i + 4], y[i - 3:i + 4]])); d = P[-1] - P[0]
    ax.plot([x[i]], [y[i]], ls="none", marker=(2, 2, float(np.degrees(np.arctan2(d[1], d[0])))), ms=length, mew=lw, color=color, zorder=z, gid=name)


def arrow(ax, x, y, f, color=BLUE, size=10, z=8):
    """arrowhead on a curve at the fraction f of its length on the paper; call it after the limits of the axes are fixed"""
    P = ax.transData.transform(np.column_stack([x, y])); L = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(P, axis=0).T))])
    i = int(np.clip(np.searchsorted(L, f * L[-1]), 3, len(L) - 4)); inv = ax.transData.inverted().transform; d = P[i + 2] - P[i - 2]; d = d / np.hypot(*d) * 0.275 * size * ax.figure.dpi / 72
    ax.annotate("", xy=inv(P[i] + d), xytext=inv(P[i] - d), zorder=z, arrowprops=dict(arrowstyle=HEAD, color=color, lw=0, mutation_scale=size, shrinkA=0, shrinkB=0))


# ---------------------------------------------------------------- legends
def line(color, label, lw=1.1, ls="-", **kw):
    return Line2D([], [], color=color, lw=lw, ls=ls, label=label, **kw)


def ref(label):
    """the dashed line of reference"""
    return Line2D([], [], label=label, **LINE)


def mark(color, label, ms=3.6, marker="o", mew=0, open_=False):
    return Line2D([], [], ls="none", marker=marker, ms=ms, mfc="#FFFFFF" if open_ else color, mec=color, mew=1.0 if open_ else mew, label=label)


def box(face, edge, label, lw=0.6):
    return Patch(facecolor=face, edgecolor=edge, lw=lw, label=label)


def bar(color, label): return box(tint(color, 0.62), color, label)


STYLE = dict(frameon=True, fancybox=False, edgecolor="#B5B5B5", framealpha=1.0, borderaxespad=0.0, borderpad=0.45, columnspacing=1.7, handlelength=2.0, handletextpad=0.55, labelspacing=0.40)


def by_rows(items, ncol):
    """the order in which matplotlib must get the entries, so that they are read row by row"""
    return [items[i] for c in range(ncol) for i in range(c, len(items), ncol)]


def legend(fig, items, ncol=None, pad=0.3, w_pad=1.0, h_pad=0.7, gap=0.07, foot=0.02, **kw):
    """one legend for all the panels, centred below them; the panels are fitted into the rest of the figure"""
    ncol = ncol or len(items); H = fig.get_figheight(); leg = fig.legend(handles=by_rows(items, ncol), ncol=ncol, loc="lower center", bbox_to_anchor=(0.5, foot / H), **dict(STYLE, **kw)); leg.get_frame().set_linewidth(0.5)
    fig.canvas.draw(); b = leg.get_window_extent(); h = b.height / fig.dpi
    if b.width > fig.bbox.width: print("   LEGEND TOO WIDE by %.2f inches" % ((b.width - fig.bbox.width) / fig.dpi))
    fig.tight_layout(pad=pad, w_pad=w_pad, h_pad=h_pad, rect=(0, (foot + h + gap) / H, 1, 1)); return leg
