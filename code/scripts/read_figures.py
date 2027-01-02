"""Reading a finished drawing, for audit_figures.py (the same file for both papers).

Every object of a drawing has a name (its gid).  The functions give the points and the style of the objects with a name, and check three things that
do not depend on the mathematics: the legend stands outside the panels, names every object of the panels and shows it in its colour, line style and
symbol; the arrow of every text ends at the object that the text names, and not at another one; and the arrowheads on the curves have the direction
of the motion."""
import numpy as np
from matplotlib.colors import to_hex
from matplotlib.patches import Rectangle
from matplotlib.path import Path
CHECKED = [0, 0]                                                  # number of checks, number of wrong ones


def expect(what, ok, info=""):
    CHECKED[0] += 1; CHECKED[1] += not ok; print("  %s %s%s" % ("ok   " if ok else "WRONG", what, (": " + info) if info else ""), flush=True)


class Curve:
    """a curve or a set of symbols: its name, its points and its style"""
    def __init__(s, l):
        s.name, s.x, s.y = l.get_gid(), np.asarray(l.get_xdata(), float), np.asarray(l.get_ydata(), float); s.P = np.column_stack([s.x, s.y]); s.marker = l.get_marker() if l.get_marker() not in ("None", None, "") else ""; s.ls = l.get_linestyle(); s.lw = l.get_linewidth(); s.ms = l.get_markersize()
        s.dash = tuple(l._unscaled_dash_pattern[1] or ()); s.color = to_hex(l.get_color()) if s.ls != "None" else to_hex(l.get_markeredgecolor()); s.face = to_hex(l.get_markerfacecolor())


def curves(ax, *names): return [c for c in map(Curve, ax.lines) if not names or c.name in names]


def one(ax, name):
    """the only curve with this name"""
    c = curves(ax, name)
    if len(c) != 1: raise ValueError("%d curves with the name %s" % (len(c), name))
    return c[0]


def points(ax, *names): return np.vstack([c.P for c in curves(ax, *names)])
def heading(ax): return ax.get_title(loc="left")
def areas(ax, name): return [c for c in ax.collections if c.get_gid() == name]
def bounds(p): return p.get_x(), p.get_x() + p.get_width(), p.get_y(), p.get_y() + p.get_height()
def boxes(ax, *names): return [p for p in ax.patches if isinstance(p, Rectangle) and p.get_gid() in names]
def extent(ax): return np.array([ax.get_xlim()[1] - ax.get_xlim()[0], ax.get_ylim()[1] - ax.get_ylim()[0]])
def at(x, y, eps=1e-6): return lambda a, b: abs(a - x) < eps * max(1, abs(x)) and abs(b - y) < eps * max(1, abs(y))


# ------------------------------------------------------------------------------------------------ legends
def key(fig):
    """the legend: text -> curve or patch"""
    return {t.get_text(): (Curve(h) if hasattr(h, "get_xdata") else h) for g in fig.legends for t, h in zip(g.get_texts(), g.legend_handles)}


def skin(p):
    """colours of the inside and of the edge of a box, a bar or a histogram; None for an empty inside"""
    return to_hex(p.get_facecolor()) if p.get_fill() and p.get_facecolor()[3] > 0 else None, to_hex(p.get_edgecolor())


def colours(ax, name):
    """the colours of the curves, symbols and edges with a name"""
    return {c.color for c in curves(ax, name)} | {to_hex(p.get_edgecolor()) for p in ax.patches if p.get_gid() == name} | {to_hex(z) for c in areas(ax, name) for z in c.get_color()}


def check_legend(fig, what, E, rest=()):
    """E: entry of the legend -> names of the objects that it stands for, None for the arrowheads, or a function that compares the entry itself; rest: the
    names of the objects that are compared by such a function"""
    K = key(fig); bad = sorted(set(K) ^ set(E)); m = 0; named = set(rest)
    for t, names in E.items():
        if t not in K or names is None: continue
        if callable(names): m += 1; bad += [] if names(K[t]) else [t]; continue
        for nm in (names,) if isinstance(names, str) else names:
            h = K[t]; named.add(nm)
            if isinstance(h, Curve): ok = [c.color == h.color and (c.ls, c.dash, c.marker) == (h.ls, h.dash, h.marker) and (not h.marker or c.face == h.face) for ax in fig.axes for c in curves(ax, nm)] + [{to_hex(z) for z in c.get_color()} == {h.color} and h.ls == "-" and not h.marker for ax in fig.axes for c in areas(ax, nm)]
            else: ok = [skin(p) == skin(h) for ax in fig.axes for p in ax.patches if p.get_gid() == nm]
            m += len(ok); bad += [] if ok and all(ok) else [t]
    expect("%s: the %d entries of the legend have the colours, line styles and symbols of the objects that they name" % (what, len(K)), not bad and m > 0, "%d objects" % m if not bad else str(bad))
    there = {str(o.get_gid()) for ax in fig.axes for o in (*ax.lines, *ax.patches, *ax.collections)}; expect("%s: every curve, point and area of the panels is in the legend" % what, there <= named, str(sorted(there - named)) if not there <= named else "")
    fig.canvas.draw(); B = [g.get_window_extent() for g in fig.legends]; P = [ax.get_tightbbox() for ax in fig.axes]; expect("%s: the legend stands below the panels and is not cut" % what, len(B) == 1 and B[0].y1 <= min(p.y0 for p in P) and B[0].x0 >= 0 and B[0].y0 >= 0 and B[0].x1 <= fig.bbox.width)


# ------------------------------------------------------------------------------------------------ texts and arrows
def on_paper(ax, name):
    """the objects with a name, in points on the paper: vertices, half of the width, and whether the object is a line, a set of symbols or an area"""
    f = 72.0 / ax.figure.dpi; line = lambda l: l.get_linestyle() != "None"; out = [(l.get_transform().transform(l.get_xydata()) * f, l.get_linewidth() / 2 if line(l) else l.get_markersize() / 2, "line" if line(l) else "symbols") for l in ax.lines if l.get_gid() == name and len(l.get_xdata())]
    out += [(p.get_transform().transform_path(p.get_path()).vertices * f, p.get_linewidth() / 2, "line") for p in ax.patches if p.get_gid() == name]
    return out + [(ax.transData.transform(q.vertices) * f, 0.0, "area" if len(q.vertices) > 2 else "line") for c in areas(ax, name) for q in c.get_paths()]


def distance(q, P, r, kind):
    """distance of the point q from an object of on_paper"""
    if kind == "area" and Path(P).contains_point(q): return 0.0
    if kind == "symbols" or len(P) == 1: return np.nanmin(np.hypot(*(P - q).T)) - r
    A, D = P[:-1], np.diff(P, axis=0); t = np.clip(((q - A) * D).sum(1) / np.maximum((D * D).sum(1), 1e-30), 0, 1); return np.nanmin(np.hypot(*(A + t[:, None] * D - q).T)) - r


def check_texts(fig, what, E, free=(), touch=()):
    """E: (panel, text, name of the object) and possibly a condition on the end of the arrow; free: (panel, text, condition) for the texts without an arrow;
    touch: (panel, text, name) for the ends of arrows at which a second object lies"""
    A = [(k, t) for k, ax in enumerate(fig.axes) for t in ax.texts if (t.get_gid() or "").startswith("label:")]; T = [(k, t) for k, ax in enumerate(fig.axes) for t in ax.texts if t.get_text() and t.get_gid() is None]; bad, worst, used, close = [], 0.0, set(), set()
    for k, t in A:
        ax = fig.axes[k]; rows = [e for e in E if e[0] == k and e[1] == t.get_text()]; O = on_paper(ax, rows[0][2]) if rows else []; q = ax.transData.transform(t.xy) * 72.0 / ax.figure.dpi
        if not O: bad.append((k, t.get_text())); continue
        d = min(distance(q, *o) for o in O); worst = max(worst, d); used |= {id(e) for e in rows}; ok = t.get_gid() == "label:" + rows[0][2] and d < 1.0 and t.arrow_patch.shrinkB < max(r for _, r, _ in O) + 3.0
        if not ok or (len(rows[0]) > 3 and not any(e[3](*t.xy) for e in rows)): bad.append((k, t.get_text()))
        close |= {(k, t.get_text(), nm) for nm in {o.get_gid() for o in (*ax.lines, *ax.patches, *ax.collections)} - {rows[0][2], None} if min((distance(q, *o) for o in on_paper(ax, nm)), default=9.0) < 1.5}
    bad += [e[:2] for e in E if id(e) not in used]; expect("%s: the %d arrows of the texts end at the objects that the texts name" % (what, len(A)), len(A) > 0 and not bad, "largest distance %.1f pt" % max(worst, 0) if not bad else str(bad))
    expect("%s: no arrow ends at a place where another object lies%s" % (what, ", except at points on curves" if touch else ""), close == set(touch), str(sorted(close ^ set(touch))) if close != set(touch) else "")
    if free or T:
        rows = {(k, s): c for k, s, c in free}; bad = sorted({(k, t.get_text()) for k, t in T} ^ set(rows)) + [(k, t.get_text()) for k, t in T if (k, t.get_text()) in rows and not rows[k, t.get_text()](*t.get_position())]; expect("%s: the %d texts without an arrow stand where their statement is true" % (what, len(T)), not bad, str(bad) if bad else "")


def steps(ax, name):
    """a histogram or an area with steps: values, edges, baseline"""
    p = [p for p in ax.patches if p.get_gid() == name]
    if len(p) != 1: raise ValueError("%d areas with the name %s" % (len(p), name))
    return p[0].get_data()


def bars(ax, name):
    """the middles and the heights of the bars with a name, from the left to the right, and whether all of them begin at zero"""
    B = sorted((p.get_x() + p.get_width() / 2, p.get_height(), p.get_y()) for p in ax.patches if isinstance(p, Rectangle) and p.get_gid() == name); return np.array([b[0] for b in B]), np.array([b[1] + b[2] for b in B]), all(b[2] == 0 for b in B)


def heads(ax): return [(np.array(a.xyann, float), np.array(a.xy, float)) for a in ax.texts if a.get_text() == "" and getattr(a, "arrow_patch", None) is not None]


def check_heads(ax, name, field):
    """every arrowhead has the direction of the motion, which is given by a field in the coordinates of the panel"""
    T = ax.transData.transform; bad = 0; H = heads(ax)
    for p, q in H:
        m = (p + q) / 2; e = T(q) - T(p); f = np.array(field(m)); d = T(m + 1e-6 * f / np.abs(f).max() * extent(ax)[np.argmax(np.abs(f))]) - T(m); bad += d @ e < 0.9 * np.hypot(*d) * np.hypot(*e)
    expect("%s: %d arrowheads have the direction of the motion" % (name, len(H)), len(H) > 0 and bad == 0)
