"""Figures of the paper, drawn from the stored certificates (results/NAME.json), in the style of pubstyle.py.  The colours:
  Figure 1              a colour for each piece, a light background for each region
  Figures 2, 8 and 9    arcs in R_1 blue, in R_2 orange, in R_3 green; in Figure 2 the two kinds of boxes are green and purple
  Figures 4 and 5       Gamma_0 blue, Gamma_1 orange, Gamma_2 purple, Gamma_3 green
  Figures 6 and 7       letter 0 orange, letter 1 blue
Trajectories in the background and lines of reference are gray, switching lines and planes are dashed.  The certified orbits are drawn from their
Chebyshev series.  Words with thin arrows say on the panels what each curve is, and every figure has a legend below the panels.
Numerical (not rigorous) data are used for the attractors, the return maps and the branches outside [0.79, 0.84].
Usage: python3 make_figures.py [NAME ...]   (names: unknowns certificate filippov branches decay returnmap spiral
dscroll lorenz multipliers)"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); ROOT = os.path.dirname(CODE)
sys.path.insert(0, CODE); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import numpy as np
from pubstyle import (ARROW, INK, REF, BLUE, ORANGE, GREEN, PURPLE, RED, YELLOW, GRAY, FAINT, PALE, WASH, WHITE, DASH, DOT, LINE,
                      panel, tag, label, near, dot, across, arrow, line, mark, box, legend)
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from numpy.polynomial import chebyshev as C
from pws.systems import filippov_glr, chua_spiral, chua_double_scroll, lorenz_relay
from pws.core import Problem

RES = os.path.join(ROOT, "results"); FIG = os.path.join(ROOT, "figs"); os.makedirs(FIG, exist_ok=True)
MAKE = {"filippov": filippov_glr, "chua_spiral": chua_spiral, "chua_double_scroll": chua_double_scroll, "lorenz_relay": lorenz_relay}
TURN = 0.17281                              # u_2 at the turning point of the return map of the spiral regime: letter 0 on its left, letter 1 on its right
MAIN = 2.2                                  # width of the curves that carry the result
PIECE = [BLUE, GREEN, PURPLE, ORANGE]                   # the pieces gamma^1 to gamma^4 of Figure 1
REGION = {1: BLUE, 2: ORANGE, 3: GREEN}                 # arcs in the regions R_1, R_2, R_3
WASH_UP, WASH_DOWN = "#FCE9EB", "#F0F0F0"               # Figure 4(e): the displacement is positive, negative
ORBIT = {0: BLUE, 1: ORANGE, 2: PURPLE, 3: GREEN}       # the orbits Gamma_0 to Gamma_3 of the Filippov system
LETTER = {"0": ORANGE, "1": BLUE, "L": BLUE, "R": ORANGE}    # the letters of the words, for Chua's circuit and for the Lorenz system


def load(name):
    d = json.load(open(os.path.join(RES, name + ".json")))
    system = MAKE[d["system"]](scale=[Fr(s) for s in d["scale"]])
    segs = [dict(region=s["region"], plane=(s["plane"][0], Fr(s["plane"][1])), S=s["S"]) for s in d["segs"]]
    prob = Problem(system, segs, d["m"])
    xb = np.array([float.fromhex(h) for h in d["xbar_hex"]])
    return d, prob, xb


def coeffs(prob, xb, p, i):
    co = np.array([xb[prob.ia(p, i, k)] for k in range(prob.m)])
    co[1:] *= 2.0                       # the series is a_0 + 2 sum a_k T_k
    return co


def segments(name, npts=400):
    """list of (region, points in the original coordinates) for the segments of the orbit"""
    d, prob, xb = load(name)
    sc = [float(Fr(s)) for s in d["scale"]]
    t = np.linspace(-1, 1, npts)
    out = []
    for j, sg in enumerate(prob.segs):
        pts = []
        for s in range(sg["S"]):
            p = prob.first_piece[j] + s
            pts.append(np.array([sc[i] * C.chebval(t, coeffs(prob, xb, p, i)) for i in range(prob.n)]))
        out.append((sg["region"], np.concatenate(pts, axis=1)))
    return d, out


def pad_limits(ax, xs, ys, frac=0.06):
    x0, x1 = min(xs), max(xs); y0, y1 = min(ys), max(ys)
    dx, dy = (x1 - x0) * frac, (y1 - y0) * frac
    ax.set_xlim(x0 - dx, x1 + dx); ax.set_ylim(y0 - dy, y1 + dy)


def save(fig, name):
    fig.savefig(os.path.join(FIG, name + ".pdf"))
    fig.savefig(os.path.join(FIG, name + ".png"), dpi=150)
    plt.close(fig)


def series_points(xb_hex, m, scale, S, npts=400):
    """points of the arcs of a planar certificate with S = (S_1, S_2) pieces (used for Gamma_0)"""
    x = np.array([float.fromhex(h) for h in xb_hex]); t = np.linspace(-1, 1, npts); out = []; p = 0
    for Sj in S:
        q = []
        for _ in range(Sj):
            q.append(np.array([scale[i] * C.chebval(t, np.concatenate([[x[4 + (p * 2 + i) * m]], 2 * x[4 + (p * 2 + i) * m + 1: 4 + (p * 2 + i) * m + m]])) for i in range(2)])); p += 1
        out.append(np.concatenate(q, axis=1))
    return out


# ------------------------------------------------------------------------------------------------ the unknowns of Section 3
def fig_unknowns():
    """the unknowns of Section 3 on a planar orbit: pieces and switching points (shape of Gamma_1, not to scale)"""
    d, segs = segments("F1", npts=1201); a1, a2 = segs[0][1], segs[1][1]
    X = lambda u: u[0]; Y = lambda u: np.where(u[1] < 1, u[1] - 1, 6 * (u[1] - 1))          # affine rescaling of the axes only
    fig, ax = plt.subplots(figsize=(5.5, 4.7)); ax.set_xlim(-64, 24); ax.set_ylim(-21.6, 12.2)
    ax.axhspan(0, 12.2, color=WASH[ORANGE], lw=0, zorder=0, gid="region 2"); ax.axhspan(-21.6, 0, color=WASH[BLUE], lw=0, zorder=0, gid="region 1"); ax.axhline(0, zorder=1, gid="switching line", **LINE)
    P = [(X(a1)[i:i + 401], Y(a1)[i:i + 401]) for i in (0, 400, 800)] + [(X(a2), Y(a2))]     # three thirds of the first arc, and the second arc
    for i, (x, y) in enumerate(P):
        ax.plot(x, y, color=PIECE[i], lw=2.5, solid_capstyle="butt", zorder=3, gid="piece %d" % (i + 1))
    q1, q2, J = (float(X(a1)[0]), 0.0), (float(X(a2)[0]), 0.0), [(float(P[i][0][-1]), float(P[i][1][-1])) for i in (0, 1)]; dot(ax, *q1, ms=7.4); dot(ax, *q2, ms=7.4); up, low = WASH[ORANGE], WASH[BLUE]
    label(ax, "switching point\n" + r"$q_1(\theta_1)$", "switching points", q1, (14.0, 6.8), back=up); label(ax, "switching point\n" + r"$q_2(\theta_2)$", "switching points", q2, (-53.8, 6.8), back=up)
    for i, p, at in ((0, (4.2, -2.2), (16.2, -3.4)), (1, (0.6, -14.2), (13.2, -17.6)), (2, (-39.0, -11.8), (-52.5, -16.6)), (3, (-24.0, 5.4), (-9.0, 10.2))):
        label(ax, r"piece $\gamma^%d$" % (i + 1), "piece %d" % (i + 1), near(ax, *P[i], p), at, back=up if i == 3 else low, size=12)
    label(ax, "two pieces join", "joins", J, (-15.5, -11.6), gap=4.5, back=low); label(ax, "switching line\n$H_1=H_2$", "switching line", (-59.0, 0.0), (-54.2, -5.6), back=low)
    tag(ax, -20.0, 2.5, r"region $\mathcal{R}_2$, $\dot u=g^2(u)$", halo=0, size=12); tag(ax, -20.0, -5.2, r"region $\mathcal{R}_1$, $\dot u=g^1(u)$", halo=0, size=12)
    ax.set_xticks([]); ax.set_yticks([])
    legend(fig, [line(PIECE[i], r"piece $\gamma^%d$" % (i + 1), lw=2.5) for i in range(4)] + [mark("o", INK, "switching points", ms=7.4, mew=0), mark((2, 2, 0), INK, "two pieces join", ms=11, mew=1.9), line(REF, "switching line", lw=1.1, ls=DASH), mark(">", INK, "direction", ms=6.8, mew=0)],
           4, pad=0.3, columnspacing=0.9, handlelength=1.6)
    across(ax, X(a1), Y(a1), 400, "joins"); across(ax, X(a1), Y(a1), 800, "joins")
    for i, f in ((0, 0.74), (1, 0.34), (2, 0.42), (3, 0.28)):
        arrow(ax, *P[i], f, PIECE[i], size=18)
    save(fig, "fig_unknowns")


# ------------------------------------------------------------------------------------------------ the boxes of Theorem 5.3
def certificate_boxes(name):
    """the boxes of Theorem 5.3: for each segment a list of (lower corner, upper corner, box at an end of the arc)"""
    from pws.certify import certify_itinerary, cheb_derivative, second_derivative_bound, arc_box
    from flint import arb
    d, prob, xb = load(name); r = json.load(open(os.path.join(ROOT, "verified", name + ".json")))["r_min"]
    cert = certify_itinerary(prob, xb, r); assert cert["ok"]
    sc = np.array([float(Fr(s)) for s in d["scale"]]); th, lam, a = prob.unpack([arb(float(t)) for t in xb]); out = []
    for j, sg in enumerate(prob.segs):
        info = cert["segments"][j]; nsub = info["nsub"]; L = sg["S"] * nsub; l = 0; B = []
        ent = max(c["entry_zone"] for c in info["checks"]); ext = max(c["exit_zone"] for c in info["checks"])
        for s in range(sg["S"]):
            p = prob.first_piece[j] + s
            da = [cheb_derivative(a[p][i]) for i in range(2)]; V2 = [second_derivative_bound(a[p][i]) for i in range(2)]
            for q in range(nsub):
                bx = arc_box(a[p], da, V2, q, nsub, arb(float(r))); c = np.array([float(b.mid()) for b in bx]) * sc; h = np.array([float(b.rad()) for b in bx]) * sc
                B.append((c - h, c + h, l < ent or l >= L - ext)); l += 1
        out.append(B)
    return out


def fig_certificate(name="F1"):
    """the boxes of Theorem 5.3 along the orbit Gamma_1: each arc in a panel of its own, and a magnification"""
    B = certificate_boxes(name); d, segs = segments(name, npts=900); a1, a2 = segs[0][1], segs[1][1]; right, left = d["switching_points"]
    fig = plt.figure(figsize=(6.2, 5.8)); gs = fig.add_gridspec(2, 2, width_ratios=[1.5, 1], height_ratios=[1.7, 1])
    axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]

    def draw(ax, boxes, arc, reg):
        for lo, hi, end in sorted(boxes, key=lambda b: b[2]):
            ax.add_patch(Rectangle(lo, *(hi - lo), fc=PALE[PURPLE if end else GREEN], ec="none", zorder=1.5 if end else 1))
        for lo, hi, end in sorted(boxes, key=lambda b: b[2]):
            ax.add_patch(Rectangle(lo, *(hi - lo), fill=False, ec=PURPLE if end else GREEN, lw=1.4 if end else 1.1, zorder=4 if end else 3, gid="end boxes" if end else "boxes"))
        ax.axhline(1.0, zorder=2, gid="switching line", **LINE); ax.plot(arc[0], arc[1], color=REGION[reg], lw=2.3, zorder=5, gid="arc in R_%d" % reg)
        ax.set_xlabel(r"$u_1$"); ax.set_ylabel(r"$u_2$")
    draw(axs[0], B[0], a1, 1); draw(axs[1], B[0], a1, 1); draw(axs[2], B[1], a2, 2)
    zoom = (0.6, 6.4, -5.4, 2.6); axs[0].set_xlim(-54, 10.5); axs[0].set_ylim(-25.0, 6.2); axs[1].set_xlim(*zoom[:2]); axs[1].set_ylim(*zoom[2:]); axs[2].set_xlim(-53, 8); axs[2].set_ylim(0.52, 2.36)
    axs[0].add_patch(Rectangle((zoom[0], zoom[2]), zoom[1] - zoom[0], zoom[3] - zoom[2], fill=False, ec=ARROW, lw=1.1, ls=DOT, zorder=6, gid="frame of (b)"))
    axs[0].set_xticks([-50, -40, -30, -20, -10, 0]); axs[0].set_yticks([-20, -15, -10, -5, 0]); axs[1].set_xticks([1, 2, 3, 4, 5, 6]); axs[1].set_yticks([-4, -2, 0, 2]); axs[2].set_yticks([1.0, 1.5, 2.0])
    for ax in axs:
        for q in (right, left):
            if ax is not axs[1] or q is right:
                dot(ax, *q)
    panel(axs[0], r"(a) the arc in $\mathcal{R}_1$ and its $16$ boxes"); panel(axs[1], "(b) magnification"); panel(axs[2], r"(c) the arc in $\mathcal{R}_2$ and its $8$ boxes")
    legend(fig, [line(BLUE, r"arc in $\mathcal{R}_1$", lw=2.3), box(PALE[GREEN], GREEN, "box on one side of the line", lw=1.1), mark("o", INK, "switching points", ms=6.2, mew=0),
                 line(ORANGE, r"arc in $\mathcal{R}_2$", lw=2.3), box(PALE[PURPLE], PURPLE, "box at an end of an arc", lw=1.4), line(REF, r"line $u_2=1$", lw=1.1, ls=DASH)], 3)
    ax = axs[0]; mb = lambda b, u, v: (b[0][0] + u * (b[1][0] - b[0][0]), b[0][1] + v * (b[1][1] - b[0][1]))        # a point of a box
    E1 = [b for b in B[0] if b[2]]; I1 = [b for b in B[0] if not b[2]]; E2 = [b for b in B[1] if b[2]]; I2 = [b for b in B[1] if not b[2]]
    label(ax, "box at an end:\nsign of the velocity\nis checked", "end boxes", mb(E1[-1], 1, 0.55), (-17.6, -5.6)); label(ax, "box on one side\nof the line", "boxes", mb(I1[-1], 0.35, 0), (-39.4, -21.4))
    label(ax, "frame of (b)", "frame of (b)", (0.6, 1.9), (-13.0, 3.7)); label(ax, r"line $u_2=1$", "switching line", (-24.0, 1.0), (-35.0, 3.7))
    ax = axs[1]; label(ax, "switching\npoint\n" + r"$(\theta_1^+,1)$", "switching points", right, (1.92, -2.5)); label(ax, r"arc in $\mathcal{R}_1$", "arc in R_1", near(ax, *a1, (4.85, -4.1)), (2.25, -4.6))
    label(ax, r"line $u_2=1$", "switching line", (5.6, 1.0), (4.98, 2.04)); ax = axs[2]
    label(ax, "box at an end of the arc", "end boxes", mb(E2[0], 1, 0.36), (-23.0, 1.26)); label(ax, "box above the line", "boxes", mb(I2[2], 0.30, 0), (-16.4, 1.58)); label(ax, r"arc in $\mathcal{R}_2$", "arc in R_2", near(ax, *a2, (-34.6, 1.74)), (-44.4, 2.10))
    label(ax, r"line $u_2=1$", "switching line", (-13.5, 1.0), (-21.0, 0.72)); label(ax, r"$(\theta_1^-,1)$", "switching points", left, (-41.0, 0.73)); label(ax, r"$(\theta_1^+,1)$", "switching points", right, (-5.2, 0.73))
    arrow(axs[0], *a1, 0.60, BLUE, size=16); arrow(axs[1], *a1[:, (a1[1] > -5.4) & (a1[0] > 0)], 0.47, BLUE, size=16); arrow(axs[2], *a2, 0.47, ORANGE, size=16)
    save(fig, "fig_certificate"); return [len(b) for b in B]


# ------------------------------------------------------------------------------------------------ the Filippov system
def sliding_segment(ax, a, b, lw):
    """the sliding segment: a light band with edges"""
    ax.plot([a, b], [1.0, 1.0], color=YELLOW, lw=lw + 2.2, solid_capstyle="butt", zorder=2, gid="edges of the band"); ax.plot([a, b], [1.0, 1.0], color=PALE[YELLOW], lw=lw, solid_capstyle="butt", zorder=2.1, gid="sliding segment")


def fig_filippov():
    """the four proved orbits, each one with the next larger one, the sliding part of Gamma_0, and the displacement of the
    first-return map (numerical)"""
    import filippov_flow as ff
    names = {1: "F1", 2: "F2", 3: "F3"}; data = {k: segments(nm, npts=900) for k, nm in names.items()}
    g0 = json.load(open(os.path.join(RES, "G0.json"))); low, up = series_points(g0["xbar_hex"], g0["m"], [1.0, 0.3], (1, 1), npts=900); land = g0["landing"][0]
    fig = plt.figure(figsize=(6.7, 6.2)); gs = fig.add_gridspec(3, 2, height_ratios=[1.30, 1.05, 1.0], width_ratios=[1, 1.10]); axs = [fig.add_subplot(gs[i, j]) for i in (0, 1) for j in (0, 1)] + [fig.add_subplot(gs[2, :])]
    LW = 2.1; G = r"$\Gamma_%d$"; BIG = 13

    def orbit(ax, k):
        for reg, pts in data[k][1]:
            ax.plot(pts[0], pts[1], color=ORBIT[k], lw=LW, solid_capstyle="round", zorder=4, gid="Gamma_%d" % k)

    def switching(ax, k):
        for q in data[k][0]["switching_points"]:
            dot(ax, *q)

    def limits(ax, k):
        x = np.concatenate([p[0] for _, p in data[k][1]]); y = np.concatenate([p[1] for _, p in data[k][1]]); pad_limits(ax, x, y, frac=0.09)

    def orbit0(ax, lw):
        for g in (low, up, np.array([[land, ff.XR], [1.0, 1.0]])):
            ax.plot(g[0], g[1], color=ORBIT[0], lw=lw, solid_capstyle="round", zorder=5, gid="Gamma_0")
    both = lambda k: np.concatenate([p for _, p in data[k][1]], axis=1)
    # (a) Gamma_0 inside Gamma_1
    ax = axs[0]; limits(ax, 1); orbit(ax, 1); sliding_segment(ax, ff.XL, ff.XR, 4.2); orbit0(ax, LW); switching(ax, 1); dot(ax, 0, 0, "focus", marker="x", ms=6.2, mew=1.7)
    ax.set_yticks([-15, -10, -5, 0]); panel(ax, r"(a) $\Gamma_0$ and $\Gamma_1$")
    label(ax, G % 1, "Gamma_1", near(ax, *both(1), (-36, -12)), (-45, -15.4), size=BIG); label(ax, G % 0, "Gamma_0", near(ax, *low, (-28.0, -7.3)), (-18.8, -5.2), size=BIG)
    label(ax, "focus", "focus", (0, 0), (-6.4, -7.2))
    # (b) the sliding part of Gamma_0
    ax = axs[1]; ax.set_xlim(-0.75, 2.30); ax.set_ylim(0.899, 1.092); sliding_segment(ax, ff.XL, ff.XR, 9.0); orbit0(ax, LW + 0.3)
    dot(ax, land, 1.0, "landing point", marker="D", mfc=RED, ms=6.8); dot(ax, ff.XR, 1.0, "fold point", marker="D", mfc=WHITE, mec=RED, mew=1.7, ms=6.2)
    ax.set_xticks([-0.5, 0, 0.5, 1, 1.5, 2]); ax.set_yticks([0.95, 1.0, 1.05]); panel(ax, r"(b) sliding part of $\Gamma_0$")
    label(ax, "landing point", "landing point", (land, 1.0), (1.46, 1.0500)); label(ax, "fold point", "fold point", (ff.XR, 1.0), (1.71, 1.0215)); label(ax, "sliding segment", "sliding segment", (0.02, 0.9925), (-0.06, 0.9500))
    label(ax, r"$\Gamma_0$ arrives", "Gamma_0", near(ax, *up[:, up[0] > -0.7], (0.10, 1.045)), (1.05, 1.0745)); label(ax, r"$\Gamma_0$ leaves", "Gamma_0", near(ax, *low[:, :300], (1.31, 0.931)), (0.46, 0.9175))
    # (c), (d) the larger orbits
    for ax, k, l in ((axs[2], 2, "c"), (axs[3], 3, "d")):
        limits(ax, k); orbit(ax, k); orbit(ax, k - 1); switching(ax, k); panel(ax, r"(%s) $\Gamma_%d$ and $\Gamma_%d$" % (l, k - 1, k)); ax.set_xlabel(r"$u_1$")
    axs[2].set_yticks([-100, -50, 0]); axs[3].set_xticks([-1600, -800, 0]); axs[3].set_yticks([-600, -400, -200, 0])
    ax = axs[2]; label(ax, G % 2, "Gamma_2", near(ax, *both(2), (-205, -60)), (-252, -80), size=BIG); label(ax, G % 1, "Gamma_1", near(ax, *both(1), (-28, -17)), (-76, -44), size=BIG)
    label(ax, "switching\npoint", "switching points", min(data[2][0]["switching_points"]), (-152, -35))
    ax = axs[3]; label(ax, G % 3, "Gamma_3", near(ax, *both(3), (-1430, -420)), (-1745, -555), size=BIG); label(ax, G % 2, "Gamma_2", near(ax, *both(2), (-150, -90)), (-480, -300), size=BIG)
    label(ax, r"line $u_2=1$", "switching line", (-1250, 1.0), (-1010, -185))
    for ax in axs[:4]:
        ax.axhline(1.0, zorder=1, gid="switching line", **LINE); ax.set_ylabel(r"$u_2$"); ax.set_xlabel(r"$u_1$")
    # (e) displacement of the return map: filled circles at the stable orbits, open circles at the unstable ones
    ax = axs[4]; x = np.logspace(np.log10(20.0), np.log10(3000.0), 900); D = (np.abs(np.array([ff.first_return(-v)[0] for v in x])) - x) / x
    ax.set_xscale("log"); ax.set_xlim(27.0, 2900.0); ax.set_ylim(-0.27, 0.27); ax.axhline(0.0, zorder=1, gid="zero", **LINE); ax.plot(x, D, color=RED, lw=1.8, zorder=2, gid="displacement")
    ax.fill_between(x, 0, D, where=D >= 0, interpolate=True, color=WASH_UP, lw=0, zorder=0.5, gid="increases"); ax.fill_between(x, 0, D, where=D <= 0, interpolate=True, color=WASH_DOWN, lw=0, zorder=0.5, gid="decreases")
    Z = [-g0["q1"][0]] + [-min(q[0] for q in data[k][0]["switching_points"]) for k in names]
    for k, z in enumerate(Z):
        dot(ax, z, 0.0, "zero of Gamma_%d" % k, mfc=WHITE if k % 2 else ORBIT[k], mec=ORBIT[k], ms=7.4, mew=2)
    tk = [30, 50, 100, 200, 500, 1000, 2000]; ax.set_xticks(tk); ax.set_xticklabels([str(t) for t in tk]); ax.minorticks_off(); ax.set_yticks([-0.2, -0.1, 0, 0.1, 0.2])
    ax.set_xlabel(r"$|\theta|$"); ax.set_ylabel(r"$(|P(\theta)|-|\theta|)\,/\,|\theta|$", fontsize=11.6); panel(ax, "(e) displacement of the return map")
    for k, at in ((0, (32.0, -0.155)), (1, (61.0, -0.155)), (2, (345.0, 0.155)), (3, (1430.0, 0.155))):
        label(ax, r"$\Gamma_%d$" % k, "zero of Gamma_%d" % k, (Z[k], 0.0), at, size=BIG)
    label(ax, "displacement", "displacement", near(ax, x, D, (126.0, 0.147)), (192.0, 0.210)); tag(ax, 93.0, 0.070, r"$|\theta|$ increases", back=WASH_UP); tag(ax, 690.0, -0.170, r"$|\theta|$ decreases")
    legend(fig, [line(ORBIT[k], r"$\Gamma_%d$ (%s)" % (k, "unstable" if k % 2 else "stable"), lw=LW) for k in range(4)] +
           [mark("o", INK, "switching points", ms=6.2, mew=0), box(PALE[YELLOW], YELLOW, "sliding segment", lw=1.1), line(RED, "displacement", lw=1.8), line(REF, r"$u_2=1$, or zero", lw=1.1, ls=DASH)], 4, w_pad=1.0, columnspacing=0.9, handlelength=1.6)
    arrow(axs[0], *data[1][1][0][1], 0.45, ORBIT[1]); arrow(axs[0], *data[1][1][1][1], 0.45, ORBIT[1]); arrow(axs[0], *low, 0.62, ORBIT[0])
    arrow(axs[1], *up[:, up[0] > -0.75], 0.40, ORBIT[0]); w = low[:, (low[1] > 0.899) & (low[0] > 0)][:, :400]; arrow(axs[1], *w, 0.50, ORBIT[0])
    for ax, k in ((axs[2], 2), (axs[3], 3)):
        arrow(ax, *data[k][1][0][1], 0.45, ORBIT[k]); arrow(ax, *data[k][1][1][1], 0.45, ORBIT[k])
    ax = axs[4]; e = [27.0] + Z + [2900.0]
    for i, side in enumerate((1, -1, 1, -1, 1)):                    # |theta| grows where the displacement is positive
        m = np.exp(np.linspace(np.log(e[i]), np.log(e[i + 1]), 50))[::side]; arrow(ax, m, 0 * m, 0.80 if i == 2 else 0.5, INK, size=13.5)
    save(fig, "fig_filippov")


def fig_branches():
    """the four orbits as functions of beta: proved on [0.79, 0.84] (thick), numerical outside (thin dashed)"""
    num = json.load(open(os.path.join(ROOT, "data", "branches_numerical.json"))); C_ = np.array(num["curve"]); folds = np.array(num["folds"]); sl = np.array(num["sliding"])
    fig, axs = plt.subplots(2, 1, figsize=(6.2, 6.0), gridspec_kw=dict(height_ratios=[1.25, 1])); thin = dict(lw=1.6, ls=(0, (3.0, 1.6)), zorder=3);
    v3, v1, v0 = folds[:, 1]                                       # the folds, where two orbits meet, in the order of decreasing |theta|
    parts = [(C_[C_[:, 0] >= v3], 3), (C_[(C_[:, 0] <= v3) & (C_[:, 0] >= v1)], 2), (C_[(C_[:, 0] <= v1) & (C_[:, 0] >= v0)], 1), (C_[C_[:, 0] <= v0], 0)]
    ends = {3: [folds[0]], 2: [folds[0], folds[1]], 1: [folds[1], folds[2]], 0: [folds[2]]}; outer = {}
    for z, i in parts:
        z = np.vstack([z] + [[[f[1], f[0], 1.0]] for f in ends[i]] + ([] if i else [np.column_stack([sl[:, 1], sl[:, 0], 0 * sl[:, 0]])])); z = z[np.argsort(z[:, 0])]
        for s, side in enumerate((z[:, 1] <= 0.7902, z[:, 1] >= 0.8398)):
            if side.sum() > 1:
                axs[0].plot(z[side, 1], z[side, 0], color=ORBIT[i], gid="Gamma_%d, numerical" % i, **thin); outer[i, s] = z[side]
                if i:
                    axs[1].plot(z[side, 1], z[side, 2], color=ORBIT[i], gid="Gamma_%d, numerical" % i, **thin)
    inner = {}
    for i in range(4):
        b = json.load(open(os.path.join(ROOT, "verified_extra", "branch_G%d.json" % i)))
        t = np.array([0.5 * (float(Fr(s["lo"])) + float(Fr(s["hi"]))) for s in b["steps"]]); q = np.array([-0.5 * (s["q"][1][0] + s["q"][1][1]) for s in b["steps"]])
        axs[0].plot(t, q, color=ORBIT[i], lw=3.0, solid_capstyle="butt", zorder=4, gid="Gamma_%d, proved" % i); inner[i] = (t, q)
        if i:
            lo = np.array([s["mu"][0] for s in b["steps"]]); hi = np.array([s["mu"][1] for s in b["steps"]]); T = np.linspace(0.79, 0.84, 301)          # envelopes over all the steps within 0.0004 of a value of beta
            g = [np.abs(t - v) < 4e-4 for v in T]; L_, H_ = np.array([lo[k].min() for k in g]), np.array([hi[k].max() for k in g])
            L_, H_ = [np.array([z[max(0, k - 2):k + 3].mean() for k in range(len(z))]) for z in (L_, H_)]                     # still outside of every step, since the means reach less far than the envelopes
            axs[1].fill_between(T, L_, H_, facecolor=PALE[ORBIT[i]], edgecolor=ORBIT[i], lw=1.5, zorder=4 + 0.1 * i, gid="Gamma_%d, proved" % i); inner[i] += (T, L_, H_)
    for be, v in folds:
        dot(axs[0], be, v, "folds", ms=7.4); dot(axs[1], be, 1.0, "folds", ms=7.4)
    for ax in axs:
        ax.axvspan(0.79, 0.84, color=WASH[YELLOW], lw=0, zorder=0, gid="proved interval")
        for x in (0.79, 0.84):
            ax.axvline(x, color=REF, lw=1.1, ls=DOT, zorder=1, gid="ends of the interval")
        ax.set_xlim(0.772, 0.870); ax.set_xticks([0.78, 0.79, 0.80, 0.81, 0.82, 0.83, 0.84, 0.85, 0.86])
    ax = axs[0]; ax.set_yscale("log"); ax.set_ylim(12.5, 8200); tk = [30, 100, 300, 1000, 3000]; ax.set_yticks(tk); ax.set_yticklabels([str(v) for v in tk]); ax.minorticks_off(); ax.set_ylabel(r"$|\theta^{-}|$"); panel(ax, "(a) the four periodic orbits"); back = WASH[YELLOW]
    for i, x, at, w in ((3, 0.812, (0.812, 960), "unstable"), (2, 0.826, (0.824, 560), "stable"), (1, 0.8275, (0.8275, 126), "unstable"), (0, 0.831, (0.824, 20.6), "stable")):
        label(ax, r"$\Gamma_%d$ (%s)" % (i, w), "Gamma_%d, proved" % i, (x, float(np.interp(x, *inner[i][:2]))), at, back=back, size=12)
    label(ax, "fold: $\\Gamma_2$\nmeets $\\Gamma_3$", "folds", (folds[0][0], folds[0][1]), (0.8480, 775)); label(ax, "fold: $\\Gamma_1$\nmeets $\\Gamma_2$", "folds", (folds[1][0], folds[1][1]), (0.7803, 300)); label(ax, "fold: $\\Gamma_0$\nmeets $\\Gamma_1$", "folds", (folds[2][0], folds[2][1]), (0.8595, 100))
    tag(ax, 0.815, 5400, "proved for all $\\beta$ in this interval", halo=0); tag(ax, 0.8552, 5400, "numerical", halo=0); tag(ax, 0.7810, 5400, "numerical", halo=0)
    ax = axs[1]; ax.axhline(1.0, zorder=2, gid="mu=1", **LINE); ax.set_ylim(0.72, 1.76); ax.set_yticks([0.8, 1.0, 1.2, 1.4, 1.6]); ax.set_xlabel(r"$\beta$"); ax.set_ylabel(r"$\mu$"); panel(ax, r"(b) the multipliers of $\Gamma_1$, $\Gamma_2$, $\Gamma_3$")
    edge = lambda i, x, side: (x, float(np.interp(x, inner[i][2], inner[i][3 + side])))
    label(ax, r"$\Gamma_1$", "Gamma_1, proved", edge(1, 0.8290, 1), (0.8245, 1.680), back=back, size=13, gap=0.7); label(ax, r"$\Gamma_3$", "Gamma_3, proved", edge(3, 0.829, 1), (0.8325, 1.410), back=back, size=13, gap=0.7); label(ax, r"$\Gamma_2$", "Gamma_2, proved", edge(2, 0.8075, 1), (0.8125, 0.930), back=back, size=13, gap=0.7)
    label(ax, r"$\mu=1$", "mu=1", (0.7780, 1.0), (0.7780, 1.160)); label(ax, "a band shows the\nproved enclosure", "Gamma_1, proved", edge(1, 0.8085, 1), (0.8040, 1.625), back=back, gap=0.7)
    tag(ax, 0.8275, 1.110, r"$\mu>1$: unstable", halo=0); tag(ax, 0.8275, 0.915, r"$\mu<1$: stable", halo=0)
    legend(fig, [line(ORBIT[i], r"$\Gamma_%d$ (%s)" % (i, "unstable" if i % 2 else "stable"), lw=3.0) for i in range(4)] +
           [line(GRAY, "numerical", **{k: thin[k] for k in ("lw", "ls")}), box(PALE[ORANGE], ORANGE, "proved band", lw=1.5), mark("o", INK, "folds", ms=7.4, mew=0), line(REF, r"$\mu=1$", lw=1.1, ls=DASH)], 4)
    save(fig, "fig_branches")


# ------------------------------------------------------------------------------------------------ Chua's circuit and the Lorenz system with a relay
def attractor(kind, t_skip=500.0, t_rec=2500.0):
    """a numerical trajectory on the attractor (tolerances 1e-10); used only as a background"""
    from scipy.integrate import solve_ivp
    if kind == "S":
        C1, C2, C3, R, R0, Ga, Gb = 1.0, 7.65, 0.06913, 0.33065, 0.00036, -3.4429, -2.1849

        def f(t, u):
            g = Gb * u[0] + 0.5 * (Ga - Gb) * (abs(u[0] + 1) - abs(u[0] - 1))
            return [((u[1] - u[0]) / R - g) / C1, ((u[0] - u[1]) / R + u[2]) / C2, (-u[1] - R0 * u[2]) / C3]
        u0 = [1.5, 0.0, -1.0]
    elif kind == "D":
        al, be, m0, m1 = 9.0, 100.0 / 7, -8.0 / 7, -5.0 / 7

        def f(t, u):
            h = m1 * u[0] + 0.5 * (m0 - m1) * (abs(u[0] + 1) - abs(u[0] - 1))
            return [al * (u[1] - u[0] - h), u[0] - u[1] + u[2], -be * u[1]]
        u0 = [0.1, 0.0, 0.1]
    else:
        def f(t, u):
            return [10.0 * (u[1] - u[0]), 28.0 * u[0] - u[1] - u[0] * u[2] + 2.0 * np.sign(u[0]), u[0] * u[1] - 8.0 / 3 * u[2]]
        u0 = [1.0, 2.0, 20.0]; t_skip, t_rec = 50.0, 120.0
    st = dict(method="DOP853", rtol=1e-10, atol=1e-10)
    s1 = solve_ivp(f, (0, t_skip), u0, max_step=0.05, **st); y = solve_ivp(f, (0, t_rec), s1.y[:, -1], max_step=0.02 if kind != "L" else 0.005, **st).y
    return -y if kind == "S" and np.mean(y[0]) < 0 else y


def fig_orbits(names, fname, planes, titles, plane, kind, regions, text, colour, key, ix=0, iy=1, labels=(r"$u_1$", r"$u_2$"), shift=(0, 0, 0), ylim=None, npts=1200, bg=0.3, heads=None, lws=(2.1,) * 6, ncol=5, xlim=None, own=()):
    """six orbits over a trajectory; regions gives the names of the regions, their places on the panels and their colours, colour the colour and the
    name of an arc, key the entries of the legend for the arcs, heads the places near which the arrowheads are put (for each panel and each
    region), text the labels of the first panels, xlim the horizontal scale, own the panels with a vertical scale of their own and its limits"""
    fig, axs = plt.subplots(3, 2, figsize=(6.2, 6.0), sharex=True, sharey=not own); allx, ally = [], []; A = attractor(kind); S = {}; back = FAINT if kind == "L" else "#E1E1E1"      # lighter where the trajectory fills an area
    for ax, nm, lab, ti, lw in zip(axs.ravel(), names, "abcdef", titles, lws):
        d, segs = segments(nm, npts=npts); S[lab] = [(reg, p[ix] + shift[ix], p[iy] + shift[iy], *colour(d, j, reg)) for j, (reg, p) in enumerate(segs)]
        ax.plot(A[ix], A[iy], color=back, lw=bg, zorder=1, rasterized=True, gid="trajectory")
        for reg, x, y, c, g, z in S[lab]:
            ax.plot(x, y, color=c, lw=lw, solid_capstyle="round", zorder=3 + z, gid=g); allx += [x.min(), x.max()]; ally += [y.min(), y.max()]
        panel(ax, "(%s)" % lab, *ti) if type(ti) is tuple else panel(ax, "(%s) %s" % (lab, ti))
    allx += [A[ix].min(), A[ix].max()]; ally += [A[iy].min(), A[iy].max()]
    for ax in axs.ravel():
        for s in planes:                                           # above the trajectory, below the orbit
            ax.axvline(s, zorder=2, gid="switching plane", **LINE)
    pad_limits(axs[0, 0], allx, ally, frac=0.05); axs[0, 0].set_xlim(*(xlim or axs[0, 0].get_xlim()))
    for ax, lab in zip(axs.ravel(), "abcdef"):
        ax.set_ylim(*dict(own).get(lab, ylim))
        for (x, y), s, *c in regions:
            tag(ax, x, dict(own)[lab][0] + 0.235 if lab in dict(own) else y, s, size=13, **(dict(color=c[0]) if c else {}))
    for ax in axs[-1, :]:
        ax.set_xlabel(labels[0])
    for ax in axs[:, 0]:
        ax.set_ylabel(labels[1])
    legend(fig, [line(c, t, lw=2.2) for c, t in key] + [mark(">", INK, "direction", ms=6.8, mew=0), line(back, "trajectory", lw=3.6), line(REF, plane, lw=1.1, ls=DASH)], ncol, w_pad=0.8, h_pad=0.7, columnspacing=1.2)
    for ax, lab, lw in zip(axs.ravel(), "abcdef", lws):
        big = sorted(S[lab], key=lambda v: -np.hypot(np.ptp(v[1]) / np.ptp(ax.get_xlim()), np.ptp(v[2]) / np.ptp(ax.get_ylim()))); done = set()
        for reg, x, y, c, g, z in big:                             # one arrowhead on the longest arc of each region
            if reg not in done:
                done.add(reg); arrow(ax, x, y, heads[lab][reg], c, size=15 if lw > 1.4 else 13.5)
    text(dict(zip("abcdef", axs.ravel())), S, A); save(fig, fname)


def curve(S, reg, k=0):
    """the arc number k of an orbit in the region reg"""
    return [(x, y) for r, x, y, *_ in S if r == reg][k]


def arcs(S, name):
    """all the arcs of an orbit with this name"""
    return np.hstack([np.array([x, y]) for _, x, y, c, g, z in S if g.endswith(name)])


def of_region(d, j, reg):
    """colour, name and height of the arc number j of an orbit: the colour of its region"""
    return REGION[reg], "arcs in R_%d" % reg, 0


def of_letter(d, j, reg):
    """the colour of the letter of the return with which the loop begins: a loop is an arc in R_3 and the next one in R_2"""
    m = len(d["segs"]); i = j if reg == 3 else (j - 1) % m; w = "0" if d["switching_points"][i][1] < TURN else "1"; return LETTER[w], "arcs in R_%d, letter %s" % (reg, w), 0.5 * (w == "0")


def fig_spiral():
    n = ["S1", "S01", "S0111", "S01010111", "S010101010111", "S0101111111011111"]

    def text(ax, S, A):
        a = ax["a"]; label(a, "trajectory", "trajectory", near(a, A[0], A[1], (0.16, 0.13)), (0.36, 0.352))
        a = ax["b"]; label(a, r"letter $\mathtt{0}$", "arcs in R_2, letter 0", near(a, *arcs(S["b"], "R_2, letter 0"), (0.20, 0.13)), (0.38, 0.352)); label(a, r"letter $\mathtt{1}$", "arcs in R_3, letter 1", near(a, *arcs(S["b"], "R_3, letter 1"), (1.70, -0.10)), (1.36, 0.045))
        a = ax["c"]; label(a, "plane $u_1=1$", "switching plane", (1.0, 0.355), (0.35, 0.355))
    fig_orbits(n, "fig_spiral", [1.0], [(w[1:], LETTER) for w in n], r"plane $u_1=1$", "S", [((0.14, -0.345), r"$\mathcal{R}_2$"), ((2.13, -0.345), r"$\mathcal{R}_3$")], text, of_letter,
               [(LETTER[c], r"letter $\mathtt{%s}$" % c) for c in "01"], ylim=(-0.43, 0.44), lws=(2.2, 2.0, 1.8, 1.4, 1.2, 1.0), heads={l: {2: (0.2, -0.12), 3: (2.15, 0.05)} for l in "abcdef"})


def fig_dscroll():
    n = ["D0", "D1", "D3", "D5", "D9", "D16"]

    def text(ax, S, A):
        a = ax["a"]; label(a, "orbit", "arcs in R_1", near(a, *curve(S["a"], 1), (-2.2, 0.31)), (-2.42, 0.80))
        b = ax["b"]; label(b, "trajectory", "trajectory", near(b, A[0], A[1], (-1.62, 0.26)), (-2.08, 0.478)); label(b, "orbit", "arcs in R_3", near(b, *curve(S["b"], 3), (1.62, 0.32)), (2.24, 0.478))
        c = ax["c"]; label(c, "$u_1=-1$", "switching plane", (-1.0, 0.500), (-2.30, 0.500), size=12); label(c, "$u_1=1$", "switching plane", (1.0, 0.500), (2.20, 0.500), size=12)
    fig_orbits(n, "fig_dscroll", [-1.0, 1.0], [r"$\mathrm{D}_{%s}$" % w[1:] for w in n], r"planes $u_1=\pm1$", "D", [((2.0 * r - 4.0, -0.455), r"$\mathcal{R}_%d$" % r, REGION[r]) for r in (1, 2, 3)], text, of_region,
               [(REGION[r], r"arc in $\mathcal{R}_%d$" % r) for r in (1, 2, 3)], ylim=(-0.58, 0.58), xlim=(-3.4, 3.4), own=(("a", (-1.23, 1.13)),), lws=(2.2, 2.1, 2.0, 1.8, 1.5, 1.3), ncol=3,
               heads=dict(a={1: (-2.75, -0.15), 2: (-0.62, -0.82), 3: (2.75, 0.15)}, b={2: (0.15, -0.1), 3: (2.2, 0.15)}, c={2: (0.0, -0.13), 3: (2.2, 0.15)}, d={1: (-2.25, -0.2), 2: (-0.2, -0.17), 3: (2.2, 0.15)}, **{l: {1: (-2.25, -0.2), 2: (-0.35, 0.25), 3: (2.2, 0.15)} for l in "ef"}))


def fig_lorenz():
    n = ["LR", "LLR", "LLRR", "LLRLR", "LLLRRR", "LLRLRR"]

    def text(ax, S, A):
        a = ax["a"]; label(a, "orbit", "arcs in R_1", near(a, *curve(S["a"], 1), (-12.0, 39)), (-6.6, 46.6)); label(a, "trajectory", "trajectory", near(a, A[0], A[2], (17.0, 42.5)), (9.2, 47.4))
        b = ax["b"]; label(b, r"plane $x=0$", "switching plane", (0.0, 42.0), (9.4, 47.2))
    fig_orbits(n, "fig_lorenz", [0.0], [(w, LETTER) for w in n], r"plane $x=0$", "L", [((-14.0, 7.8), r"$\mathcal{R}_1$, $\mathtt{L}$", BLUE), ((14.0, 7.8), r"$\mathcal{R}_2$, $\mathtt{R}$", ORANGE)], text, of_region,
               [(REGION[r], r"letter $\mathtt{%s}$" % c) for r, c in ((1, "L"), (2, "R"))], iy=2, labels=(r"$x$", r"$z$"), shift=(0, 0, 27.0), ylim=(3.0, 52.0), npts=300, bg=0.35, lws=(2.2, 2.1, 2.0, 1.8, 1.7, 1.6),
               heads={l: {1: (-11.0, 18.0), 2: (11.0, 18.0)} for l in "abcdef"})


# ------------------------------------------------------------------------------------------------ Chebyshev coefficients
def fig_decay():
    """decay of the Chebyshev coefficients: for each k the largest quotient over the coordinates and the pieces of a group"""
    from pws.orbits import integrate_orbit, build_problem

    def largest(prob, xb, pieces):
        A = np.abs(np.array([[xb[prob.ia(p, i, k)] for k in range(prob.m)] for p in pieces for i in range(prob.n)])); return np.max(A / A.max(axis=1, keepdims=True), axis=0)
    of = lambda prob, region=None: [prob.first_piece[j] + s for j, sg in enumerate(prob.segs) for s in range(sg["S"]) if region in (None, sg["region"])]
    fig, axs = plt.subplots(1, 3, figsize=(6.2, 4.3), sharey=True, sharex=True)
    d, prob, xb = load("F3"); series = [[(largest(prob, xb, of(prob, 1)), BLUE, r"segment in $\mathcal{R}_1$"), (largest(prob, xb, of(prob, 2)), ORANGE, r"segment in $\mathcal{R}_2$")]]
    d, prob, xb = load("D16"); series.append([(largest(prob, xb, of(prob)), GREEN, "all the segments")])
    d, prob, xb = load("LR"); S = MAKE["lorenz_relay"](scale=[Fr(s) for s in d["scale"]]); u0 = [float(v) / float(Fr(s)) for v, s in zip(d["start"], d["scale"])]
    p1, x0 = build_problem(S, integrate_orbit(S, u0, 2, d["T_guess"]), 96, S_list=[1, 1]); x1 = p1.newton(x0); one = largest(p1, x1, of(p1)); series.append([(largest(prob, xb, of(prob)), PURPLE, "16 pieces (proof)"), (one, RED, "one series per segment")])
    k = np.arange(51); ref = 2.0 ** (-k.astype(float))
    for ax, group, ti in zip(axs, series, (r"(a) $\Gamma_3$", r"(b) $\mathrm{D}_{16}$", r"(c) $\mathtt{LR}$")):
        ax.semilogy(k, ref, zorder=2, gid="2^-k", **LINE)
        for y, c, t in group:
            ax.semilogy(np.arange(len(y)), y, color=c, lw=MAIN, zorder=3, gid=t)
        ax.set_xlim(0, 50); ax.set_ylim(1e-25, 10); ax.set_yticks([1, 1e-5, 1e-10, 1e-15, 1e-20, 1e-25]); ax.set_xticks([0, 10, 20, 30, 40, 50]); ax.minorticks_off(); ax.set_xlabel(r"index $k$"); panel(ax, ti)
    axs[0].set_ylabel("size of the coefficients"); sel = np.arange(20, 60); a = np.array([max(abs(x1[p1.ia(p, i, k)]) for p in range(2) for i in range(3)) for k in range(96)])
    print("decay rate of the single series of LR: rho = %.3f" % np.exp(-np.polyfit(sel, np.log(a[sel]), 1)[0])); at = lambda s, j: (float(j), float(s[j]))
    ax, g = axs[0], series[0]; label(ax, r"$\mathcal{R}_1$", g[0][2], at(g[0][0], 15), (7.5, 1e-17), size=13); label(ax, r"$\mathcal{R}_2$", g[1][2], at(g[1][0], 30), (40.5, 1e-14), size=13); label(ax, "$2^{-k}$", "2^-k", at(ref, 27), (38.5, 1e-4), size=12)
    ax, g = axs[1], series[1]; label(ax, "all the\nsegments", g[0][2], at(g[0][0], 23), (13.2, 1e-18)); label(ax, "$2^{-k}$", "2^-k", at(ref, 30), (39.0, 1e-5), size=12)
    ax, g = axs[2], series[2]; label(ax, "16 pieces\n(proof)", g[0][2], at(g[0][0], 20), (11.8, 1e-21)); label(ax, "one series\nper segment", g[1][2], at(g[1][0], 30), (34.0, 9e-2)); label(ax, "$2^{-k}$", "2^-k", at(ref, 37), (40.5, 1e-15), size=12)
    legend(fig, [line(BLUE, r"segment in $\mathcal{R}_1$"), line(GREEN, "all the segments"), line(PURPLE, "16 pieces (proof)"), line(ORANGE, r"segment in $\mathcal{R}_2$"), line(REF, r"$2^{-k}$", lw=1.1, ls=DASH), line(RED, "one series per segment")], 3, w_pad=0.8); save(fig, "fig_decay")


# ------------------------------------------------------------------------------------------------ return map and exponents
def spiral_section(nret=40000):
    """numerical returns (u_2, u_3) of a trajectory to {u_1 = 1}, entering {u_1 > 1}, in the spiral regime"""
    sys.path.insert(0, os.path.join(CODE, "sim"))
    from exponents import circuit
    S = circuit(); z = np.array([1.3, 0.2, -0.5])
    for s in (1, -1):
        P, T, _, c = S.returns(s * z, 0, 1.0, 1, ttrans=3000.0, nret=nret, tmax=5e5)
        if c > 100:
            return P[:, 1:3]


def curve_coordinate(P):
    """position along the curve traced by the section points: angle about a centre, then length of the polygon"""
    q = np.column_stack([P[:, 0] / 0.23, P[:, 1] / 1.35]); c = np.array([0.10 / 0.23, -1.25 / 1.35])
    ang = lambda z: np.pi - np.mod(np.arctan2(z[:, 1] - c[1], z[:, 0] - c[0]) + 0.75 * np.pi, 2 * np.pi)
    a = ang(q); nb = 400; e = np.linspace(a.min(), a.max(), nb + 1); k = np.clip(np.digitize(a, e) - 1, 0, nb - 1)
    cen = np.array([[a[k == b].mean(), *q[k == b].mean(0)] for b in range(nb) if np.any(k == b)])
    L = np.concatenate([[0], np.cumsum(np.hypot(np.diff(cen[:, 1]), np.diff(cen[:, 2])))]); L /= L[-1]
    return lambda R: np.interp(ang(np.column_stack([R[:, 0] / 0.23, R[:, 1] / 1.35])), cen[:, 0], L)


def fig_returnmap():
    """the section points of a trajectory, the return map in the position along their curve, and three short orbits; the distance of
    all the periodic points from the curve is printed"""
    P = spiral_section(); fig, axs = plt.subplots(2, 1, figsize=(6.2, 6.0), gridspec_kw=dict(height_ratios=[1, 1.75])); c = TURN; pts = {}
    for f in sorted(os.listdir(RES)):
        if f.startswith("S"):
            d = json.load(open(os.path.join(RES, f)))
            if len(d["segs"]) <= 24:
                pts[f[1:-5]] = np.array([[w[1], w[2]] for w, g in zip(d["switching_points"], d["segs"]) if g["region"] == 3])
    pos = curve_coordinate(P); s = pos(P); o = np.argsort(s); G = P[o]; u = s[o]; left = u < 0.6
    turn = float(np.interp(c, *(lambda z: (z[np.argsort(z[:, 0]), 0], z[np.argsort(z[:, 0]), 1]))(np.column_stack([G[left, 0], u[left]]))))
    allp = np.concatenate(list(pts.values())); dist = np.array([np.min(np.hypot(P[:, 0] - q[0], P[:, 1] - q[1])) for q in allp]); f_ = s[1:][np.argsort(s[:-1])]; x_ = np.sort(s[:-1])
    err = np.concatenate([np.abs(np.roll(pos(q), -1) - np.interp(pos(q), x_, f_)) for q in pts.values()])
    print("orbits %d, periodic points %d, turning point %.4f, largest distance to a section point of the trajectory %.2g, largest error of the map %.2g" % (len(pts), len(allp), turn, dist.max(), err.max()))
    ax, bx = axs; ax.set_xlim(0.006, 0.290); ax.set_ylim(-2.05, -0.20); ax.set_xticks([0.05, 0.10, 0.15, 0.20, 0.25]); ax.set_yticks([-2.0, -1.5, -1.0, -0.5]); ax.set_xlabel(r"$u_2$"); ax.set_ylabel(r"$u_3$"); panel(ax, r"(a) returns to the plane $u_1=1$")
    bx.set_xlim(-0.05, 1.05); bx.set_ylim(-0.14, 1.14); tk = [0, 0.2, 0.4, 0.6, 0.8, 1]; bx.set_xticks(tk); bx.set_yticks(tk); bx.set_xlabel(r"position $s$ of a return"); bx.set_ylabel(r"next value of $s$"); panel(bx, "(b) the return map")
    returns = dict(ls="none", marker="o", ms=3.6, mew=0, rasterized=True, zorder=2)                 # the returns, in the colour of their letter
    for w, on, m in (("0", G[:, 0] < c, x_ < turn), ("1", G[:, 0] >= c, x_ >= turn)):
        kw = dict(returns, mfc=LETTER[w], mec=LETTER[w], gid="returns, letter " + w); ax.plot(G[on, 0], G[on, 1], **kw); bx.plot(x_[m], f_[m], **kw)
    ax.axvline(c, zorder=1, gid="turning point", **LINE); bx.plot([-0.2, 1.12], [-0.2, 1.12], color=GRAY, lw=1.1, zorder=1, gid="diagonal"); bx.axvline(turn, zorder=1, gid="turning point", **LINE)
    KIND = {"0111": dict(marker="o", ms=8.4, mfc=PURPLE), "01": dict(marker="s", ms=7.8, mfc=GREEN), "1": dict(marker="D", ms=7.4, mfc=RED)}; at = {}
    for w, kw in KIND.items():                                     # the points of three orbits in (a), and their paths in (b)
        q = pts[w]; t = pos(q); at[w] = (q, t, np.roll(t, -1)); ax.plot(q[:, 0], q[:, 1], ls="none", mec=WHITE, mew=1, zorder=6, gid="orbit " + w, **kw)
        for a, b in zip(*at[w][1:]) if len(q) > 1 else ():
            bx.plot([a, a, b], [a, b, b], color=kw["mfc"], lw=1.6, solid_joinstyle="miter", solid_capstyle="projecting", zorder=3, gid="path of " + w)
    dot(bx, at["1"][1][0], at["1"][2][0], "orbit 1", mec=WHITE, mew=1, zorder=6, **{k: v for k, v in KIND["1"].items()})
    q = {w: at[w][0][np.argsort(at[w][0][:, 0])] for w in at}; low = {w: v[np.argsort(v[:, 1])] for w, v in q.items()}           # from the left, and from below
    for w, z, p in (("0111", q["0111"][0], (0.077, -1.10)), ("01", q["01"][0], (0.118, -1.04)), ("1", q["1"][0], (0.210, -1.02)), ("0111", low["0111"][1], (0.212, -1.36)), ("01", low["01"][0], (0.208, -1.70))):
        label(ax, r"orbit $\mathtt{%s}$" % w, "orbit " + w, z, p)
    label(ax, "turning point", "turning point", (c, -1.86), (0.128, -1.86)); tag(ax, 0.060, -0.36, r"letter $\mathtt{0}$", color=LETTER["0"], size=12); tag(ax, 0.228, -0.36, r"letter $\mathtt{1}$", color=LETTER["1"], size=12)
    label(ax, "returns of a\ntrajectory", "returns, letter 0", near(ax, G[:, 0], G[:, 1], (0.028, -0.76)), (0.034, -1.47))
    tag(bx, 0.17, 1.075, r"letter $\mathtt{0}$", color=LETTER["0"], size=12); tag(bx, 0.70, 1.075, r"letter $\mathtt{1}$", color=LETTER["1"], size=12); label(bx, "turning point", "turning point", (turn, -0.075), (0.545, -0.075)); label(bx, "diagonal", "diagonal", (0.045, 0.045), (0.170, 0.030))
    label(bx, "return map", "returns, letter 0", near(bx, x_, f_, (0.095, 0.73)), (0.055, 0.945))
    label(bx, r"path of $\mathtt{0111}$", "path of 0111", (0.62, float(at["0111"][1].min())), (0.70, 0.030)); label(bx, r"path of $\mathtt{01}$", "path of 01", (0.62, float(at["01"][1].min())), (0.70, 0.345))
    legend(fig, [mark(KIND[w]["marker"], KIND[w]["mfc"], r"orbit $\mathtt{%s}$" % w, ms=KIND[w]["ms"], mew=0) for w in ("0111", "01", "1")] + [line(LETTER["0"], r"returns, letter $\mathtt{0}$", lw=3.6), line(PURPLE, r"path of $\mathtt{0111}$", lw=1.6), line(GREEN, r"path of $\mathtt{01}$", lw=1.6), line(GRAY, "diagonal", lw=1.1),
                 line(LETTER["1"], r"returns, letter $\mathtt{1}$", lw=3.6)], 4)
    for w in ("0111", "01"):                                       # the direction of the paths
        for a, b in zip(*at[w][1:]):
            for x, y in (([a, a], [a, b]), ([a, b], [b, b])):
                z = np.linspace(0, 1, 60); arrow(bx, x[0] + z * (x[1] - x[0]), y[0] + z * (y[1] - y[0]), 0.5 if w == "0111" else 0.62, KIND[w]["mfc"], size=13.5)
    save(fig, "fig_returnmap")


def fig_multipliers():
    """exponents of the orbits, one dot for each orbit, and sums over the periodic points of the return map (spiral regime)"""
    ex = json.load(open(os.path.join(ROOT, "verified_extra", "exponents.json"))); fig = plt.figure(figsize=(6.4, 5.8)); gs = fig.add_gridspec(2, 2, width_ratios=[1.12, 1]); axs = [fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]
    S, D = [], []
    for f in os.listdir(RES):
        if f[0] in "SD" and f != "D0.json":
            d = json.load(open(os.path.join(RES, f))); chi = float(np.log(abs(d["mu1"][0])) / d["period"])
            S.append((len(d["segs"]) // 2, chi)) if f[0] == "S" else D.append((int(f[1:-5]), chi))
    S.sort(); D.sort()

    def dots(ax, x, y, lam):
        """the exponents above and below the exponent of the attractor, in two colours"""
        x, y = np.array(x, float), np.array(y); ax.axhline(lam, color=RED, lw=1.5, ls=DASH, zorder=1, gid="lambda_1")
        for on, c, nm in ((y > lam, PURPLE, "larger"), (y < lam, GREEN, "smaller")):
            ax.plot(x[on], y[on], "o", ms=6.4, mfc=c, mec=c, mew=0, zorder=3, gid=nm)
    ax = axs[0]; ks = sorted({k for k, _ in S}); x, tick, pos_, sep = [], [], 0.0, []
    for k in ks:
        n = sum(q == k for q, _ in S); x += [pos_ + i for i in range(n)]; tick.append(pos_ + (n - 1) / 2); pos_ += n + 0.9; sep.append(pos_ - 0.95)
    y = [c for _, c in S]; lam = ex["spiral"]["lyap"][0]; dots(ax, x, y, lam); ax.set_xticks(tick); ax.set_xticklabels([str(k) for k in ks]); ax.set_xlim(-1.0, x[-1] + 1.0); ax.set_ylim(0.0385, 0.0905); ax.set_yticks([0.05, 0.06, 0.07, 0.08]); ax.tick_params(axis="x", length=0)
    for v in sep[:-1]:                                             # short lines at the frame between the groups
        for e in ((0, 0.045), (0.955, 1)): ax.plot([v, v], e, transform=ax.get_xaxis_transform(), color=GRAY, lw=0.9, zorder=0, gid="groups")
    ax.set_xlabel(r"number of returns $k$"); ax.set_ylabel(r"$\chi=\tau^{-1}\log|\mu_1|$"); panel(ax, "(a) the orbits of the spiral regime"); i9 = [i for i, (k, _) in enumerate(S) if k == 9]
    label(ax, r"orbit $\mathtt{1}$: $\chi=%.3f$" % y[0], "larger", (x[0], y[0]), (7.4, 0.0838)); label(ax, r"$\lambda_1$, exponent of the attractor", "lambda_1", (x[-10] + 0.5, lam), (x[-6] - 2.2, 0.0452))
    label(ax, "smaller than $\\lambda_1$:\nonly $k=9$", "smaller", (x[i9[0]], y[i9[0]]), (6.2, 0.0455)); label(ax, "one dot for\neach orbit", "larger", (x[i9[-1] + 3], y[i9[-1] + 3]), (x[i9[-1] + 2] + 1.4, 0.0752))
    ax = axs[1]; dx, dy, lam = [j for j, _ in D], [c for _, c in D], ex["dscroll"]["lyap"][0]; dots(ax, dx, dy, lam); ax.set_xticks(range(1, 17)); ax.set_xticklabels([str(j) if j % 2 else "" for j in range(1, 17)]); ax.set_xlim(0.2, 16.8); ax.set_ylim(0.110, 0.54); ax.set_yticks([0.2, 0.3, 0.4, 0.5]); ax.set_xlabel(r"number $j$ of the orbit $\mathrm{D}_j$"); ax.set_ylabel(r"$\chi$", rotation=0, ha="right", va="center"); panel(ax, "(b) the orbits of the double scroll")
    label(ax, r"$\lambda_1$", "lambda_1", (9.0, lam), (7.9, 0.402), size=13); label(ax, r"exponent of $\mathrm{D}_5$", "smaller", (5, dy[4]), (11.9, 0.150))
    ax = axs[2]; ax.axhline(1.0, zorder=1, gid="one", **LINE); Z = {}
    for r, c, nm in ((0, BLUE, "even"), (1, ORANGE, "odd")):
        z = [(q["k"], q["Gamma"]) for q in ex["spiral_sums"] if q["k"] % 2 == r]; Z[nm] = z; ax.plot(*zip(*z), color=c, lw=MAIN, zorder=3, gid=nm)
    ax.set_xticks(range(1, 13)); ax.set_xticklabels([str(k) if k % 2 == 0 else "" for k in range(1, 13)]); ax.set_xlim(0.2, 12.8); ax.set_ylim(-0.10, 1.84); ax.set_yticks([0, 0.5, 1.0, 1.5]); ax.set_xlabel(r"$k$"); ax.set_ylabel(r"$\Xi_k$", rotation=0, ha="right", va="center"); panel(ax, "(c) sums, spiral regime"); on = lambda nm, t: (t, float(np.interp(t, *zip(*Z[nm]))))
    label(ax, r"even $k$", "even", on("even", 4.4), (3.0, 1.66)); label(ax, r"odd $k$", "odd", on("odd", 3.6), (5.5, 0.42)); label(ax, "value 1", "one", (3.2, 1.0), (4.5, 0.745))
    legend(fig, [mark("o", PURPLE, r"exponent $\chi>\lambda_1$", ms=6.4, mew=0), line(BLUE, r"$\Xi_k$ for even $k$", lw=MAIN), line(RED, r"$\lambda_1$", lw=1.5, ls=DASH), mark("o", GREEN, r"exponent $\chi<\lambda_1$", ms=6.4, mew=0), line(ORANGE, r"$\Xi_k$ for odd $k$", lw=MAIN), line(REF, r"value $1$", lw=1.1, ls=DASH)], 3)
    save(fig, "fig_multipliers")


if __name__ == "__main__":
    allf = dict(unknowns=fig_unknowns, certificate=fig_certificate, filippov=fig_filippov, branches=fig_branches, decay=fig_decay, returnmap=fig_returnmap,
                spiral=fig_spiral, dscroll=fig_dscroll, lorenz=fig_lorenz, multipliers=fig_multipliers)
    for n in (sys.argv[1:] or list(allf)):
        r = allf[n](); print(n, r if r is not None else "done", flush=True)
