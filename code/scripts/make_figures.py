"""Figures of the paper, drawn from the stored certificates (results/NAME.json), in the style of pubstyle.py: simple plots in two or three colours.
The certified orbits are drawn from their Chebyshev series.  Numerical (not rigorous) data are used for the trajectories on the attractors, the return
map, the displacement in Figure 4(e) and the branches outside [0.79, 0.84].
Usage: python3 make_figures.py [NAME ...]   (names: unknowns certificate filippov branches decay returnmap spiral
dscroll lorenz multipliers)"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); ROOT = os.path.dirname(CODE)
sys.path.insert(0, CODE); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import numpy as np
from pubstyle import (INK, BLUE, RED, GREEN, ORANGE, PURPLE, GRAY, TRAJ, DASH, LINE, tint, panel, tag, label, near, dots, dot, bars, across, arrow, line, ref, mark, box, bar, legend)
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from numpy.polynomial import chebyshev as C
from pws.systems import filippov_glr, chua_spiral, chua_double_scroll, lorenz_relay
from pws.core import Problem

RES = os.path.join(ROOT, "results"); FIG = os.path.join(ROOT, "figs"); os.makedirs(FIG, exist_ok=True)
MAKE = {"filippov": filippov_glr, "chua_spiral": chua_spiral, "chua_double_scroll": chua_double_scroll, "lorenz_relay": lorenz_relay}
TURN = 0.17281                              # u_2 at the turning point of the return map of the spiral regime: letter 0 on its left, letter 1 on its right
ORBIT = {0: BLUE, 1: RED, 2: GREEN, 3: PURPLE}          # the orbits Gamma_0 to Gamma_3 of the Filippov system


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
    fig, ax = plt.subplots(figsize=(5.0, 3.35)); ax.set_xlim(-67, 24); ax.set_ylim(-20.6, 10.8); ax.axhline(0, zorder=1, gid="switching line", **LINE)
    P = [(X(a1)[i:i + 401], Y(a1)[i:i + 401]) for i in (0, 400, 800)] + [(X(a2), Y(a2))]     # three thirds of the first arc, and the second arc
    for i, (x, y) in enumerate(P):
        ax.plot(x, y, color=BLUE if i < 3 else RED, lw=1.3, solid_capstyle="butt", zorder=3, gid="piece %d" % (i + 1))
    q1, q2, J = (float(X(a1)[0]), 0.0), (float(X(a2)[0]), 0.0), [(float(P[i][0][-1]), float(P[i][1][-1])) for i in (0, 1)]; dot(ax, *q1, "switching points", ms=4.4); dot(ax, *q2, "switching points", ms=4.4)
    label(ax, "switching point\n" + r"$q_1(\theta_1)$", "switching points", q1, (13.2, 6.6)); label(ax, "switching point\n" + r"$q_2(\theta_2)$", "switching points", q2, (-55.0, 6.6)); label(ax, "switching line\n$H_1=H_2$", "switching line", (-61.0, 0.0), (-57.0, -5.2))
    for i, p, at in ((0, (4.2, -2.2), (15.2, -3.2)), (1, (1.6, -13.2), (13.0, -16.2)), (2, (-38.0, -11.2), (-50.5, -14.8)), (3, (-24.0, 5.4), (-12.0, 9.2))):
        label(ax, r"piece $\gamma^%d$" % (i + 1), "piece %d" % (i + 1), near(ax, *P[i], p), at)
    tag(ax, -20.0, 2.4, r"region $\mathcal{R}_2$, $\dot u=g^2(u)$"); tag(ax, -20.0, -4.4, r"region $\mathcal{R}_1$, $\dot u=g^1(u)$"); ax.set_xticks([]); ax.set_yticks([])
    legend(fig, [line(BLUE, r"segment in $\mathcal{R}_1$ ($\gamma^1$, $\gamma^2$, $\gamma^3$)", lw=1.3), mark(INK, "switching points", ms=4.4), ref("switching line"), line(RED, r"segment in $\mathcal{R}_2$ ($\gamma^4$)", lw=1.3), mark(INK, "two pieces join", ms=7, marker=(2, 2, 0), mew=1.1), mark(INK, "direction", ms=4.2, marker=">")], 3)
    across(ax, X(a1), Y(a1), 400, "joins"); across(ax, X(a1), Y(a1), 800, "joins")
    label(ax, "two pieces join", "joins", J, (-15.5, -10.6))
    for i, f in ((0, 0.66), (1, 0.30), (2, 0.50), (3, 0.36)):
        arrow(ax, *P[i], f, BLUE if i < 3 else RED, size=10)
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
    fig = plt.figure(figsize=(5.9, 3.6)); gs = fig.add_gridspec(2, 2, width_ratios=[1.75, 1], height_ratios=[1.5, 1]); axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
    for ax, boxes, arc, reg in ((axs[0], B[0], a1, 1), (axs[1], B[0], a1, 1), (axs[2], B[1], a2, 2)):
        for lo, hi, end in sorted(boxes, key=lambda b: b[2]):
            ax.add_patch(Rectangle(lo, *(hi - lo), fill=False, ec=ORANGE if end else GRAY, lw=1.0 if end else 0.7, zorder=4 if end else 3, gid="end boxes" if end else "boxes"))
        ax.axhline(1.0, zorder=2, gid="switching line", **LINE); ax.plot(arc[0], arc[1], color=BLUE, lw=1.2, zorder=5, gid="arc in R_%d" % reg)
        for q in (right, left): dot(ax, *q, "switching points")
        ax.set_xlabel(r"$u_1$"); ax.set_ylabel(r"$u_2$")
    axs[0].set_xlim(-54, 10.5); axs[0].set_ylim(-21.0, 4.0); axs[1].set_xlim(0.6, 6.4); axs[1].set_ylim(-5.4, 3.2); axs[2].set_xlim(-53, 8); axs[2].set_ylim(0.80, 2.30)
    axs[0].set_xticks([-50, -40, -30, -20, -10, 0]); axs[0].set_yticks([-20, -15, -10, -5, 0]); axs[1].set_xticks([1, 2, 3, 4, 5, 6]); axs[1].set_yticks([-4, -2, 0, 2]); axs[2].set_yticks([1.0, 1.5, 2.0])
    panel(axs[0], r"(a) the arc in $\mathcal{R}_1$"); panel(axs[1], "(b) magnification"); panel(axs[2], r"(c) the arc in $\mathcal{R}_2$")
    legend(fig, [line(BLUE, r"orbit $\Gamma_1$", lw=1.2), box("none", GRAY, "box on one side of the line", lw=0.7), box("none", ORANGE, "box at an end of an arc", lw=1.0), mark(INK, "switching points", ms=3.4), ref(r"line $u_2=1$")], 3, h_pad=0.4)
    at = lambda b, u, v: (b[0][0] + u * (b[1][0] - b[0][0]), b[0][1] + v * (b[1][1] - b[0][1]))                   # a point of a box
    E1 = [b for b in B[0] if b[2]]; I1 = [b for b in B[0] if not b[2]]; E2 = [b for b in B[1] if b[2]]; I2 = [b for b in B[1] if not b[2]]; ax = axs[0]
    label(ax, "box at an end of the arc", "end boxes", at(E1[-1], 1, 0.60), (-20.5, -2.4)); label(ax, "box below the line", "boxes", at(I1[-1], 0.90, 1), (-17.0, -6.4)); label(ax, r"orbit $\Gamma_1$", "arc in R_1", near(ax, *a1, (-12.0, -17.8)), (-14.5, -11.6))
    ax = axs[1]; label(ax, r"$(\theta_1^+,1)$", "switching points", right, (1.55, -0.7)); label(ax, r"line $u_2=1$", "switching line", (5.7, 1.0), (5.20, 2.36)); label(ax, r"orbit $\Gamma_1$", "arc in R_1", near(ax, *a1, (4.85, -4.1)), (2.30, -4.4))
    ax = axs[2]; label(ax, "box at an end of the arc", "end boxes", at(E2[0], 1, 0.36), (-25.0, 1.28)); label(ax, "box above the line", "boxes", at(I2[2], 0.30, 0), (-17.0, 1.60)); label(ax, r"orbit $\Gamma_1$", "arc in R_2", near(ax, *a2, (-36.0, 1.68)), (-44.6, 2.02))
    save(fig, "fig_certificate"); return [len(b) for b in B]


# ------------------------------------------------------------------------------------------------ the Filippov system
def fig_filippov():
    """the four proved orbits, each one with the next larger one, the sliding part of Gamma_0, and the displacement of the
    first-return map (numerical)"""
    import filippov_flow as ff
    names = {1: "F1", 2: "F2", 3: "F3"}; data = {k: segments(nm, npts=900) for k, nm in names.items()}
    g0 = json.load(open(os.path.join(RES, "G0.json"))); low, up = series_points(g0["xbar_hex"], g0["m"], [1.0, 0.3], (1, 1), npts=900); land = g0["landing"][0]
    fig = plt.figure(figsize=(6.0, 3.6)); gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.02]); axs = [fig.add_subplot(gs[0, j]) for j in range(3)] + [fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1:])]; LW = 1.2

    def orbit(ax, k):
        for g in (low, up, np.array([[land, ff.XR], [1.0, 1.0]])) if k == 0 else [p for _, p in data[k][1]]:
            ax.plot(g[0], g[1], color=ORBIT[k], lw=LW, solid_capstyle="round", zorder=5 - k, gid="Gamma_%d" % k)
    for ax, l, big in ((axs[0], "a", 1), (axs[2], "c", 2), (axs[3], "d", 3)):
        orbit(ax, big); orbit(ax, big - 1); x, y = np.concatenate([p for _, p in data[big][1]], axis=1); pad_limits(ax, x, y, frac=0.09); panel(ax, r"(%s) $\Gamma_%d$ and $\Gamma_%d$" % (l, big - 1, big))
    ax = axs[1]; ax.set_xlim(-0.75, 2.30); ax.set_ylim(0.899, 1.092); orbit(ax, 0); dot(ax, land, 1.0, "landing point", ms=4.2); dot(ax, ff.XR, 1.0, "fold point", ms=3.8, open_=True); panel(ax, r"(b) sliding part of $\Gamma_0$")
    for ax, w in ((axs[0], 2.4), (axs[1], 3.6)): ax.plot([ff.XL, ff.XR], [1.0, 1.0], color=ORANGE, lw=w, solid_capstyle="butt", zorder=2, gid="sliding segment")
    axs[0].set_xticks([-40, -20, 0]); axs[0].set_yticks([-15, -10, -5, 0]); axs[1].set_xticks([0, 1, 2]); axs[1].set_yticks([0.9, 0.95, 1.0, 1.05]); axs[2].set_xticks([-200, -100, 0]); axs[2].set_yticks([-100, -50, 0]); axs[3].set_xticks([-1600, -800, 0]); axs[3].set_yticks([-600, -400, -200, 0])
    for ax in axs[:4]:
        ax.axhline(1.0, zorder=1, gid="switching line", **LINE); ax.set_xlabel(r"$u_1$"); ax.set_ylabel(r"$u_2$")
    # (e) displacement of the return map: full dots at the stable orbits, circles at the unstable ones
    ax = axs[4]; x = np.logspace(np.log10(20.0), np.log10(3000.0), 900); D = (np.abs(np.array([ff.first_return(-v)[0] for v in x])) - x) / x
    ax.set_xscale("log"); ax.set_xlim(27.0, 2900.0); ax.set_ylim(-0.21, 0.21); ax.axhline(0.0, zorder=1, gid="zero", **LINE); ax.plot(x, D, color=INK, lw=1.0, zorder=2, gid="displacement")
    for k, z in enumerate([-g0["q1"][0]] + [-min(q[0] for q in data[k][0]["switching_points"]) for k in names]):
        dot(ax, z, 0.0, "zero of Gamma_%d" % k, color=ORBIT[k], ms=4.6, open_=bool(k % 2))
    tk = [30, 50, 100, 200, 500, 1000, 2000]; ax.set_xticks(tk); ax.set_xticklabels([str(t) for t in tk]); ax.minorticks_off(); ax.set_yticks([-0.2, -0.1, 0, 0.1, 0.2]); ax.set_xlabel(r"$|\theta|$"); ax.set_ylabel(r"$(|P(\theta)|-|\theta|)\,/\,|\theta|$"); panel(ax, "(e) displacement of the return map")
    legend(fig, [line(ORBIT[k], r"$\Gamma_%d$ (%s)" % (k, "unstable" if k % 2 else "stable"), lw=LW) for k in range(4)] + [line(ORANGE, "sliding segment", lw=2.4), line(INK, "displacement", lw=1.0), ref(r"$u_2=1$, or zero")], 4, w_pad=0.7, h_pad=0.6)
    both = lambda k: np.concatenate([p for _, p in data[k][1]], axis=1); G = r"$\Gamma_%d$"
    for ax, k, p, at in ((axs[0], 1, (-38, -11), (-47.5, -14.5)), (axs[2], 2, (-205, -60), (-246, -84)), (axs[2], 1, (-28, -17), (-62, -44)), (axs[3], 3, (-1430, -420), (-1700, -570)), (axs[3], 2, (-150, -90), (-430, -280))): label(ax, G % k, "Gamma_%d" % k, near(ax, *both(k), p), at, size=10)
    ax = axs[0]; label(ax, G % 0, "Gamma_0", near(ax, *low, (-27.0, -8.0)), (-16.5, -7.4), size=10)
    ax = axs[1]; label(ax, "landing point", "landing point", (land, 1.0), (0.96, 1.0670)); label(ax, "fold point", "fold point", (ff.XR, 1.0), (1.64, 1.0320)); label(ax, "sliding\nsegment", "sliding segment", (-0.18, 1.0), (-0.12, 0.9580)); label(ax, G % 0, "Gamma_0", near(ax, *low[:, :300], (1.31, 0.931)), (0.72, 0.9240), size=10)
    ax = axs[4]; label(ax, "displacement", "displacement", near(ax, x, D, (126.0, 0.147)), (224.0, 0.161))
    for k, at in ((0, (32.5, -0.110)), (1, (62.0, -0.110)), (2, (385.0, 0.100)), (3, (1420.0, 0.110))): z = [c for c in ax.lines if c.get_gid() == "zero of Gamma_%d" % k][0]; label(ax, G % k, "zero of Gamma_%d" % k, (float(z.get_xdata()[0]), 0.0), at, size=10)
    save(fig, "fig_filippov")


def enclosures(steps, n=100):
    """the proved enclosures of the multiplier over the steps of a branch, as an area with steps: on each of n parts of [0.79, 0.84] the smallest and
    the largest bound of all the steps that meet this part"""
    e = np.linspace(0.79, 0.84, n + 1); a, b = (np.array([float(Fr(s[k])) for s in steps]) for k in ("lo", "hi")); L, H = (np.array([s["mu"][k] for s in steps]) for k in (0, 1)); out = []
    for u, v in zip(e[:-1], e[1:]):
        on = (a < v) & (b > u); out.append((L[on].min(), H[on].max()))
    return e, *np.array(out).T


def fig_branches():
    """the four orbits as functions of beta: proved on [0.79, 0.84] (solid), numerical outside (dashed)"""
    num = json.load(open(os.path.join(ROOT, "data", "branches_numerical.json"))); C_ = np.array(num["curve"]); folds = np.array(num["folds"]); sl = np.array(num["sliding"])
    fig, axs = plt.subplots(1, 2, figsize=(6.0, 2.95)); thin = dict(lw=1.0, ls=(0, (2.6, 1.5)), zorder=3); v3, v1, v0 = folds[:, 1]           # the folds, where two orbits meet, in the order of decreasing |theta|
    parts = [(C_[C_[:, 0] >= v3], 3), (C_[(C_[:, 0] <= v3) & (C_[:, 0] >= v1)], 2), (C_[(C_[:, 0] <= v1) & (C_[:, 0] >= v0)], 1), (C_[C_[:, 0] <= v0], 0)]
    ends = {3: [folds[0]], 2: [folds[0], folds[1]], 1: [folds[1], folds[2]], 0: [folds[2]]}
    for z, i in parts:
        z = np.vstack([z] + [[[f[1], f[0], 1.0]] for f in ends[i]] + ([] if i else [np.column_stack([sl[:, 1], sl[:, 0], 0 * sl[:, 0]])])); z = z[np.argsort(z[:, 0])]
        for side in (z[:, 1] <= 0.7902, z[:, 1] >= 0.8398):
            if side.sum() > 1:
                axs[0].plot(z[side, 1], z[side, 0], color=ORBIT[i], gid="Gamma_%d, numerical" % i, **thin)
                if i: axs[1].plot(z[side, 1], z[side, 2], color=ORBIT[i], gid="Gamma_%d, numerical" % i, **thin)
    for i in range(4):
        b = json.load(open(os.path.join(ROOT, "verified_extra", "branch_G%d.json" % i)))
        t = np.array([0.5 * (float(Fr(s["lo"])) + float(Fr(s["hi"]))) for s in b["steps"]]); q = np.array([-0.5 * (s["q"][1][0] + s["q"][1][1]) for s in b["steps"]])
        axs[0].plot(t, q, color=ORBIT[i], lw=1.5, solid_capstyle="butt", zorder=4, gid="Gamma_%d, proved" % i)
        if i: e, L, H = enclosures(b["steps"]); axs[1].stairs(H, e, baseline=L, fill=True, facecolor=tint(ORBIT[i], 0.5), edgecolor=ORBIT[i], lw=0.6, zorder=4 + 0.1 * i, gid="Gamma_%d, proved" % i)
    for be, v in folds: dot(axs[0], be, v, "folds", ms=3.8); dot(axs[1], be, 1.0, "folds", ms=3.8)
    for ax in axs: ax.set_xlim(0.772, 0.870); ax.set_xticks([0.78, 0.80, 0.82, 0.84, 0.86]); ax.set_xlabel(r"$\beta$")
    ax = axs[0]; ax.set_yscale("log"); ax.set_ylim(14.0, 5500); tk = [30, 100, 300, 1000, 3000]; ax.set_yticks(tk); ax.set_yticklabels([str(v) for v in tk]); ax.minorticks_off(); ax.set_ylabel(r"$|\theta^{-}|$"); panel(ax, "(a) the four periodic orbits")
    ax = axs[1]; ax.axhline(1.0, zorder=2, gid="mu=1", **LINE); ax.set_ylim(0.74, 1.66); ax.set_yticks([0.8, 1.0, 1.2, 1.4, 1.6]); ax.set_ylabel(r"$\mu$"); panel(ax, r"(b) the multipliers of $\Gamma_1$, $\Gamma_2$, $\Gamma_3$")
    legend(fig, [line(ORBIT[i], r"$\Gamma_%d$ (%s)" % (i, "unstable" if i % 2 else "stable"), lw=1.5) for i in range(4)] + [line(INK, "proved", lw=1.5), line(INK, "numerical", **{k: thin[k] for k in ("lw", "ls")}), mark(INK, "folds", ms=3.8), ref(r"$\mu=1$")], 4)
    edge = lambda i, be, side: (be, float((lambda d: (d.values if side else d.baseline)[int(np.searchsorted(d.edges, be)) - 1])([p for p in axs[1].patches if p.get_gid() == "Gamma_%d, proved" % i][0].get_data())))
    on = lambda i, be: (be, float((lambda c: np.interp(be, c.get_xdata(), c.get_ydata()))([c for c in axs[0].lines if c.get_gid() == "Gamma_%d, proved" % i][0]))); G = r"$\Gamma_%d$"
    for i, be, at in ((3, 0.806, (0.806, 1180)), (2, 0.826, (0.820, 430)), (1, 0.812, (0.818, 105)), (0, 0.832, (0.826, 21.5))): label(axs[0], G % i, "Gamma_%d, proved" % i, on(i, be), at, size=10)
    label(axs[0], "fold", "folds", tuple(folds[0][:2]), (0.8600, 340)); label(axs[0], "fold", "folds", tuple(folds[1][:2]), (0.7795, 175)); label(axs[0], "fold", "folds", tuple(folds[2][:2]), (0.8600, 62))
    label(axs[1], G % 1, "Gamma_1, proved", edge(1, 0.8152, 1), (0.8080, 1.560), size=10); label(axs[1], G % 3, "Gamma_3, proved", edge(3, 0.8252, 0), (0.8180, 1.150), size=10); label(axs[1], G % 2, "Gamma_2, proved", edge(2, 0.8202, 1), (0.8280, 0.915), size=10); label(axs[1], r"$\mu=1$", "mu=1", (0.7775, 1.0), (0.7800, 1.120))
    save(fig, "fig_branches")


# ------------------------------------------------------------------------------------------------ Chua's circuit and the Lorenz system with a relay
def attractor(kind):
    """a numerical trajectory on the attractor (tolerances 1e-10), in steps of equal length of time; used only as a background"""
    from scipy.integrate import solve_ivp
    t_skip, t_rec, dt = dict(S=(500.0, 220.0, 0.02), D=(500.0, 220.0, 0.02), L=(50.0, 60.0, 0.005))[kind]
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
        u0 = [1.0, 2.0, 20.0]
    st = dict(method="DOP853", rtol=1e-10, atol=1e-10, max_step=0.02)
    s1 = solve_ivp(f, (0, t_skip), u0, **st); y = solve_ivp(f, (0, t_rec), s1.y[:, -1], t_eval=np.arange(0, t_rec, dt), **st).y
    return -y if kind == "S" and np.mean(y[0]) < 0 else y


def fig_orbits(names, fname, titles, kind, planes, plane, colour, text, ix=0, iy=1, labels=(r"$u_1$", r"$u_2$"), shift=(0, 0, 0), npts=1200, lws=(1.1,) * 6, ylim=None, own=None, xticks=None, yticks=None):
    """six orbits over a trajectory on the attractor; text writes the words on the panels; own: the vertical scale of the first panel, if it has one of its own"""
    fig, axs = plt.subplots(2, 3, figsize=(6.0, 3.45), sharex=True, sharey=not own); axs = axs.ravel(); A = attractor(kind); xs = [A[ix]]
    for ax, nm, l, ti, lw in zip(axs, names, "abcdef", titles, lws):
        ax.plot(A[ix], A[iy], color=TRAJ, lw=0.25, zorder=1, gid="trajectory")
        for reg, p in segments(nm, npts=npts)[1]:
            x, y = p[ix] + shift[ix], p[iy] + shift[iy]; ax.plot(x, y, color=colour, lw=lw, solid_capstyle="round", zorder=3, gid="arcs in R_%d" % reg); xs.append(x)
        for s in planes: ax.axvline(s, zorder=2, gid="switching plane", **LINE)
        panel(ax, "(%s) %s" % (l, ti))
    x = np.concatenate(xs); axs[0].set_xlim(x.min() - 0.07 * np.ptp(x), x.max() + 0.07 * np.ptp(x))
    for ax in axs: ax.set_ylim(*ylim)
    if own: axs[0].set_ylim(*own)
    if xticks: axs[0].set_xticks(xticks)
    if yticks: [ax.set_yticks(yticks) for ax in (axs[1:] if own else axs)]
    for ax in axs[3:]: ax.set_xlabel(labels[0])
    for ax in axs[::3]: ax.set_ylabel(labels[1])
    legend(fig, [line(colour, "periodic orbit"), line(TRAJ, "trajectory on the attractor", lw=0.6), ref(plane)], w_pad=0.6, h_pad=0.6, columnspacing=2.4); text(axs, A, lambda ax, reg: np.hstack([np.array(c.get_data()) for c in ax.lines if c.get_gid() == "arcs in R_%d" % reg])); save(fig, fname)


def fig_spiral():
    n = ["1", "01", "0111", "01010111", "010101010111", "0101111111011111"]

    def text(ax, A, arc):
        a = ax[0]; label(a, "trajectory", "trajectory", near(a, A[0], A[1], (0.22, 0.16)), (0.42, 0.405)); label(a, "periodic\norbit", "arcs in R_3", near(a, *arc(a, 3), (1.75, -0.09)), (1.46, 0.06))
        label(ax[1], "$u_1=1$", "switching plane", (1.0, 0.420), (0.42, 0.420))
    fig_orbits(["S" + w for w in n], "fig_spiral", [r"$\mathtt{%s}$" % w for w in n], "S", [1.0], r"plane $u_1=1$", BLUE, text, lws=(1.2, 1.2, 1.1, 0.9, 0.8, 0.7), ylim=(-0.42, 0.48), xticks=[0, 1, 2], yticks=[-0.3, 0, 0.3])


def fig_dscroll():
    n = [0, 1, 3, 5, 9, 16]

    def text(ax, A, arc):
        a = ax[0]; label(a, "periodic\norbit", "arcs in R_1", near(a, *arc(a, 1), (-2.2, 0.31)), (-2.05, 0.97)); b = ax[1]; label(b, "trajectory", "trajectory", near(b, A[0], A[1], (-1.62, 0.26)), (-1.75, 0.503))
        label(ax[2], r"$u_1\!=\!{-}1$", "switching plane", (-1.0, 0.503), (-2.24, 0.503)); label(ax[2], r"$u_1\!=\!1$", "switching plane", (1.0, 0.503), (2.20, 0.503))
    fig_orbits(["D%d" % j for j in n], "fig_dscroll", [r"$\mathrm{D}_{%d}$" % j for j in n], "D", [-1.0, 1.0], r"planes $u_1=\pm1$", RED, text, lws=(1.2, 1.2, 1.1, 1.0, 0.9, 0.8), ylim=(-0.46, 0.612), own=(-1.00, 1.33), xticks=[-2, 0, 2], yticks=[-0.3, 0, 0.3])


def fig_lorenz():
    n = ["LR", "LLR", "LLRR", "LLRLR", "LLLRRR", "LLRLRR"]

    def text(ax, A, arc):
        a = ax[0]; label(a, "periodic orbit", "arcs in R_1", near(a, *arc(a, 1), (-12.0, 39)), (-9.5, 48.1))
        label(a, "trajectory", "trajectory", near(a, A[0], A[2], (16.2, 43.6)), (10.6, 48.1)); label(ax[1], r"plane $x=0$", "switching plane", (0.0, 46.5), (10.6, 48.1))
    fig_orbits(n, "fig_lorenz", [r"$\mathtt{%s}$" % w for w in n], "L", [0.0], r"plane $x=0$", GREEN, text, iy=2, labels=(r"$x$", r"$z$"), shift=(0, 0, 27.0), npts=300, lws=(1.2, 1.2, 1.1, 1.0, 1.0, 0.9), ylim=(4.0, 53.0), xticks=[-10, 0, 10], yticks=[10, 20, 30, 40])


# ------------------------------------------------------------------------------------------------ Chebyshev coefficients
def fig_decay():
    """decay of the Chebyshev coefficients: for each k the largest quotient over the coordinates and the pieces of a group"""
    from pws.orbits import integrate_orbit, build_problem

    def largest(prob, xb, pieces):
        A = np.abs(np.array([[xb[prob.ia(p, i, k)] for k in range(prob.m)] for p in pieces for i in range(prob.n)])); return np.max(A / A.max(axis=1, keepdims=True), axis=0)
    of = lambda prob, region=None: [prob.first_piece[j] + s for j, sg in enumerate(prob.segs) for s in range(sg["S"]) if region in (None, sg["region"])]
    fig, axs = plt.subplots(1, 3, figsize=(6.0, 2.65), sharey=True, sharex=True)
    d, prob, xb = load("F3"); series = [[(largest(prob, xb, of(prob, 1)), BLUE, r"segment in $\mathcal{R}_1$"), (largest(prob, xb, of(prob, 2)), RED, r"segment in $\mathcal{R}_2$")]]
    d, prob, xb = load("D16"); series.append([(largest(prob, xb, of(prob)), GREEN, "all the segments")])
    d, prob, xb = load("LR"); S = MAKE["lorenz_relay"](scale=[Fr(s) for s in d["scale"]]); u0 = [float(v) / float(Fr(s)) for v, s in zip(d["start"], d["scale"])]
    p1, x0 = build_problem(S, integrate_orbit(S, u0, 2, d["T_guess"]), 96, S_list=[1, 1]); x1 = p1.newton(x0); one = largest(p1, x1, of(p1)); series.append([(largest(prob, xb, of(prob)), PURPLE, "16 pieces (proof)"), (one, ORANGE, "one series per segment")])
    k = np.arange(51); ref_ = 2.0 ** (-k.astype(float))
    for ax, group, ti in zip(axs, series, (r"(a) $\Gamma_3$", r"(b) $\mathrm{D}_{16}$", r"(c) $\mathtt{LR}$")):
        ax.set_yscale("log"); ax.plot(k, ref_, zorder=2, gid="2^-k", **LINE)
        for y, c, t in group: dots(ax, np.arange(len(y)), y, c, t, ms=2.6)                                 # one dot for each coefficient
        ax.set_xlim(-1.5, 51); ax.set_ylim(1e-25, 3e2); ax.set_yticks([1, 1e-5, 1e-10, 1e-15, 1e-20, 1e-25]); ax.set_xticks([0, 10, 20, 30, 40, 50]); ax.minorticks_off(); ax.set_xlabel(r"index $k$"); panel(ax, ti)
    axs[0].set_ylabel("size of the coefficients"); sel = np.arange(20, 60); a = np.array([max(abs(x1[p1.ia(p, i, k)]) for p in range(2) for i in range(3)) for k in range(96)])
    print("decay rate of the single series of LR: rho = %.3f" % np.exp(-np.polyfit(sel, np.log(a[sel]), 1)[0])); E = [mark(c, t, ms=3.0) for g in series for _, c, t in g]
    at = lambda s, j: (float(j), float(s[j]))
    legend(fig, [E[0], E[2], E[3], E[1], ref(r"$2^{-k}$"), E[4]], 3, w_pad=0.5); g = [q for w in series for q in w]; a, b, c_ = axs
    label(a, r"$\mathcal{R}_1$", g[0][2], at(g[0][0], 15), (6.0, 1e-17), size=10); label(a, r"$\mathcal{R}_2$", g[1][2], at(g[1][0], 30), (41.5, 1e-14), size=10); label(a, "$2^{-k}$", "2^-k", at(ref_, 27), (39.0, 1e-4), size=9.6)
    label(b, "all the\nsegments", g[2][2], at(g[2][0], 23), (10.2, 1e-18)); label(b, "$2^{-k}$", "2^-k", at(ref_, 30), (39.0, 1e-5), size=9.6); label(c_, "16 pieces", g[3][2], at(g[3][0], 20), (10.5, 1e-21)); label(c_, "one series\nper segment", g[4][2], at(g[4][0], 31), (36.5, 2e-1)); label(c_, "$2^{-k}$", "2^-k", at(ref_, 37), (41.5, 1e-16), size=9.6)
    save(fig, "fig_decay")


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
    """the section points of a trajectory, the return map in the position along their curve, and the orbit 0111; the distance of all the periodic
    points from the curve is printed"""
    P = spiral_section(); fig, axs = plt.subplots(1, 2, figsize=(6.0, 2.95)); c = TURN; pts = {}; SHOWN = 400
    for f in sorted(os.listdir(RES)):
        if f.startswith("S"):
            d = json.load(open(os.path.join(RES, f)))
            if len(d["segs"]) <= 24: pts[f[1:-5]] = np.array([[w[1], w[2]] for w, g in zip(d["switching_points"], d["segs"]) if g["region"] == 3])
    pos = curve_coordinate(P); s = pos(P); o = np.argsort(s); G_ = P[o]; u = s[o]; left = u < 0.6
    turn = float(np.interp(c, *(lambda z: (z[np.argsort(z[:, 0]), 0], z[np.argsort(z[:, 0]), 1]))(np.column_stack([G_[left, 0], u[left]]))))
    allp = np.concatenate(list(pts.values())); dist = np.array([np.min(np.hypot(P[:, 0] - q[0], P[:, 1] - q[1])) for q in allp]); f_ = s[1:][np.argsort(s[:-1])]; x_ = np.sort(s[:-1])
    err = np.concatenate([np.abs(np.roll(pos(q), -1) - np.interp(pos(q), x_, f_)) for q in pts.values()])
    print("orbits %d, periodic points %d, turning point %.4f, largest distance to a section point of the trajectory %.2g, largest error of the map %.2g" % (len(pts), len(allp), turn, dist.max(), err.max()))
    ax, bx = axs; ax.set_xlim(0.006, 0.276); ax.set_ylim(-2.0, -0.38); ax.set_xticks([0.05, 0.10, 0.15, 0.20, 0.25]); ax.set_yticks([-2.0, -1.5, -1.0, -0.5]); ax.set_xlabel(r"$u_2$"); ax.set_ylabel(r"$u_3$"); panel(ax, r"(a) returns to the plane $u_1=1$")
    bx.set_xlim(-0.05, 1.05); bx.set_ylim(-0.05, 1.07); tk = [0, 0.2, 0.4, 0.6, 0.8, 1]; bx.set_xticks(tk); bx.set_yticks(tk); bx.set_xlabel(r"position $s$ of a return"); bx.set_ylabel(r"next value of $s$"); panel(bx, "(b) the return map")
    dots(ax, P[:SHOWN, 0], P[:SHOWN, 1], BLUE, "returns"); dots(bx, s[:SHOWN], s[1:SHOWN + 1], BLUE, "returns")                                   # one dot for each of the first returns
    ax.axvline(c, zorder=1, gid="turning point", **LINE); bx.axvline(turn, zorder=1, gid="turning point", **LINE); bx.plot([-0.2, 1.12], [-0.2, 1.12], color=GRAY, lw=0.7, zorder=1, gid="diagonal")
    q = pts["0111"]; t = pos(q); dots(ax, q[:, 0], q[:, 1], RED, "orbit 0111", ms=4.4, z=6)                                                            # the points of one orbit, and its path over the diagonal
    for a, b in zip(t, np.roll(t, -1)): bx.plot([a, a, b], [a, b, b], color=RED, lw=1.0, solid_joinstyle="miter", solid_capstyle="projecting", zorder=4, gid="path of 0111")
    legend(fig, [mark(BLUE, "returns of a trajectory", ms=2.2), line(RED, r"orbit $\mathtt{0111}$", lw=1.0, marker="o", ms=4.4, mew=0), line(GRAY, "diagonal", lw=0.7), ref("turning point")]); i = np.argsort(s[:SHOWN])
    label(ax, "returns of a\ntrajectory", "returns", near(ax, P[:SHOWN, 0], P[:SHOWN, 1], (0.030, -0.76)), (0.056, -1.36)); label(ax, r"orbit $\mathtt{0111}$", "orbit 0111", tuple(q[np.argsort(q[:, 1])][1]), (0.207, -1.13)); label(ax, "turning\npoint", "turning point", (c, -1.78), (0.128, -1.78))
    label(bx, "return\nmap", "returns", near(bx, s[:SHOWN], s[1:SHOWN + 1], (0.100, 0.73)), (0.060, 0.935)); label(bx, "diagonal", "diagonal", (0.060, 0.060), (0.235, 0.016)); label(bx, r"path of $\mathtt{0111}$", "path of 0111", (0.62, float(t.min())), (0.66, 0.245)); label(bx, "turning point", "turning point", (turn, 0.016), (0.600, 0.016))
    save(fig, "fig_returnmap")


def fig_multipliers():
    """exponents of the orbits, one dot for each orbit, and sums over the periodic points of the return map (spiral regime)"""
    ex = json.load(open(os.path.join(ROOT, "verified_extra", "exponents.json"))); fig = plt.figure(figsize=(6.0, 3.65)); gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1]); axs = [fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]
    S, D = [], []
    for f in os.listdir(RES):
        if f[0] in "SD" and f != "D0.json":
            d = json.load(open(os.path.join(RES, f))); chi = float(np.log(abs(d["mu1"][0])) / d["period"])
            S.append((len(d["segs"]) // 2, chi)) if f[0] == "S" else D.append((int(f[1:-5]), chi))
    S.sort(); D.sort(); LAM = dict(color=RED, lw=1.0, ls=DASH, zorder=1)
    ax = axs[0]; ks = sorted({k for k, _ in S}); x, tick, pos_ = [], [], 0.0
    for k in ks: n = sum(q == k for q, _ in S); x += [pos_ + i for i in range(n)]; tick.append(pos_ + (n - 1) / 2); pos_ += n + 1.1
    dots(ax, x, [c for _, c in S], BLUE, "exponents", ms=3.6); ax.axhline(ex["spiral"]["lyap"][0], gid="lambda_1", **LAM); ax.set_xticks(tick); ax.set_xticklabels([str(k) for k in ks]); ax.set_xlim(-1.0, x[-1] + 1.0); ax.set_ylim(0.042, 0.088); ax.set_yticks([0.05, 0.06, 0.07, 0.08]); ax.tick_params(axis="x", length=0)
    ax.set_xlabel(r"number of returns $k$"); ax.set_ylabel(r"exponent $\chi$"); panel(ax, "(a) the orbits of the spiral regime")
    ax = axs[1]; dots(ax, [j for j, _ in D], [c for _, c in D], BLUE, "exponents", ms=3.6); ax.axhline(ex["dscroll"]["lyap"][0], gid="lambda_1", **LAM); ax.set_xticks(range(1, 17)); ax.set_xticklabels([str(j) if j % 2 else "" for j in range(1, 17)]); ax.set_xlim(0.2, 16.8); ax.set_ylim(0.125, 0.52); ax.set_yticks([0.2, 0.3, 0.4, 0.5]); ax.set_xlabel(r"number $j$ of the orbit $\mathrm{D}_j$"); ax.set_ylabel(r"exponent $\chi$"); panel(ax, "(b) the orbits of the double scroll")
    ax = axs[2]; z = [(q["k"], q["Gamma"]) for q in ex["spiral_sums"]]; bars(ax, *zip(*z), GREEN, "sums"); ax.axhline(1.0, zorder=1, gid="one", **LINE); ax.set_xticks(range(1, 13)); ax.set_xticklabels([str(k) if k % 2 == 0 else "" for k in range(1, 13)]); ax.set_xlim(0.2, 12.8); ax.set_ylim(0, 1.62); ax.set_yticks([0, 0.5, 1.0, 1.5]); ax.set_xlabel(r"number of returns $k$"); ax.set_ylabel(r"$\Xi_k$", rotation=0, ha="right", va="center"); panel(ax, "(c) sums, spiral regime")
    legend(fig, [mark(BLUE, r"exponent $\chi$ of an orbit"), line(RED, r"$\lambda_1$ of the attractor", lw=1.0, ls=DASH), bar(GREEN, r"sum $\Xi_k$"), ref("value one")], h_pad=0.4); S9 = [(u, c) for u, (k, c) in zip(x, S) if k == 9]; gap = S9[0][0] - 1.0; lam = ex["spiral"]["lyap"][0], ex["dscroll"]["lyap"][0]
    a, b, c_ = axs; label(a, r"orbit $\mathtt{1}$", "exponents", (x[0], S[0][1]), (3.8, 0.0822)); label(a, r"two orbits with $k=9$", "exponents", S9[1], (S9[1][0] + 5.6, 0.0462)); label(a, r"$\lambda_1$ of the attractor", "lambda_1", (gap, lam[0]), (gap, 0.0745))
    label(b, r"$\lambda_1$ of the attractor", "lambda_1", (9.0, lam[1]), (8.7, 0.470)); label(b, r"orbit $\mathrm{D}_5$", "exponents", (5, D[4][1]), (2.45, 0.235)); label(c_, "value one", "one", (1.0, 1.0), (1.95, 1.47)); save(fig, "fig_multipliers")


if __name__ == "__main__":
    allf = dict(unknowns=fig_unknowns, certificate=fig_certificate, filippov=fig_filippov, branches=fig_branches, decay=fig_decay, returnmap=fig_returnmap,
                spiral=fig_spiral, dscroll=fig_dscroll, lorenz=fig_lorenz, multipliers=fig_multipliers)
    for n in (sys.argv[1:] or list(allf)):
        r = allf[n](); print(n, r if r is not None else "done", flush=True)
