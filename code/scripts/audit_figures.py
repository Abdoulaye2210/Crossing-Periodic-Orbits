"""Audit of the figures: python3 scripts/audit_figures.py [names]        (about two minutes, not part of the proofs)

make_figures.py draws the figures once more, and this program reads every curve, point, box and arrow back from the finished drawings and compares
them with values that it computes itself from the equations printed in the paper, by other methods:

  Filippov system       Runge-Kutta integration (DOP853) of the two fields with events, zeros of the return map, saltation matrices, sliding field
  Chua's circuit        exponentials of the matrices of the three regions, a simulation of many trajectories, multipliers from audit_tables.py
  Lorenz with a relay   DOP853; for Figure 3 Taylor series with 50 to 60 digits, also for the other two systems

The objects of a drawing have names, and what is compared is the object with the name "Gamma_1" and the orbit Gamma_1.  Then the program checks that
the legend names every object and shows it in its colour, line style and symbol, that the arrow of every text ends at the object that the text
names, and that the texts without an arrow stand where their statement is true (read_figures.py).

Of make_figures.py it uses the drawings only, and from results/ only approximate starting points and durations."""
import os, re, sys, time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import mpmath as mp
from scipy.integrate import solve_ivp
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import audit_tables as AT
import make_figures as mf
import matplotlib.pyplot as plt
from read_figures import CHECKED, at, bars, boxes, bounds, check_heads, check_legend, check_texts, colours, curves, expect, extent, heading, one, steps
TOUCH = {2: [(1, r"$(\theta_1^+,1)$", nm) for nm in ("arc in R_1", "switching line")], 5: [(0, "fold", "Gamma_%d, numerical" % k) for k in range(4)], 6: [(0, r"orbit $\mathtt{0111}$", "returns")],
         4: [(1, t, nm) for t in ("landing point", "fold point") for nm in ("Gamma_0", "sliding segment", "switching line")] + [(1, "sliding\nsegment", "switching line")] + [(4, r"$\Gamma_%d$" % k, nm) for k in range(4) for nm in ("displacement", "zero")],
         7: [(0, "periodic\norbit", "trajectory")], 8: [], 9: [(0, "periodic orbit", "trajectory")], 10: []}            # marked points on curves, the sliding segment on its line, and orbits over the trajectory: ends of arrows at which a second object lies
FIGS = {}; mf.save = lambda fig, name: (FIGS.__setitem__(name, fig), plt.close(fig)); load = AT.load


def far(A, B, size):
    """largest distance of a point of A from the set of points B, relative to the size of the panel"""
    size = np.asarray(size, float); return float(cKDTree(np.asarray(B) / size).query(np.asarray(A) / size)[0].max())


def dense(P, size, step=2e-4):
    """points on the polygon P, not farther apart than step times the size of the panel"""
    d = np.concatenate([[0], np.cumsum(np.hypot(*(np.diff(P, axis=0) / size).T))]); t = np.linspace(0, d[-1], int(d[-1] / step) + 2); return np.column_stack([np.interp(t, d, P[:, i]) for i in (0, 1)])


def apart(A, B, size):
    """largest distance between two curves, given as lists of polygons, relative to the size of the panel"""
    A, B = [np.vstack([dense(np.asarray(P, float), np.asarray(size, float)) for P in Q]) for Q in (A, B)]; return max(far(A, B, size), far(B, A, size))


# ------------------------------------------------------------------------------------------------ Filippov system
EPS, AL, BE = 5e-5, 0.1, 0.83061


def fields(be):
    b = be + EPS; return ((lambda t, u: [b * u[0] + u[1], -u[0] + b * u[1]], lambda u: np.array([[b, 1], [-1, b]])),
                          (lambda t, u: [-u[0] + u[1] / AL + EPS * u[0] ** 2, -AL * u[0] - u[1] + EPS * (u[0] ** 2 + u[1] ** 2)], lambda u: np.array([[-1 + 2 * EPS * u[0], 1 / AL], [-AL + 2 * EPS * u[0], -1 + 2 * EPS * u[1]]])))


def arc(system, u0, direction):
    """the solution from u0 until u_2 = 1 is reached in the given direction, with the derivative of the flow"""
    g, J = system; ev = lambda t, y: y[1] - 1.0; ev.terminal = True; ev.direction = direction
    s = solve_ivp(lambda t, y: np.concatenate([g(t, y[:2]), (J(y[:2]) @ y[2:].reshape(2, 2)).ravel()]), (0, 60), [u0[0], u0[1], 1, 0, 0, 1], method="DOP853", rtol=1e-12, atol=1e-12, events=ev, first_step=1e-7, max_step=0.1, dense_output=True); y = s.y_events[0][0]; return s.t_events[0][0], y[:2], y[2:].reshape(2, 2), s


def first_return(be, v):
    """return of (-v,1) to the half-line on the left: new v, theta^+, multiplier (None if the orbit slides), arcs"""
    A, B = fields(be); t2, p, F2, s2 = arc(B, [-v, 1.0], -1)
    if p[0] < be + EPS: t1, q, F1, s1 = arc(A, [be + EPS, 1.0], 1); return -q[0], p[0], None, (s1, s2)
    gp, gm = np.array(A[0](0, p)), np.array(B[0](0, p)); S1 = np.eye(2) + np.outer(gp - gm, [0, 1]) / gm[1]; t1, q, F1, s1 = arc(A, [p[0], 1.0], 1); hp, hm = np.array(B[0](0, q)), np.array(A[0](0, q)); S2 = np.eye(2) + np.outer(hp - hm, [0, 1]) / hm[1]
    return -q[0], p[0], np.trace(S2 @ F1 @ S1 @ F2) - 1.0, (s1, s2)


def points(s, n=6001): return s.sol(np.linspace(0, s.t[-1], n))[:2].T


def crossing_orbit(be, v):
    """fixed point of the return map near v: Newton's method, the derivative of the return map is the multiplier"""
    for _ in range(12):
        w, p, mu, s = first_return(be, v); step = (w - v) / (1 - mu); v += step
        if abs(step) < 1e-11 * v: break
    return (v,) + first_return(be, v)[1:]


def filippov_orbits():
    O = {}
    for k in (1, 2, 3): v, p, mu, (s1, s2) = crossing_orbit(BE, -min(q[0] for q in load("F%d" % k)["switching_points"])); O[k] = dict(v=v, p=p, type="stable" if mu < 1 else "unstable", low=points(s1), up=points(s2), T1=s1.t[-1], sol=s1)
    v, p, _, (s1, s2) = first_return(BE, 38.0); v, p, _, (s1, s2) = first_return(BE, v); O[0] = dict(v=v, p=p, type="stable", low=points(s1), up=points(s2)); return O


def left_end(): r = np.roots([EPS, -AL, -(1 - EPS)]); return r[np.abs(r) < 100][0]


def field_of(be, above=lambda m: m[1] > 1): return lambda m: (fields(be)[1] if above(m) else fields(be)[0])[0](0, m)


def turns_clockwise(P):
    """the closed curve P is run through clockwise"""
    x, y = np.vstack([P, P[:1]]).T; return np.sum(x[:-1] * y[1:] - x[1:] * y[:-1]) < 0


def check_unknowns():
    fig = FIGS["fig_unknowns"]; ax = fig.axes[0]; o = OF[1]; to = lambda P: np.column_stack([P[:, 0], np.where(P[:, 1] < 1, P[:, 1] - 1, 6 * (P[:, 1] - 1))]); sz = extent(ax); names = ["piece %d" % i for i in (1, 2, 3, 4)]
    for nm, own in zip(names, [to(o["sol"].sol(o["T1"] * np.linspace(i, i + 1, 2001) / 3)[:2].T) for i in range(3)] + [to(o["up"])]): e = apart([one(ax, nm).P], [own], sz); expect("Figure 1, " + nm, e < 1e-3, "distance %.1e" % e)
    expect("Figure 1: one colour for the three pieces in R_1, another one for the piece in R_2", [one(ax, nm).color == one(ax, "piece 1").color for nm in names] == [True, True, True, False])
    j = np.vstack([c.P for c in curves(ax, "joins")]); cut = to(o["sol"].sol(o["T1"] * np.array([1, 2]) / 3)[:2].T); expect("Figure 1, the pieces join after one third and two thirds of the time", max(far(j, cut, sz), far(cut, j, sz)) < 2e-3)
    d = np.vstack([c.P for c in curves(ax, "switching points")]); expect("Figure 1, switching points", far(d, [[o["p"], 0], [-o["v"], 0]], sz) < 1e-6 and len(d) == 2); h = one(ax, "switching line"); expect("Figure 1, the switching line", (h.y == 0).all())
    check_heads(ax, "Figure 1", lambda m: (lambda f: [f[0], f[1] * (6 if m[1] > 0 else 1)])(field_of(BE)([m[0], 1 + m[1] / (6 if m[1] > 0 else 1)])))
    check_legend(fig, "Figure 1", {r"segment in $\mathcal{R}_1$ ($\gamma^1$, $\gamma^2$, $\gamma^3$)": names[:3], r"segment in $\mathcal{R}_2$ ($\gamma^4$)": names[3], "switching points": "switching points", "two pieces join": lambda h: all(c.marker[:2] == h.marker[:2] and c.color == h.color for c in curves(ax, "joins")), "switching line": "switching line", "direction": None}, ["joins"])
    check_texts(fig, "Figure 1", [(0, "switching point\n$q_1(\\theta_1)$", "switching points", at(o["p"], 0)), (0, "switching point\n$q_2(\\theta_2)$", "switching points", at(-o["v"], 0)), (0, "two pieces join", "joins"), (0, "switching line\n$H_1=H_2$", "switching line")] + [(0, r"piece $\gamma^%d$" % i, "piece %d" % i) for i in (1, 2, 3, 4)],
                [(0, r"region $\mathcal{R}_2$, $\dot u=g^2(u)$", lambda x, y: y > 0), (0, r"region $\mathcal{R}_1$, $\dot u=g^1(u)$", lambda x, y: y < 0)], [(0, "switching point\n$q_%d(\\theta_%d)$" % (i, i), nm) for i, n in ((1, "1"), (2, "3")) for nm in ("switching line", "piece " + n, "piece 4")] + [(0, "two pieces join", nm) for nm in names[:3]])


def check_certificate():
    fig = FIGS["fig_certificate"]; o = OF[1]; b = BE + EPS
    for k, (ax, side, n) in enumerate(((fig.axes[0], "low", 16), (fig.axes[1], "low", 16), (fig.axes[2], "up", 8))):
        name = "Figure 2 (%s)" % "abc"[k]; P = o[side]; E = {nm: [bounds(p) for p in boxes(ax, nm)] for nm in ("boxes", "end boxes")}; F = E["boxes"] + E["end boxes"]; q = np.array_split(np.arange(len(P)), n)
        M = np.array([[x0 <= P[i, 0].min() and P[i, 0].max() <= x1 and y0 <= P[i, 1].min() and P[i, 1].max() <= y1 for x0, x1, y0, y1 in F] for i in q]); i, j = linear_sum_assignment(~M); expect("%s: %d boxes, one for each of the %d parts of the arc, which it contains; the first and the last are end boxes" % (name, len(F), n), len(F) == n and bool(M[i, j].all()) and all(F[j[r]] in E["end boxes"] for r in (0, -1)))
        expect("%s: %d boxes lie on one side of the line" % (name, len(E["boxes"])), len(E["boxes"]) > 0 and all((B[3] < 1 if side == "low" else B[2] > 1) for B in E["boxes"])); ok = True
        for x0, x1, y0, y1 in E["end boxes"]:
            X, Y = np.meshgrid(np.linspace(x0, x1, 40), np.linspace(y0, y1, 40)); v = -X + b * Y if side == "low" else -AL * X - Y + EPS * (X * X + Y * Y); start = abs((x0 + x1) / 2 - (o["p"] if side == "low" else -o["v"])) < 15; ok &= bool((v < 0).all() if (side == "low") == start else (v > 0).all())
        expect("%s: on the %d end boxes the normal velocity has the right sign" % (name, len(E["end boxes"])), ok and len(E["end boxes"]) >= 2); e = apart([one(ax, "arc in R_%d" % (1 if side == "low" else 2)).P], [P], [55, 22 if side == "low" else 1.4]); expect(name + ": the arc", e < 1e-3, "distance %.1e" % e)
        d = np.vstack([c.P for c in curves(ax, "switching points")]); expect(name + ": switching points, and the line through them", far(d, [[o["p"], 1], [-o["v"], 1]], [55, 20]) < 1e-6 and (one(ax, "switching line").y == 1).all())
    x, y = fig.axes[1].get_xlim(), fig.axes[1].get_ylim(); expect("Figure 2 (b): the magnified part contains the switching point (theta_1^+, 1)", x[0] < o["p"] < x[1] and y[0] < 1 < y[1]); expect("Figure 2, caption: the orbit is run through clockwise", turns_clockwise(np.vstack([o["low"], o["up"]])))
    check_legend(fig, "Figure 2", {r"orbit $\Gamma_1$": ("arc in R_1", "arc in R_2"), "box on one side of the line": "boxes", "box at an end of an arc": "end boxes", "switching points": "switching points", "line $u_2=1$": "switching line"}); right = at(o["p"], 1)
    check_texts(fig, "Figure 2", [(0, "box at an end of the arc", "end boxes"), (0, "box below the line", "boxes"), (0, r"orbit $\Gamma_1$", "arc in R_1"), (1, r"$(\theta_1^+,1)$", "switching points", right), (1, r"orbit $\Gamma_1$", "arc in R_1"), (1, "line $u_2=1$", "switching line"),
                                  (2, "box at an end of the arc", "end boxes"), (2, "box above the line", "boxes"), (2, r"orbit $\Gamma_1$", "arc in R_2")], touch=TOUCH[2])


def slides(x): A, B = [np.array(g[0](0, [x, 1.0])) for g in fields(BE)]; return (A[1] * B[0] - B[1] * A[0]) / (A[1] - B[1])


def check_filippov():
    fig = FIGS["fig_filippov"]; xl, xr = left_end(), BE + EPS; own = {k: [OF[k]["low"], OF[k]["up"]] for k in OF}; own[0].append(np.array([[OF[0]["p"], 1.0], [xr, 1.0]])); G = "Gamma_%d"; tex = lambda k: r"$\Gamma_%d$ (%s)" % (k, OF[k]["type"]); col = [{c.color for ax in fig.axes[:4] for c in curves(ax, G % k)} for k in range(4)]; expect("Figure 4: each orbit has one colour in all the panels, and the four colours are different", all(len(c) == 1 for c in col) and len(set.union(*col)) == 4)
    for ax, t, both in zip(fig.axes[:4], "abcd", ((0, 1), (0,), (1, 2), (2, 3))):
        size = np.array(extent(ax)); (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim(); expect("Figure 4 (%s): the orbits are those of the title" % t, sorted({c.name for c in curves(ax, *[G % k for k in range(4)])}) == [G % k for k in both] and all(r"\Gamma_%d" % k in heading(ax) for k in both))
        for k in both:
            P = [c.P for c in curves(ax, G % k)]; w = own[k]
            if t == "b": near = lambda Q: Q[(Q[:, 0] > x0 - 0.2) & (Q[:, 0] < x1 + 0.2) & (Q[:, 1] > y0 - 0.02) & (Q[:, 1] < y1 + 0.02)]; P, w = [near(Q) for Q in P], [near(Q) for Q in [OF[0]["fine_low"], OF[0]["fine_up"], w[2]]]; e = max(far(A[(A[:, 0] > x0) & (A[:, 0] < x1) & (A[:, 1] > y0) & (A[:, 1] < y1)], B, size) for A, B in ((np.vstack([dense(Q, size) for Q in P]), np.vstack([dense(Q, size) for Q in w])), (np.vstack([dense(Q, size) for Q in w]), np.vstack([dense(Q, size) for Q in P]))))
            else: e = apart(P, w, size)
            expect("Figure 4 (%s): Gamma_%d" % (t, k), e < 2e-3, "distance %.1e" % e)
        s = curves(ax, "sliding segment"); expect("Figure 4 (%s): sliding segment" % t, (len(s) == 1 and np.allclose(s[0].x, [xl, xr], atol=1e-9) and (s[0].y == 1).all()) if t in "ab" else not s); expect("Figure 4 (%s): switching line" % t, (one(ax, "switching line").y == 1).all())
        if t == "b": expect("Figure 4 (b): landing point and fold point", abs(one(ax, "landing point").x[0] - OF[0]["p"]) < 1e-6 and abs(one(ax, "fold point").x[0] - xr) < 1e-9); expect("Figure 4 (b): the sliding field leads from the landing point to the fold point", min(slides(x) for x in np.linspace(OF[0]["p"], xr, 50)) > 0)
    expect("Figure 4, caption: the four orbits are run through clockwise", all(turns_clockwise(np.vstack([OF[k]["low"], OF[k]["up"]])) for k in OF)); expect("Figure 4, caption: the origin is an unstable focus of g^1", all(z.real > 0 and z.imag != 0 for z in np.linalg.eigvals([[BE + EPS, 1], [-1, BE + EPS]])))
    ax = fig.axes[4]; c = one(ax, "displacement"); e = max(abs((first_return(BE, v)[0] - v) / v - d) for v, d in zip(c.x[::60], c.y[::60])); expect("Figure 4 (e): displacement", e < 1e-6, "difference %.1e" % e)
    z = {k: one(ax, "zero of Gamma_%d" % k) for k in range(4)}; expect("Figure 4 (e): the zeros are the four orbits, full dots for the stable ones and circles for the unstable ones", all(abs(z[k].x[0] / OF[k]["v"] - 1) < 1e-6 and z[k].y[0] == 0 and z[k].face == (z[k].color if OF[k]["type"] == "stable" else "#ffffff") for k in z) and (one(ax, "zero").y == 0).all())
    expect("Figure 4 (e): the zeros have the colours of the orbits", all({z[k].color} == col[k] for k in z))
    check_legend(fig, "Figure 4", {**{tex(k): G % k for k in range(4)}, "sliding segment": "sliding segment", "$u_2=1$, or zero": ("switching line", "zero"), "displacement": "displacement"}, ["landing point", "fold point"] + ["zero of Gamma_%d" % k for k in range(4)])
    check_texts(fig, "Figure 4", [(j, r"$\Gamma_%d$" % k, G % k) for j, k in ((0, 0), (0, 1), (1, 0), (2, 1), (2, 2), (3, 2), (3, 3))] + [(1, "landing point", "landing point"), (1, "fold point", "fold point"), (1, "sliding\nsegment", "sliding segment"), (4, "displacement", "displacement")] + [(4, r"$\Gamma_%d$" % k, "zero of Gamma_%d" % k) for k in range(4)], touch=TOUCH[4])


def check_branches():
    fig = FIGS["fig_branches"]; a, b = fig.axes; e1 = e2 = e3 = 0.0; inside = True; width = 0.0; band = {k: steps(b, "Gamma_%d, proved" % k) for k in (1, 2, 3)}; thick = {k: one(a, "Gamma_%d, proved" % k) for k in range(4)}; thin = {(k, ax): curves(ax, "Gamma_%d, numerical" % k) for k in range(4) for ax in (a, b)}

    def own(be, v, k):
        if k == 0 and first_return(be, v)[2] is None: w = first_return(be, first_return(be, v)[0]); return w[0], None
        w = crossing_orbit(be, v); return w[0], w[2]
    some = lambda c, m: np.unique(np.linspace(0, len(c.x) - 1, m).astype(int))
    for k, c in thick.items():
        for i in some(c, 14): e1 = max(e1, abs(own(c.x[i], c.y[i], k)[0] / c.y[i] - 1))
    for k in range(4):
        for c in thin[k, a]:
            for i in some(c, 9): e2 = max(e2, abs(first_return(c.x[i], c.y[i])[0] / c.y[i] - 1))
        for c in thin[k, b]:                                      # the multiplier at the value of |theta^-| of the curve in (a)
            for i in some(c, 9):
                q = [d for d in thin[k, a] if d.x.min() - 1e-9 <= c.x[i] <= d.x.max() + 1e-9][0]; j = int(np.argmin(np.abs(q.x - c.x[i]))); r = first_return(q.x[j], q.y[j]); e3 = max(e3, abs(r[2] - c.y[i])) if r[2] is not None and abs(q.x[j] - c.x[i]) < 1e-12 else e3
    for k, (top, e, low) in band.items():
        inside &= abs(e[0] - 0.79) < 1e-12 and abs(e[-1] - 0.84) < 1e-12 and len(top) == 100 and np.allclose(np.diff(e), 0.0005); width = max(width, (top - low).max())
        for be in np.linspace(0.7901, 0.8399, 24): i = np.searchsorted(e, be) - 1; mu = own(be, np.interp(be, thick[k].x, thick[k].y), k)[1]; inside &= low[i] < mu < top[i]
    expect("Figure 5 (a): proved curves, over the whole interval", e1 < 1e-5 and all(abs(c.x.min() - 0.79) < 1e-3 and abs(c.x.max() - 0.84) < 1e-3 for c in thick.values()), "relative difference %.1e" % e1); expect("Figure 5 (a): numerical curves", e2 < 1e-4 and all(len(thin[k, a]) == 2 for k in range(4)), "relative difference %.1e" % e2)
    expect("Figure 5 (b): numerical curves", e3 < 2e-3 and all(len(thin[k, b]) == 2 for k in (1, 2, 3)), "difference %.1e" % e3); expect("Figure 5 (b): the bands of Gamma_1, Gamma_2, Gamma_3, with 100 equal parts, contain the multipliers", sorted(band) == [1, 2, 3] and bool(inside), "largest width %.2f" % width)
    F = [c.P[0] for c in curves(a, "folds")]; r = [first_return(be, v) for be, v in F]; expect("Figure 5: three folds, at which the multiplier is one", len(F) == 3 and all(abs(q[0] / v - 1) < 1e-5 and abs(q[2] - 1) < 5e-3 for q, (be, v) in zip(r, F)), "beta = " + ", ".join("%.4f" % be for be, _ in F)); G = [c.P[0] for c in curves(b, "folds")]; expect("Figure 5 (b): the folds stand at the same values", np.allclose(sorted(g[0] for g in G), sorted(f[0] for f in F)) and all(g[1] == 1 for g in G) and (one(b, "mu=1").y == 1).all())
    ends = {k: np.vstack([c.P[[0, -1]] for c in thin[k, a]]) for k in range(4)}; meet = lambda j, k: lambda x, y: all(np.min(np.abs(ends[i][:, 0] - x) / 0.1 + np.abs(np.log(ends[i][:, 1] / y))) < 0.02 for i in (j, k)); expect("Figure 5 (a): at the folds the curves of the two orbits meet", sum(meet(j, k)(*f) for f in F for j, k in ((0, 1), (1, 2), (2, 3))) == 3)
    expect("Figure 5: an orbit has the same colour in both panels and in Figure 4", all(len({c.color for ax in (a, b) for c in curves(ax, "Gamma_%d, proved" % k, "Gamma_%d, numerical" % k)} | (colours(b, "Gamma_%d, proved" % k)) | ({c.color for ax in FIGS["fig_filippov"].axes[:4] for c in curves(ax, "Gamma_%d" % k)} if "fig_filippov" in FIGS else set())) == 1 for k in range(4)))
    kind = {k: "stable" if k == 0 or own(0.815, np.interp(0.815, thick[k].x, thick[k].y), k)[1] < 1 else "unstable" for k in range(4)}; same = lambda k: lambda h: (h.color, h.ls) == (thick[k].color, thick[k].ls); dash = {c.dash for L in thin.values() for c in L}
    check_legend(fig, "Figure 5", {**{r"$\Gamma_%d$ (%s)" % (k, kind[k]): same(k) for k in range(4)}, "proved": lambda h: h.ls == "-" and {c.ls for c in thick.values()} == {"-"}, "numerical": lambda h: {h.dash} == dash and h.dash != (), "folds": "folds", r"$\mu=1$": "mu=1"}, ["Gamma_%d, %s" % (k, t) for k in range(4) for t in ("proved", "numerical")])
    tips = [t.xy for t in a.texts if t.get_text() == "fold" and t.get_gid() == "label:folds"]; expect("Figure 5 (a): each of the three folds has its own arrow", len(tips) == 3 and all(min(np.hypot(f[0] - x, f[1] - y) for x, y in tips) < 1e-9 for f in F))
    check_texts(fig, "Figure 5", [(0, "fold", "folds"), (1, r"$\mu=1$", "mu=1")] + [(0, r"$\Gamma_%d$" % k, "Gamma_%d, proved" % k) for k in range(4)] + [(1, r"$\Gamma_%d$" % k, "Gamma_%d, proved" % k) for k in (1, 2, 3)], touch=TOUCH[5])


# ------------------------------------------------------------------------------------------------ Chua's circuit
class Circuit:
    """many trajectories at the same time, with the exact flow of each region; optionally one tangent vector for each of them"""
    def __init__(s, regime):
        mp.mp.dps = 30; R = AT.chua_regions(regime); f = lambda M: np.array(M.tolist(), dtype=complex); s.x = np.array([f(R[r].x).real.ravel() for r in (1, 2, 3)]); s.E = np.array([[complex(e) for e in R[r].E] for r in (1, 2, 3)]); s.V = np.array([f(R[r].V) for r in (1, 2, 3)]); s.Vi = np.array([f(R[r].Vi) for r in (1, 2, 3)]); s.B = np.array([f(R[r].B).real for r in (1, 2, 3)])

    def flow(s, r, u, t, w=None):
        """u after the time t in the region r + 1 (arrays); w is a tangent vector"""
        e = np.exp(s.E[r] * np.asarray(t)[:, None]); g = lambda z: np.einsum("nij,nj->ni", s.V[r], e * np.einsum("nij,nj->ni", s.Vi[r], z)).real; v = s.x[r] + g(u - s.x[r]); return v if w is None else (v, g(w))

    def step(s, u, r, h, w=None, hit=None):
        """one step of length h with all the changes of region; hit(i, plane, u, up) is called at the crossings of the planes"""
        left = np.full(len(u), h); todo = np.arange(len(u))
        while len(todo):
            v = s.flow(r[todo], u[todo], left[todo]); lo = np.array([-np.inf, -1, 1])[r[todo]]; hi = np.array([-1, 1, np.inf])[r[todo]]; out = (v[:, 0] > hi) | (v[:, 0] < lo); i = todo[~out]
            if w is not None and len(i): w[i] = s.flow(r[i], u[i], left[i], w[i])[1]
            u[i] = v[~out]; todo = todo[out]
            if not len(todo): break
            up = v[out, 0] > hi[out]; p = np.where(up, hi[out], lo[out]); a, b = np.zeros(len(todo)), left[todo].copy()
            for _ in range(52): m = (a + b) / 2; z = s.flow(r[todo], u[todo], m)[:, 0]; past = np.where(up, z > p, z < p); b = np.where(past, m, b); a = np.where(past, a, m)
            q = s.flow(r[todo], u[todo], b, None if w is None else w[todo]); q, wq = (q, None) if w is None else q; q[:, 0] = p
            if w is not None: w[todo] = wq
            u[todo] = q; r[todo] += np.where(up, 1, -1); left[todo] -= b
            if hit is not None: hit(todo, p, q, up)

    def start(s, name, n, skip, seed):
        """n points of the attractor: small perturbations of a point of a periodic orbit, followed for the time skip"""
        u = np.array(load(name)["switching_points"][0], float) + 0.02 * np.random.default_rng(seed).normal(size=(n, 3)); r = np.where(u[:, 0] < -1, 0, np.where(u[:, 0] > 1, 2, 1))
        for _ in range(int(skip / 0.05)): s.step(u, r, 0.05)
        return u, r

    def cloud(s, u, r, T, h=0.05):
        u, r, out = u.copy(), r.copy(), []
        for _ in range(int(T / h)): s.step(u, r, h); out.append(u.copy())
        return np.concatenate(out)


def orbit_arcs(name, C, n=1500):
    """the arcs of a periodic orbit from its approximate starting point: region and points; closing error"""
    d = load(name); u = np.array(d["switching_points"][0], float); u[0] = round(u[0]); first = u.copy(); out = []
    for g, t in zip(d["segs"], d["durations"]):
        r = np.array([g["region"] - 1]); t = float(t); lim = (-1.0, 1.0)
        for _ in range(8): v = C.flow(r, u[None], [t])[0]; f = C.B[r[0]] @ (v - C.x[r[0]]); p = min(lim, key=lambda q: abs(q - v[0])); t -= (v[0] - p) / f[0]
        T = np.linspace(0, t, n); P = C.flow(np.full(n, r[0]), np.repeat(u[None], n, 0), T); out.append((g["region"], P)); u = P[-1].copy(); u[0] = p
    return out, float(np.abs(u - first).max())


def lorenz_arcs(name, n=3000):
    d = load(name); u = np.array(d["switching_points"][0], float) + [0, 0, 27]; u[0] = 0.0; first = u.copy(); out = []; f = lambda t, y, s: [10 * (y[1] - y[0]), 28 * y[0] - y[1] - y[0] * y[2] + 2 * s, y[0] * y[1] - 8 / 3 * y[2]]
    for g, t in zip(d["segs"], d["durations"]):
        s = 1 if g["region"] == 2 else -1; ev = lambda t, y, s: y[0]; ev.terminal = True; ev.direction = -s; q = solve_ivp(f, (0, 2 * float(t)), u, args=(s,), method="DOP853", rtol=1e-12, atol=1e-12, events=ev, first_step=1e-6, dense_output=True); T = q.t_events[0][0]; out.append((g["region"], q.sol(np.linspace(0, T, n)).T)); u = q.y_events[0][0].copy(); u[0] = 0.0
    return out, float(np.abs(u - first).max())


def speed(C, x, y):
    """u_1' from u_1 and u_2, by the matrices of the three regions: the first equation of Chua's circuit does not contain u_3"""
    r = np.where(x < -1, 0, np.where(x > 1, 2, 1)); return C.B[r, 0, 0] * (x - C.x[r, 0]) + C.B[r, 0, 1] * (y - C.x[r, 1])


def chua_step(C, t):
    """u_1(t + h) - u_1(t) divided by the mean velocity: the length h of the steps of a trajectory"""
    x, y = t.T; v = speed(C, x, y); m = (v[1:] + v[:-1]) / 2; ok = np.abs(m) > 0.3 * np.abs(m).max(); return (np.diff(x) / m)[ok]


def lorenz_step(t):
    """from x' = 10 (y - x) and z' = x y - 8 z / 3, without y: dz - x dx / 10 = h (x^2 - 8 z / 3)"""
    x, z = t.T; xm, zm = (x[1:] + x[:-1]) / 2, (z[1:] + z[:-1]) / 2; m = xm ** 2 - 8 / 3 * zm; ok = np.abs(m) > 0.3 * np.abs(m).max(); return ((np.diff(z) - xm * np.diff(x) / 10) / m)[ok]


def check_orbits(fname, number, arcs, cloud, ix, iy, name, planes, region_ok, plane, texts, step, time_units, touch=()):
    """step: the length of time between two consecutive points of the trajectory, from the drawn coordinates alone"""
    fig = FIGS[fname]; Q = cloud[:, [ix, iy]]; col = set()
    for ax, l in zip(fig.axes, "abcdef"):
        nm = name(ax); A, gap = arcs(nm); C = curves(ax); sz = extent(ax); drawn, own = {}, {}
        for c in C:
            m = re.fullmatch(r"arcs in R_(\d)", c.name or "")
            if m: drawn.setdefault(int(m.group(1)), []).append(c.P); col.add(c.color)
        for r, P in A: own.setdefault(r, []).append(P[:, [ix, iy]])
        same = set(drawn) == set(own); e = max(apart(drawn[r], own[r], sz) for r in own) if same else 9.0; side = all(region_ok(r, np.vstack(drawn[r])[:, 0]) for r in drawn)
        expect("Figure %d (%s), %s: own periodic orbit, each arc in its region" % (number, l, nm), gap < 1e-4 and same and side and [len(drawn[r]) for r in sorted(drawn)] == [len(own[r]) for r in sorted(own)] and e < 1e-3, "%d arcs, own closing error %.0e, distance %.1e" % (len(A), gap, e))
        t = one(ax, "trajectory").P; v = sorted(c.x[0] for c in C if c.name == "switching plane" and c.x[0] == c.x[1]); expect("Figure %d (%s): switching planes" % (number, l), v == planes)
        if l == "a":
            d = cKDTree(Q / sz).query(t[::11] / sz)[0]; g = cKDTree(t / sz).query(Q[::37] / sz)[0]; x, y = np.quantile(d, 0.995), np.quantile(g, 0.995); first = t; expect("Figure %d: the trajectory lies on the set of longer own trajectories and comes near to every part of it" % number, x < 0.012 and y < 0.12, "99.5 percent of its points within %.4f of them, 99.5 percent of their points within %.4f of it" % (x, y))
            h = step(t); m = np.median(h); expect("Figure %d: the trajectory satisfies the equations, and its length is that of the caption" % number, np.quantile(np.abs(h / m - 1), 0.9) < 0.02 and abs(m * len(t) / time_units - 1) < 0.005, "%d steps of the length %.4f, %.1f time units" % (len(t), m, m * len(t)))
        else: expect("Figure %d (%s): the same trajectory as in (a)" % (number, l), np.array_equal(t, first))
    expect("Figure %d: all the orbits have one colour" % number, len(col) == 1); check_legend(fig, "Figure %d" % number, {"periodic orbit": ["arcs in R_%d" % r for r in sorted({int(c.name[-1]) for ax in fig.axes for c in curves(ax) if (c.name or "").startswith("arcs in R_")})], "trajectory on the attractor": "trajectory", plane: "switching plane"}); check_texts(fig, "Figure %d" % number, texts, touch=touch)


def check_spiral():
    word = lambda ax: re.search(r"mathtt\{(\w+)\}", heading(ax)).group(1); expect("Figure 7, caption: k = 1, 2, 4, 8, 12 and 16 returns", [len(word(ax)) for ax in FIGS["fig_spiral"].axes] == [1, 2, 4, 8, 12, 16])
    check_orbits("fig_spiral", 7, lambda n: orbit_arcs("S" + n, CS), CS.cloud(*SA, 40.0), 0, 1, word, [1.0], lambda r, x: x.max() <= 1 + 1e-9 if r == 2 else x.min() >= 1 - 1e-9, "plane $u_1=1$", [(0, "trajectory", "trajectory"), (0, "periodic\norbit", "arcs in R_3"), (1, "$u_1=1$", "switching plane")], lambda t: chua_step(CS, t), 220, TOUCH[7])


def check_dscroll():
    check_orbits("fig_dscroll", 8, lambda n: orbit_arcs(n, CD), CD.cloud(*DA, 60.0), 0, 1, lambda ax: "D" + re.search(r"D\}_\{(\d+)\}", heading(ax)).group(1), [-1.0, 1.0], lambda r, x: {1: x.max() <= -1 + 1e-9, 2: np.abs(x).max() <= 1 + 1e-9, 3: x.min() >= 1 - 1e-9}[r], r"planes $u_1=\pm1$",
                 [(0, "periodic\norbit", "arcs in R_1"), (1, "trajectory", "trajectory"), (2, r"$u_1\!=\!{-}1$", "switching plane", lambda x, y: x == -1), (2, r"$u_1\!=\!1$", "switching plane", lambda x, y: x == 1)], lambda t: chua_step(CD, t), 220, TOUCH[8])
    y = [ax.get_ylim() for ax in FIGS["fig_dscroll"].axes]; x = {ax.get_xlim() for ax in FIGS["fig_dscroll"].axes}; expect("Figure 8: (b) to (f) have the same scale, and the vertical scale of (a) is smaller", len(x) == 1 and len(set(y[1:])) == 1 and y[0][1] - y[0][0] > 1.5 * (y[1][1] - y[1][0]))


def check_lorenz():
    f = lambda t, y: [10 * (y[1] - y[0]), 28 * y[0] - y[1] - y[0] * y[2] + 2 * np.sign(y[0]), y[0] * y[1] - 8 / 3 * y[2]]; y = solve_ivp(f, (0, 330), [-3.0, -4.0, 22.0], method="DOP853", rtol=1e-9, atol=1e-9, max_step=0.01).y.T[3000:]
    check_orbits("fig_lorenz", 9, lorenz_arcs, y, 0, 2, lambda ax: re.search(r"mathtt\{(\w+)\}", heading(ax)).group(1), [0.0], lambda r, x: x.max() <= 1e-9 if r == 1 else x.min() >= -1e-9, "plane $x=0$", [(0, "periodic orbit", "arcs in R_1"), (0, "trajectory", "trajectory"), (1, "plane $x=0$", "switching plane")], lorenz_step, 60, TOUCH[9])


def section_points(C, u, r, n):
    """consecutive points (u_2, u_3) in which the trajectories enter u_1 > 1, as sequences"""
    S = [[] for _ in u]

    def hit(i, p, q, up):
        for a, b, c, d in zip(i, p, q, up):
            if b == 1 and d: S[a].append(c[1:].copy())
    while min(len(s) for s in S) < n: C.step(u, r, 0.05, hit=hit)
    return [np.array(s[:n]) for s in S]


def check_returnmap():
    fig = FIGS["fig_returnmap"]; a, b = fig.axes; S = section_points(CS, SA[0].copy(), SA[1].copy(), 40); X = np.vstack(S); g, m = one(a, "returns").P, one(b, "returns").P
    expect("Figure 6 (a): the %d drawn points lie on the curve of the own ones and cover it" % len(g), len(g) == len(m) == 400 and far(g, X, extent(a)) < 4e-3 and far(X, g, extent(a)) < 0.06, "%d own points, distances %.1e and %.1e" % (len(X), far(g, X, extent(a)), far(X, g, extent(a))))
    # own position along the curve: length of the polygon through 300 cells of the ordered points, in the coordinates u_2/0.23, u_3/1.35
    q = X / [0.23, 1.35]; ang = np.pi - np.mod(np.arctan2(q[:, 1] + 1.25 / 1.35, q[:, 0] - 0.10 / 0.23) + 0.75 * np.pi, 2 * np.pi); i = np.argsort(ang); cells = [k for k in np.array_split(i, 300)]; ca = np.concatenate([[ang[i[0]]], [ang[k].mean() for k in cells], [ang[i[-1]]]]); cq = np.vstack([q[i[0]], [q[k].mean(0) for k in cells], q[i[-1]]]); L = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(cq, axis=0).T))]); L /= L[-1]
    pos = lambda P: np.interp(np.pi - np.mod(np.arctan2(P[:, 1] / 1.35 + 1.25 / 1.35, P[:, 0] / 0.23 - 0.10 / 0.23) + 0.75 * np.pi, 2 * np.pi), ca, L); s = [pos(z) for z in S]; x, y = np.concatenate([z[:-1] for z in s]), np.concatenate([z[1:] for z in s]); o = np.argsort(x); d = np.abs(np.interp(m[:, 0], x[o], y[o]) - m[:, 1]); expect("Figure 6 (b): the drawn pairs lie on the curve through the own pairs", d.max() < 0.01, "largest difference %.4f, mean %.4f" % (d.max(), d.mean()))
    e = np.abs(pos(g) - m[:, 0]).max(); expect("Figure 6 (b): each pair consists of the positions of a point in (a) and of the next one", e < 0.01 and np.array_equal(m[1:, 0], m[:-1, 1]), "largest difference of the positions %.4f" % e)
    w = (x > 0.30) & (x < 0.46); p = np.polyfit(x[w], y[w], 6); z = np.linspace(0.33, 0.43, 2001); top = z[np.argmax(np.polyval(p, z))]; t = one(b, "turning point").x[0]; j = np.argsort(np.abs(x - top))[:15]; u2 = np.concatenate([z[:-1, 0] for z in S])[j].mean(); ta = one(a, "turning point").x[0]; expect("Figure 6: turning point", abs(top - t) < 0.01 and abs(u2 - ta) < 0.004, "own s = %.3f, u_2 = %.4f, drawn %.3f, %.4f" % (top, u2, t, ta))
    A, _ = orbit_arcs("S0111", CS); P = np.array([Q[0, 1:] for r, Q in A if r == 3]); da = one(a, "orbit 0111").P; s_ = pos(P); own = np.column_stack([s_, np.roll(s_, -1)]); st = curves(b, "path of 0111"); db = np.array([[c.x[1], c.y[1]] for c in st]); expect("Figure 6: the four points of the orbit 0111", len(da) == len(P) == len(db) == 4 and far(da, P, extent(a)) < 1e-6 and max(far(db, own, [1, 1]), far(own, db, [1, 1])) < 0.01)
    expect("Figure 6 (b): the line of the orbit leads over the diagonal to the next point", all(c.x[0] == c.x[1] == c.y[0] and c.x[2] == c.y[1] == c.y[2] and np.abs(db[:, 0] - c.x[2]).min() < 1e-9 for c in st)); expect("Figure 6: the letters of the orbit, 0 on the left and 1 on the right of the turning point", "".join("0" if v < ta else "1" for v in P[:, 0]) in AT.cyclic("0111") and "".join("0" if v < t else "1" for v in s_) in AT.cyclic("0111"))
    d = one(b, "diagonal"); expect("Figure 6 (b): diagonal", (d.x == d.y).all()); red = one(a, "orbit 0111")
    check_legend(fig, "Figure 6", {"returns of a trajectory": "returns", r"orbit $\mathtt{0111}$": lambda h: (h.marker, h.face) == (red.marker, red.face) and {(c.color, c.ls) for c in st} == {(h.color, h.ls)}, "diagonal": "diagonal", "turning point": "turning point"}, ["orbit 0111", "path of 0111"])
    check_texts(fig, "Figure 6", [(0, "returns of a\ntrajectory", "returns"), (0, r"orbit $\mathtt{0111}$", "orbit 0111"), (0, "turning\npoint", "turning point"), (1, "return\nmap", "returns"), (1, "diagonal", "diagonal"), (1, r"path of $\mathtt{0111}$", "path of 0111"), (1, "turning point", "turning point")], touch=TOUCH[6])


def check_multipliers():
    fig = FIGS["fig_multipliers"]; mp.mp.dps = 45; O = {}; LAM = []
    for reg in "SD":
        L = AT.chua_regions(reg)
        for f in sorted(os.listdir(os.path.join(AT.ROOT, "results"))):
            if f[0] == reg and f != "D0.json": O[f[:-5]] = AT.chua_orbit(load(f[:-5]), L)
    chi = {n: float(mp.log(abs(o["mu1"])) / o["T"]) for n, o in O.items()}; S = sorted((len(n) - 1, c) for n, c in chi.items() if n[0] == "S"); a, b, c = fig.axes; d = one(a, "exponents"); k_ = np.array([k for k, _ in S])
    expect("Figure 10 (a): %d exponents, ordered by k and chi" % len(S), len(d.y) == len(S) and np.allclose(d.y, [v for _, v in S], atol=1e-9) and bool((np.diff(d.x) > 0).all())); tk = {int(t.get_text()): x for t, x in zip(a.get_xticklabels(), a.get_xticks())}; expect("Figure 10 (a): the numbers k stand below their groups, and the groups stand apart", all(abs(d.x[k_ == k].mean() - x0) < 1e-9 for k, x0 in tk.items()) and sorted(tk) == sorted(set(k_)) and np.diff(d.x)[np.diff(k_) > 0].min() > 1.5 * np.diff(d.x)[np.diff(k_) == 0].max())
    e = one(b, "exponents"); expect("Figure 10 (b): exponents of D_1 to D_16", np.allclose(e.y, [chi["D%d" % j] for j in range(1, 17)], atol=1e-9) and list(e.x) == list(range(1, 17)))
    for ax, C, (u, r) in ((a, CS, SA), (b, CD, DA)):
        u, r = u.copy(), r.copy(); w = np.random.default_rng(4).normal(size=u.shape); G = []
        for k in range(15000):
            C.step(u, r, 0.1, w); q = np.linalg.norm(w, axis=1); w /= q[:, None]
            if k > 300: G.append(np.log(q))
        g = np.sum(G, 0) / (0.1 * len(G)); lam, err = g.mean(), g.std() / len(g) ** 0.5; y = one(ax, "lambda_1").y[0]; LAM.append(y); expect("Figure 10: dashed line at the largest Lyapunov exponent", abs(lam - y) < 4 * err, "own value %.4f +/- %.4f, drawn %.4f" % (lam, err, y))
    X = {k: sum(p * abs(float(O[n]["mu1"])) ** (-(k // p)) for n in O if n[0] == "S" for p in [len(n) - 1] if k % p == 0) for k in range(1, 13)}
    x, y, zero = bars(c, "sums"); expect("Figure 10 (c): one bar with the sum for each k from 1 to 12", zero and np.allclose(x, list(X)) and np.allclose(y, list(X.values()), atol=1e-6)); expect("Figure 10 (c): dashed line at one", (one(c, "one").y == 1).all())
    expect("Figure 10 (a): only the two orbits with k = 9 have a smaller exponent than the attractor", list(k_[d.y < LAM[0]]) == [9, 9] and list(k_).count(9) == 2)
    check_legend(fig, "Figure 10", {r"exponent $\chi$ of an orbit": "exponents", r"$\lambda_1$ of the attractor": "lambda_1", r"sum $\Xi_k$": "sums", "value one": "one"})
    check_texts(fig, "Figure 10", [(0, r"orbit $\mathtt{1}$", "exponents", at(d.x[0], chi["S1"])), (0, "two orbits with $k=9$", "exponents", lambda x, y: any(at(d.x[i], d.y[i])(x, y) for i in np.flatnonzero(k_ == 9))), (0, r"$\lambda_1$ of the attractor", "lambda_1"), (1, r"$\lambda_1$ of the attractor", "lambda_1"), (1, r"orbit $\mathrm{D}_5$", "exponents", at(5, chi["D5"])), (2, "value one", "one")], touch=TOUCH[10])


# ------------------------------------------------------------------------------------------------ Chebyshev coefficients of Figure 3
def cheb_abs(fun, N, K=51):
    """|a_k| (x = a_0 + 2 sum a_k T_k) of the components of fun on [-1,1], from the values at N Chebyshev nodes"""
    th = [mp.pi * (j + mp.mpf(1) / 2) / N for j in range(N)]; X = [fun(mp.cos(t)) for t in th]; ck = [[mp.cos(k * t) for t in th] for k in range(K)]; return np.array([[float(abs(mp.fsum(ck[k][j] * X[j][i] for j in range(N)) / N)) for k in range(K)] for i in range(len(X[0]))])


largest = lambda A: np.max([a / a.max() for B in A for a in B], axis=0); ev = lambda c, h: mp.polyval(c[::-1], h)


def check_decay():
    fig = FIGS["fig_decay"]; mp.mp.dps = 60; h = mp.mpf("0.02"); own = {}
    # Gamma_3: exact flow of g^1, Taylor series for g^2, secant method for the return map
    ep, al = mp.mpf("5e-5"), mp.mpf("0.1"); b = mp.mpf("0.83061") + ep; flow1 = lambda u, t: [mp.exp(b * t) * (mp.cos(t) * u[0] + mp.sin(t) * u[1]), mp.exp(b * t) * (-mp.sin(t) * u[0] + mp.cos(t) * u[1])]

    def arc2(u):
        t = mp.mpf(0); P = []
        while True:
            x, y = [u[0]], [u[1]]
            for k in range(50): xx, yy = mp.fdot(x, x[::-1]), mp.fdot(y, y[::-1]); x, y = x + [(-x[k] + y[k] / al + ep * xx) / (k + 1)], y + [(-al * x[k] - y[k] + ep * (xx + yy)) / (k + 1)]
            P.append((t, x, y))
            if ev(y, h) < 1: s = mp.findroot(lambda q: ev(y, q) - 1, h / 2); return [ev(x, s), mp.mpf(1)], t + s, P
            u = [ev(x, h), ev(y, h)]; t += h

    def ret(v): e, T2, P = arc2([-v, mp.mpf(1)]); T1 = mp.findroot(lambda t: flow1(e, t)[1] - 1, OF[3]["T1"]); return -flow1(e, T1)[0], e, T1, T2, P
    v = mp.findroot(lambda x: ret(x)[0] - x, (mp.mpf(OF[3]["v"]), mp.mpf(OF[3]["v"]) + mp.mpf("1e-6")), solver="secant", tol=mp.mpf(10) ** -80, maxsteps=12); _, e, T1, T2, P = ret(v)

    def second(s): t = T2 * (1 + s) / 2; i = min(int(t / h), len(P) - 1); return [ev(P[i][1], t - P[i][0]), ev(P[i][2], t - P[i][0])]
    own["a", r"segment in $\mathcal{R}_1$"] = largest([cheb_abs(lambda s: flow1(e, T1 * (1 + s) / 2), 96)]); own["a", r"segment in $\mathcal{R}_2$"] = largest([cheb_abs(second, 160)])
    # D_16: exponentials
    L = AT.chua_regions("D"); d = load("D16"); o = AT.chua_orbit(d, L); A = []; u = o["P"][0].copy()
    for i, r in enumerate(o["itin"]):
        R = L[r]; T = mp.mpf(d["durations"][i]); p = mp.mpf(1) if 3 in (r, (o["itin"] * 2)[i + 1]) else mp.mpf(-1)
        for _ in range(60):
            w = R.flow(u, T); st = (w[0] - p) / R.field(w)[0]; T -= st
            if abs(st) < mp.mpf(10) ** -52: break
        c = R.Vi * (u - R.x); A.append(cheb_abs(lambda s: [mp.re(R.x[j] + sum(R.V[j, q] * mp.exp(R.E[q] * T * (1 + s) / 2) * c[q] for q in range(3))) for j in range(3)], 64)); u = R.flow(u, T); u[0] = p
    own["b", "all the segments"] = largest(A)
    # the orbit LR of the Lorenz system: Taylor series, first with one series per segment, then with the pieces of the proof
    mp.mp.dps = 50; d = load("LR"); b83 = mp.mpf(8) / 3; s = 1 if d["segs"][0]["region"] == 2 else -1

    def series(u, s):
        x, y, z = [u[0]], [u[1]], [u[2]]
        for k in range(50): nx, ny, nz = 10 * (y[k] - x[k]) / (k + 1), (28 * x[k] - y[k] - mp.fdot(x, z[::-1]) + (2 * s if k == 0 else 0)) / (k + 1), (mp.fdot(x, y[::-1]) - b83 * z[k]) / (k + 1); x.append(nx); y.append(ny); z.append(nz)
        return x, y, z

    def half(q):
        """from (0,y,z) to the next crossing of x = 0"""
        u = [mp.mpf(0), q[0], q[1]]; t = mp.mpf(0); P = []
        while True:
            x, y, z = series(u, s); P.append((t, x, y, z))
            if s * ev(x, h) <= 0: r = mp.findroot(lambda q_: ev(x, q_), h / 2) if t > 0 else None; return [ev(y, r), ev(z, r)], t + r, P
            u = [ev(x, h), ev(y, h), ev(z, h)]; t += h
    q = mp.matrix([mp.mpf(d["switching_points"][0][1]), mp.mpf(d["switching_points"][0][2]) + 27]); F = lambda q: (lambda r: mp.matrix([-r[0][0] - q[0], r[0][1] - q[1]]))(half(q))          # the orbit is symmetric: half of it goes from (0,y,z) to (0,-y,z)
    for _ in range(7):
        f = F(q); J = mp.matrix(2, 2)
        for j in range(2): g = q.copy(); g[j] += mp.mpf(10) ** -20; J[:, j] = (F(g) - f) * mp.mpf(10) ** 20
        st = mp.lu_solve(J, -f); q += st
        if mp.norm(st, mp.inf) < mp.mpf(10) ** -34: break
    _, T, P = half(q)

    def at(t): i = min(int(t / h), len(P) - 1); return [ev(P[i][1], t - P[i][0]), ev(P[i][2], t - P[i][0]), ev(P[i][3], t - P[i][0]) - 27]
    n = d["segs"][0]["S"]; own["c", "one series per segment"] = largest([cheb_abs(lambda x: at(T * (1 + x) / 2), 160)]); own["c", "16 pieces (proof)"] = largest([cheb_abs(lambda x: at(T * (i + (1 + x) / 2) / n), 64) for i in range(n)]); expect("Figure 3 (c): number of pieces of the proof", sum(g["S"] for g in d["segs"]) == 16)
    for ax, l in zip(fig.axes, "abc"):
        q = one(ax, "2^-k"); expect("Figure 3 (%s): dashed line 2^-k" % l, np.allclose(q.y, 2.0 ** -q.x) and q.ls != "-")
        for (p, t), w in own.items():
            if p == l: c = one(ax, t); k = c.x.astype(int); m = (k <= 50) & (c.y > 1e-25); r = np.abs(np.log10(c.y[m] / w[k[m]])).max(); expect("Figure 3 (%s): %s" % (l, t), r < 0.35 and np.abs(np.log10(c.y[m & (c.y > 1e-20)] / w[k[m & (c.y > 1e-20)]])).max() < 0.05, "largest difference of the exponents of ten %.3f above 1e-25" % r)
    check_legend(fig, "Figure 3", {**{t: t for _, t in own}, "$2^{-k}$": "2^-k"})
    check_texts(fig, "Figure 3", [(0, r"$\mathcal{R}_1$", r"segment in $\mathcal{R}_1$"), (0, r"$\mathcal{R}_2$", r"segment in $\mathcal{R}_2$"), (1, "all the\nsegments", "all the segments"), (2, "16 pieces", "16 pieces (proof)"), (2, "one series\nper segment", "one series per segment")] + [(k, "$2^{-k}$", "2^-k") for k in range(3)])


if __name__ == "__main__":
    t0 = time.time(); names = sys.argv[1:] or ["unknowns", "certificate", "decay", "filippov", "branches", "returnmap", "spiral", "dscroll", "lorenz", "multipliers"]
    OF = filippov_orbits(); CS, CD = Circuit("S"), Circuit("D"); SA, DA = CS.start("S1", 300, 400.0, 1), CD.start("D1", 300, 200.0, 2)
    r = first_return(BE, OF[0]["v"])[3]; OF[0]["fine_low"], OF[0]["fine_up"] = points(r[0], 200001), points(r[1], 200001)
    for n in names: getattr(mf, "fig_" + n)(); print("%s (%.0f s)" % (n, time.time() - t0), flush=True); globals()["check_" + n]()
    print("%d checks, %d wrong, %.0f s" % (*CHECKED, time.time() - t0)); sys.exit(1 if CHECKED[1] else 0)
