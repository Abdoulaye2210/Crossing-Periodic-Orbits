"""Audit of the numbers printed in the tables: python3 scripts/audit_tables.py        (one to three minutes, not part of the proofs)

Every periodic orbit of the paper is computed again from the equations of the text, with 50 to 110 digits and without interval
arithmetic, and all the periods, switching points, multipliers, words and asterisks printed in the tables of the paper are
compared with the result.  The tables are read from tables/printed_tables.tex, or from the text of the paper if tex/paper1.tex exists.  The program shares no code with the proofs.  From results/*.json it takes only the approximate starting
point and the approximate durations of each orbit.

  Filippov system      exact flow for u_2 < 1, Taylor series for u_2 > 1, secant method for the return map
  Chua's circuit       exponentials of the matrices of the three regions, Newton's method for the return map to a switching plane
  Lorenz with a relay  Taylor series of the solution and of the variational equation, saltation matrix at the plane x = 0"""
import os, re, json, sys, time
import mpmath as mp
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TEX = open(next(f for f in (os.path.join(ROOT, "tex", "paper1.tex"), os.path.join(ROOT, "tables", "printed_tables.tex")) if os.path.exists(f))).read(); load = lambda n: json.load(open(os.path.join(ROOT, "results", n + ".json")))
CHECKED = [0, 0]                                                  # numbers compared, disagreements


# ------------------------------------------------------------------------------------------------ the printed tables
def rows(label):
    i = TEX.index(r"\label{%s}" % label); s = TEX[TEX.rindex(r"\begin{table}", 0, i):TEX.index(r"\end{table}", i)]
    s = re.sub(r"\\(midrule|addlinespace)", "", s[s.index(r"\midrule") + 8:s.index(r"\bottomrule")]); return [[c.strip() for c in r.split("&")] for r in s.split(r"\\") if r.strip()]


def number(c):
    """printed value and one unit of its last digit"""
    s, i, f, e = re.fullmatch(r"([+-]?)(\d+)(?:\.(\d+))?(?:\\cdot\s*10\^\{(-?\d+)\})?", c.replace("$", "").strip()).groups(); e = int(e or 0)
    return mp.mpf(s + i + ("." + f if f else "")) * mp.mpf(10) ** e, mp.mpf(10) ** (e - len(f or ""))


def agree(name, cell, x):
    v, u = number(cell); CHECKED[0] += 1
    if abs(v - x) > mp.mpf("0.501") * u: CHECKED[1] += 1; print("DISAGREES:", name, cell, mp.nstr(x, 15))


def encloses(name, cell, x):
    m = re.fullmatch(r"\$(.*) \\pm (.*)\$", cell); v, r = number(m.group(1))[0], number(m.group(2))[0]; CHECKED[0] += 1
    if abs(v - x) > r: CHECKED[1] += 1; print("NOT IN THE ENCLOSURE:", name, cell, mp.nstr(x, 20))


def expect(name, ok):
    CHECKED[0] += 1
    if not ok: CHECKED[1] += 1; print("DISAGREES:", name)


value = lambda c, h: mp.polyval(c[::-1], h)                       # Taylor polynomial with the coefficients c at h
cyclic = lambda w: {w[i:] + w[:i] for i in range(len(w))}


# ------------------------------------------------------------------------------------------------ Filippov system
def filippov():
    mp.mp.dps = 50; ep, al, b = mp.mpf("5e-5"), mp.mpf("0.1"), mp.mpf("0.83061") + mp.mpf("5e-5"); h = mp.mpf("0.02")

    def flow1(u, t):                                              # exact flow of g^1
        e = mp.exp(b * t); return [e * (mp.cos(t) * u[0] + mp.sin(t) * u[1]), e * (-mp.sin(t) * u[0] + mp.cos(t) * u[1])]

    def arc1(u):                                                  # until u_2 = 1 is reached from below
        t = h;
        while flow1(u, t)[1] < 1: t += h
        t = mp.findroot(lambda s: flow1(u, s)[1] - 1, (t - h, t), solver="anderson"); return flow1(u, t)[0], t

    def arc2(u):                                                  # the arc of g^2 until u_2 = 1 is reached from above
        t = mp.mpf(0)
        while True:
            x, y = [u[0]], [u[1]]
            for k in range(45):
                xx, yy = mp.fdot(x, x[::-1]), mp.fdot(y, y[::-1]); x, y = x + [(-x[k] + y[k] / al + ep * xx) / (k + 1)], y + [(-al * x[k] - y[k] + ep * (xx + yy)) / (k + 1)]
            if value(y, h) < 1: s = mp.findroot(lambda q: value(y, q) - 1, (h / 1000, h), solver="anderson"); return value(x, s), t + s
            u = [value(x, h), value(y, h)]; t += h

    def ret(v):                                                   # first return of (-v,1): new v, theta^+, period
        p, t2 = arc2([-v, mp.mpf(1)]); q, t1 = arc1([p, mp.mpf(1)]); return -q, p, t1 + t2
    orb = {}
    for k in (1, 2, 3):
        v = mp.mpf(-min(p[0] for p in load("F%d" % k)["switching_points"])); w = v * (1 + mp.mpf(10) ** -9); fv, fw = ret(v)[0] - v, ret(w)[0] - w
        for _ in range(8):
            if fw == fv or abs(w - v) < mp.mpf(10) ** -42: break
            v, fv, w = w, fw, w - fw * (w - v) / (fw - fv); fw = ret(w)[0] - w
        e = mp.mpf(10) ** -18; _, p, T = ret(w); orb[k] = dict(zip((r"$\theta^-$", r"$\theta^+$", r"$\tau$", r"$\mu$"), (-w, p, T, (ret(w + e)[0] - ret(w - e)[0]) / (2 * e))))
    q, t1 = arc1([b, mp.mpf(1)]); p, t2 = arc2([q, mp.mpf(1)])      # the orbit with a sliding segment
    g1 = lambda x: (b * x + 1, -x + b); g2 = lambda x: (-x + 1 / al + ep * x * x, -al * x - 1 + ep * (x * x + 1)); speed = lambda x: (g1(x)[1] * g2(x)[0] - g2(x)[1] * g1(x)[0]) / (g1(x)[1] - g2(x)[1])
    orb[0] = {r"$\theta^-$": q, "landing point": p, r"$\tau$": t1 + t2 + mp.quad(lambda x: 1 / speed(x), [p, b])}; k = None
    for r in rows("tab:F-orbits"):
        k = int(re.search(r"_(\d)", r[0]).group(1)) if "Gamma" in r[0] else k; encloses("Table 3, Gamma_%d %s" % (k, r[1]), r[2], orb[k][r[1]])
    i = TEX.index(r"\label{thm:main-filippov}"); s = TEX[TEX.index(r"\midrule", i) + 8:TEX.index(r"\end{tabular}", i)]
    for r in s.replace(r"\bottomrule", "").split(r"\\"):
        c = [x.strip() for x in r.split("&")]
        if len(c) == 5:
            for x, n in zip(c[1:], (r"$\theta^+$", r"$\theta^-$", r"$\tau$", r"$\mu$")): agree("Theorem 1.1, Gamma_%s %s" % (c[0], n), x, orb[int(c[0].strip("$"))][n])


# ------------------------------------------------------------------------------------------------ Chua's circuit
class Region:
    """u' = B u + b with the matrix exponential from the eigenvalues"""
    def __init__(s, B, b): s.B, s.b = B, b; s.x = -mp.lu_solve(B, b) if any(b) else mp.zeros(3, 1); s.E, s.V = mp.eig(B); s.Vi = s.V ** -1
    def exp(s, t): return (s.V * mp.diag([mp.exp(e * t) for e in s.E]) * s.Vi).apply(mp.re)
    def flow(s, u, t): return s.x + s.exp(t) * (u - s.x)
    def field(s, u): return s.B * u + s.b


def chua_regions(regime):
    q = mp.mpf; out = {}
    if regime == "S":
        C1, C2, C3, R, R0, Ga, Gb = [q(s) for s in ("1", "7.65", "0.06913", "0.33065", "0.00036", "-3.4429", "-2.1849")]
        for r, (s, o) in {1: (Gb, Gb - Ga), 2: (Ga, q(0)), 3: (Gb, Ga - Gb)}.items(): out[r] = Region(mp.matrix([[(-1 / R - s) / C1, 1 / (R * C1), 0], [1 / (R * C2), -1 / (R * C2), 1 / C2], [0, -1 / C3, -R0 / C3]]), mp.matrix([-o / C1, 0, 0]))
    else:
        al, be, m0, m1 = q(9), q(100) / 7, q(-8) / 7, q(-5) / 7
        for r, (s, o) in {1: (m1, m1 - m0), 2: (m0, q(0)), 3: (m1, m0 - m1)}.items(): out[r] = Region(mp.matrix([[al * (-1 - s), al, 0], [1, -1, 1], [0, -be, 0]]), mp.matrix([-al * o, 0, 0]))
    return out


def chua_orbit(d, L):
    itin = [s["region"] for s in d["segs"]]; s0 = mp.mpf(round(d["switching_points"][0][0])); q = mp.matrix(d["switching_points"][0][1:]); guess = d["durations"]; tiny = mp.mpf(10)

    def turn(q, guess):
        u = mp.matrix([s0, q[0], q[1]]); D = mp.eye(3); T, P = [], []
        for r, nxt, t in zip(itin, itin[1:] + itin[:1], guess):
            s = mp.mpf(1) if 3 in (r, nxt) else mp.mpf(-1); A = L[r]; t = mp.mpf(t); P.append(u.copy())
            for _ in range(60):
                w = A.flow(u, t); step = (w[0] - s) / A.field(w)[0]; t -= step
                if abs(step) < tiny ** (8 - mp.mp.dps): break
            w = A.flow(u, t); f = A.field(w); G = A.exp(t) * D; D = G - f * (G[0, :] / f[0]); u = w; u[0] = s; T.append(t)
        return u, D[1:3, 1:3], T, P
    for _ in range(12):
        u, J, guess, P = turn(q, guess); step = mp.lu_solve(J - mp.eye(2), mp.matrix([q[0] - u[1], q[1] - u[2]])); q += step
        if mp.norm(step, mp.inf) < tiny ** (25 - mp.mp.dps): break
    u, J, T, P = turn(q, guess); tr, det = J[0, 0] + J[1, 1], J[0, 0] * J[1, 1] - J[0, 1] * J[1, 0]; m1 = (tr + mp.sign(tr) * mp.sqrt(tr * tr - 4 * det)) / 2; return dict(itin=itin, T=mp.fsum(T), mu1=m1, mu2=det / m1, P=P)


def chua():
    mp.mp.dps = 110; S = {}
    L = chua_regions("S")
    for r in rows("tab:S-orbits"):
        w = re.search(r"\{(\d+)\}", r[0]).group(1); o = S[w] = chua_orbit(load("S" + w), L); e = [p[1] for p, g in zip(o["P"], o["itin"]) if g == 3]
        expect("Table 5, word " + w, "".join("0" if x < mp.mpf("0.1728") else "1" for x in e) in cyclic(w) and int(r[1].strip("$")) == len(e) == len(w)); [agree("Table 5, %s %s" % (w, n), c, o[n]) for n, c in zip(("T", "mu1", "mu2"), r[2:5])]
    L = chua_regions("D"); X = {}
    for r in rows("tab:D-orbits"):
        n = "D" + re.search(r"_\{(\d+)\}", r[0]).group(1); o = X[n] = chua_orbit(load(n), L); w = "".join({3: "a", 1: "b"}[g] for g in o["itin"][::2]); c = r[1].replace("$", "").replace("{", "").replace("}", ""); m = re.fullmatch(r"\((.*)\)\^(\d+)", c); c, k = (m.group(1), int(m.group(2))) if m else (c, 1)
        expect("Table 6, itinerary of " + n, "".join(l * int(p or 1) for l, p in re.findall(r"([ab])(?:\^(\d+))?", c)) * k in cyclic(w)); [agree("Table 6, %s %s" % (n, q), z, o[q]) for q, z in zip(("T", "mu1", "mu2"), r[2:5])]
        expect("Table 6, asterisk of " + n, ("*" in r[0]) == (min(max(abs(o["P"][0][i] + p[i]) for i in range(3)) for p in o["P"]) < mp.mpf(10) ** -60))
    ex = json.load(open(os.path.join(ROOT, "verified_extra", "exponents.json")))["spiral"]["Tbar"]              # numerical mean return time
    for r in rows("tab:sums"):
        k = int(r[0].strip("$")); q = [(len(w), k // len(w), o) for w, o in S.items() if k % len(w) == 0]; L_ = [abs(o["mu1"]) ** m for _, m, o in q]; n = sum(p for p, _, _ in q)
        expect("Table 12, numbers for k = %d" % k, [int(r[1].strip("$")), int(r[2].strip("$"))] == [sum(p == k for p, _, _ in q), n]); agree("Table 12, sum, k = %d" % k, r[3], mp.fsum(p / l for (p, _, _), l in zip(q, L_)))
        agree("Table 12, weighted average, k = %d" % k, r[4], mp.fsum(p * mp.log(l) / l for (p, _, _), l in zip(q, L_)) / mp.fsum(p * m * o["T"] / l for (p, m, o), l in zip(q, L_))); agree("Table 12, equal weights, k = %d" % k, r[5], mp.fsum(p * mp.log(l) for (p, _, _), l in zip(q, L_)) / (n * k * ex))


# ------------------------------------------------------------------------------------------------ Lorenz system with a relay
def lorenz():
    mp.mp.dps = 50; K, h, b83 = 40, mp.mpf("0.03"), mp.mpf(8) / 3; field = lambda u, s: [10 * (u[1] - u[0]), 28 * u[0] - u[1] - u[0] * u[2] + 2 * s, u[0] * u[1] - b83 * u[2]]

    def series(u, s, V):
        x, y, z = [u[0]], [u[1]], [u[2]]; A = [[[V[i, j]] for j in range(3)] for i in range(3)]
        for k in range(K):
            new = [(10 * (A[1][j][k] - A[0][j][k]) / (k + 1), (28 * A[0][j][k] - A[1][j][k] - mp.fdot(A[0][j], z[::-1]) - mp.fdot(x, A[2][j][::-1])) / (k + 1), (mp.fdot(A[0][j], y[::-1]) + mp.fdot(x, A[1][j][::-1]) - b83 * A[2][j][k]) / (k + 1)) for j in range(3)]
            nx, ny, nz = 10 * (y[k] - x[k]) / (k + 1), (28 * x[k] - y[k] - mp.fdot(x, z[::-1]) + (2 * s if k == 0 else 0)) / (k + 1), (mp.fdot(x, y[::-1]) - b83 * z[k]) / (k + 1); x.append(nx); y.append(ny); z.append(nz)
            for j in range(3):
                for i in range(3): A[i][j].append(new[j][i])
        return x, y, z, A

    def turn(q, s0, crossings):
        u, V, T, s, word, C = [mp.mpf(0), q[0], q[1]], mp.eye(3), mp.mpf(0), s0, "", []
        for _ in range(crossings):
            first = True
            while True:
                x, y, z, A = series(u, s, V); hit = s * value(x, h) <= 0; t = h
                if hit:
                    p = x[1:] if first else x; lo, hi, f0 = mp.mpf(0), h, value(p, mp.mpf(0))
                    for _ in range(20):
                        m = (lo + hi) / 2; lo, hi = (m, hi) if value(p, m) * f0 > 0 else (lo, m)
                    t = mp.findroot(lambda q_: value(p, q_), (lo + hi) / 2)
                dz = [(k + 1) * z[k + 1] for k in range(K)]; g = [value(dz, t * i / 24) for i in range(25)]
                for i in range(24):
                    if g[i] > 0 >= g[i + 1]: word += "R" if value(x, t * (i + mp.mpf(1) / 2) / 24) > 0 else "L"
                u = [value(x, t), value(y, t), value(z, t)]; T += t; V = mp.matrix([[value(A[i][j], t) for j in range(3)] for i in range(3)]); first = False
                if hit:
                    u[0] = mp.mpf(0); f, g_ = field(u, s), field(u, -s); M = mp.eye(3)
                    for i in range(3): M[i, 0] += (g_[i] - f[i]) / f[0]
                    V = M * V; s = -s; C.append(list(u)); break
        f = field(u, s0); return u, T, mp.matrix([[V[i, j] - f[i] * V[0, j] / f[0] for j in (1, 2)] for i in (1, 2)]), word, C
    for r in rows("tab:L-orbits"):
        w = re.search(r"([LR]{2,})", r[0]).group(1); d = load(w); s0 = 1 if d["segs"][0]["region"] == 2 else -1; q = mp.matrix([mp.mpf(d["switching_points"][0][1]), mp.mpf(d["switching_points"][0][2]) + 27]); n = len(d["segs"])
        for _ in range(6):
            u, T, J, word, C = turn(q, s0, n); step = mp.lu_solve(J - mp.eye(2), mp.matrix([q[0] - u[1], q[1] - u[2]])); q += step
            if mp.norm(step, mp.inf) < mp.mpf(10) ** -35: break
        tr = J[0, 0] + J[1, 1]; m1 = (tr + mp.sqrt(tr ** 2 - 4 * mp.exp(-mp.mpf(41) / 3 * T))) / 2; expect("Table 7, word " + w, word in cyclic(w) and int(r[1].strip("$")) == n)
        [agree("Table 7, %s %s" % (w, k), c, x) for k, c, x in (("period", r[2], T), ("mu1", r[3], m1), ("mu2", r[4], mp.exp(-mp.mpf(41) / 3 * T) / m1))]
        expect("Table 7, asterisk of " + w, ("*" in r[0]) == (min(max(abs(C[0][1] + c[1]), abs(C[0][2] - c[2])) for c in C) < mp.mpf(10) ** -25))


if __name__ == "__main__":
    t0 = time.time()
    for f, what in ((filippov, "Theorem 1.1 and Table 3"), (chua, "Tables 5, 6 and 12"), (lorenz, "Table 7")): f(); print("%s: %d numbers, words and marks compared so far, %d disagreements, %.0f s" % (what, *CHECKED, time.time() - t0), flush=True)
    sys.exit(1 if CHECKED[1] else 0)
