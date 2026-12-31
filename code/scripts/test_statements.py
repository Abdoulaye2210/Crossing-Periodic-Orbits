"""Numerical tests of the statements and formulas of the paper on examples:   python3 test_statements.py [name of a test ...]

These tests are not part of the proofs.  They compare each formula with a second computation that does not use it, so that a
wrong sign, index or constant would show.  The numbers of the results are those of the paper.  One line is printed for each
test; the exit code is 0 if and only if all tests succeed (a few minutes on one core)."""
import os, sys, json, math
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); ROOT = os.path.dirname(CODE)
sys.path.insert(0, CODE); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import numpy as np
import flint
from flint import arb, arb_mat
from numpy.polynomial import chebyshev as C
from scipy.integrate import solve_ivp, quad
from scipy.linalg import expm
from pws import identify
from pws.core import Problem, FloatBackend, ArbBackend
from pws.orbits import integrate_orbit, build_problem
from pws.systems import Field, System, filippov_glr, chua_spiral, chua_double_scroll, lorenz_relay
from pws.proof import prove_existence

MAKE = {"filippov": filippov_glr, "chua_spiral": chua_spiral, "chua_double_scroll": chua_double_scroll, "lorenz_relay": lorenz_relay}; FAIL = []


def expect(what, ok, more=""):
    print("%-112s %s  %s" % (what, "ok" if ok else "FAILED", more), flush=True); FAIL.extend([] if ok else [what])


def setup(name, **kw):
    """the problem and the numerical solution stored for an orbit"""
    d = json.load(open(os.path.join(ROOT, "results", name + ".json"))); S = MAKE[d["system"]](scale=[Fr(s) for s in d["scale"]], **kw); segs = [dict(region=s["region"], plane=(s["plane"][0], Fr(s["plane"][1])), S=s["S"]) for s in d["segs"]]
    return Problem(S, segs, d["m"]), np.array([float.fromhex(h) for h in d["xbar_hex"]]), segs, S


# ---------------------------------------------------------------- operators on a larger truncation
def pad(pr, big, x):
    y = np.zeros(big.N); y[:pr.base] = x[:pr.base]
    for p in range(pr.P):
        for i in range(pr.n): a, b = pr.ia(p, i, 0), big.ia(p, i, 0); y[b:b + pr.m] = x[a:a + pr.m]
    return y


def operator_A(pr, big, A):
    """the operator A of Section 4.1 on the larger truncation, and the positions of the unknowns of the smaller one"""
    idx = np.array(list(range(pr.base)) + [big.ia(p, i, k) for p in range(pr.P) for i in range(pr.n) for k in range(pr.m)]); B = np.zeros((big.N, big.N)); B[np.ix_(idx, idx)] = A
    for p in range(pr.P):
        for i in range(pr.n):
            for k in range(pr.m, big.m): B[big.ia(p, i, k), big.ia(p, i, k)] = 1 / (2 * k)
    return B, idx


def weights(pr):
    w = np.ones(pr.N); wk = 2.0 * 2.0 ** np.arange(pr.m); wk[0] = 1
    for q in range(pr.P * pr.n): w[pr.base + q * pr.m: pr.base + (q + 1) * pr.m] = wk
    return w


def components(pr): s = np.concatenate([np.arange(pr.base), pr.base + pr.m * np.arange(pr.P * pr.n)]); return s, np.concatenate([s[1:], [pr.N]])


def norm(pr, w, v): a = w * np.abs(v); return max(a[s:e].sum() for s, e in zip(*components(pr)))


def lower_norm(pr, w, L):
    """a lower bound of the operator norm on X: for every component of the image an alternating maximization over unit vectors"""
    S, E = components(pr); Lw = w[:, None] * L / w[None, :]; best = 0.0; rng = np.random.default_rng(0)
    for s, e in zip(S, E):
        R = Lw[s:e]
        for t in range(3):
            sg = rng.choice([-1.0, 1.0], e - s) if t else np.sign(R.sum(1) + 1e-300)
            for _ in range(6):
                g = sg @ R; h = np.zeros(pr.N)
                for a, b in zip(S, E): k = a + np.argmax(np.abs(g[a:b])); h[k] = np.sign(g[k])
                y = R @ h; sg = np.sign(y); sg[sg == 0] = 1
            best = max(best, np.abs(y).sum())
    return best


# ---------------------------------------------------------------- Sections 3 to 5 and Lemma 8.3
def chebyshev():
    rng = np.random.default_rng(7); g = np.cos(np.linspace(0, np.pi, 4001)); ok = True
    for k in range(2, 65):
        e = np.zeros(k + 1); e[k] = 1; d2 = C.chebder(e, 2); s = k * k * (k * k - 1) / 3; ok = ok and abs(C.chebval(1.0, d2) - s) < 1e-6 * s and np.abs(C.chebval(g, d2)).max() <= s * (1 + 1e-9) and (C.chebder(e, 1) >= 0).all() and (d2 >= 0).all()
    expect("Lemma 5.1: T_k''(1) = k^2 (k^2 - 1)/3 is the maximum of |T_k''|, nonnegative coefficients, k = 2..64", ok)
    nu = 2.0; w = np.concatenate([r * np.exp(1j * np.linspace(0, 2 * np.pi, 721)) for r in np.linspace(1, nu, 21)]); z = (w + 1 / w) / 2; q = max((np.abs((w ** k + w ** -k) / 2) / nu ** k).max() for k in range(40)); expect("Lemma 3.1(b): |T_k| <= nu^k on the ellipse |z-1| + |z+1| <= nu + 1/nu", q <= 1 + 1e-12 and (np.abs(z - 1) + np.abs(z + 1)).max() <= nu + 1 / nu + 1e-12, "largest quotient %.6f" % q)
    a = rng.normal(size=12) * 0.5 ** np.arange(12); c = 2 * a; c[0] = a[0]; dc = C.chebder(c); d = dc / 2; d[0] = dc[0]; d = np.concatenate([d, [0, 0, 0]]); e1 = max(abs(2 * k * a[k] - (d[k - 1] - d[k + 1])) for k in range(1, 12))
    I = C.chebint(c); e2 = abs(C.chebval(1, I) - C.chebval(-1, I) - (2 * a[0] - 4 * sum(a[k] / (k * k - 1) for k in range(2, 12, 2)))); b = rng.normal(size=9) * 0.6 ** np.arange(9); cb = 2 * b; cb[0] = b[0]; pr = C.chebmul(c, cb); conv = np.array(FloatBackend().conv(a, b, 20)); e3 = abs(conv[0] - pr[0]) + np.abs(2 * conv[1:] - pr[1:]).max(); nn = lambda v: abs(v[0]) + np.sum(2 * nu ** np.arange(1, len(v)) * np.abs(v[1:]))
    expect("Lemma 3.1(c), (d), eq. (6.2): products, derivatives and integrals of Chebyshev series", max(e1, e2, e3) < 1e-12 and nn(conv) <= nn(a) * nn(b), "%.1e %.1e %.1e" % (e1, e2, e3))
    best = 0.0
    for S in (2, 3, 4, 5):
        for l in range(S):
            for k in range(40): v = [Fr(0)] * (k + 1); v[k] = Fr(1) if k == 0 else Fr(1, 2 ** (k + 1)); best = max(best, float(identify.norm(identify.restrict(v, S, l))))
    expect("Lemma 8.3: norms of the restrictions of the unit vectors, 2 to 5 parts", best <= 3 + 2 * 5 ** .5, "largest %.3f, bound %.3f" % (best, 3 + 2 * 5 ** .5))
    bk = FloatBackend(); w1 = w2 = 0.0; m = 16; zero = 0.0
    for _ in range(300):
        a = np.zeros(3 * m); a[:m] = rng.normal(size=m) * rng.uniform(.3, 1) ** np.arange(m); v = np.zeros(3 * m); kk = rng.integers(m, 3 * m, size=2); v[kk] = rng.normal(size=2) * 0.5 ** kk; cv = np.array(bk.conv(a, v, m + 1)); nv = np.sum(2 * 2.0 ** np.arange(3 * m) * np.abs(v)); zero = max(zero, abs(cv[0]))
        for k in range(1, m + 1): w1 = max(w1, abs(cv[k]) / (max(abs(a[s]) / (2 * 2.0 ** (s + k)) for s in range(m - k, m)) * nv))
        v = rng.normal(size=3 * m + 2) * rng.uniform(.3, .6) ** np.arange(3 * m + 2); w2 = max(w2, sum(2.0 ** k / k * abs(v[k + 1] - v[k - 1]) for k in range(m, 3 * m + 1)) / (2.5 / (2 * m) * nn(v)))
    expect("Lemmas 4.4 and 4.5: left side divided by the bound, 300 random sequences", w1 <= 1 + 1e-12 and w2 <= 1 and zero < 1e-13, "largest %.3f and %.3f" % (w1, w2))
    pr, xb, _, _ = setup("F2"); v = rng.normal(size=pr.N) * 1e-1 / weights(pr); F = pr.F_float; D = pr.DF_float(xb) @ v; e = np.abs(D - (8 * (F(xb + v) - F(xb - v)) - (F(xb + 2 * v) - F(xb - 2 * v))) / 12).max() / np.abs(D).max(); expect("Section 6.4: DF(x)v from four values of F", e < 1e-12, "%.1e" % e)


def bounds():
    """Theorem 4.2 against the operators on a truncation that is two or three times larger; Y with 200 bits"""
    for name, mult in (("F1", 3), ("F2", 3), ("S1", 3), ("S01", 3), ("D1", 3), ("D3", 2)):
        pr, xb, segs, S = setup(name); res = prove_existence(pr, xb, polish=0, verbose=False, keep_A=True); big = Problem(S, segs, mult * pr.m); X = pad(pr, big, xb); AA, idx = operator_A(pr, big, res["A"]); w = weights(big); D = big.DF_float(X); Ad = np.zeros_like(D); Ad[np.ix_(idx, idx)] = D[np.ix_(idx, idx)]
        for p in range(pr.P):
            for i in range(pr.n):
                for k in range(pr.m, big.m): Ad[big.ia(p, i, k), big.ia(p, i, k)] = 2 * k
        Z1 = lower_norm(big, w, AA @ (D - Ad)); rng = np.random.default_rng(1); worst = 0.0
        for r in (1e-3, 1e-1, 1.0, 10.0):
            for t in range(3):
                b = np.zeros(big.N); b[:big.base] = r * rng.choice([-1, 1], big.base)
                for s in components(big)[0][big.base:]: u = s + (0 if t == 0 else rng.integers(0, pr.m)); b[u] = r * rng.choice([-1, 1]) / w[u]
                worst = max(worst, lower_norm(big, w, AA @ (big.DF_float(X + b) - D)) / (res["Z2"] * r + res["Z3"] * r * r))
        flint.ctx.prec = 200; Fb = big.F(ArbBackend(), [arb(float(v)) for v in X]); u = arb_mat(pr.N, pr.N, [arb(float(v)) for v in res["A"].ravel()]) * arb_mat(pr.N, 1, [Fb[i] for i in idx]); val = np.zeros(big.N); val[idx] = [float(u[i, 0].abs_upper()) for i in range(pr.N)]
        for p in range(pr.P):
            for i in range(pr.n):
                for k in range(pr.m, big.m): q = big.ia(p, i, k); val[q] = float(Fb[q].abs_upper()) / (2 * k)
        Y = norm(big, w, val); expect("Theorem 4.2, %-4s: |A F(x)| and Y; |A (DF - A+)| and Z_1; Z_2 r + Z_3 r^2" % name, Y <= res["Y"] * (1 + 1e-9) and Z1 <= res["Z1"] and worst <= 1, "%.3e <= %.3e; at least %.4f, Z_1 = %.4f; largest ratio %.3f" % (Y, res["Y"], Z1, res["Z1"], worst))


def parameter():
    """Proposition 4.6: the bound Z_beta against the norm of A d/dbeta DF at points of the ball of radius 2 rho"""
    for name in ("F1", "F2"):
        pr, xb, segs, S = setup(name); res = prove_existence(pr, xb, polish=0, verbose=False, keep_A=True); b0 = S.info["beta"]; big = [Problem(filippov_glr(scale=S.scale, beta=b0 + s), segs, 2 * pr.m) for s in (-1, 1)]; X = pad(pr, big[0], xb); AA, idx = operator_A(pr, big[0], res["A"]); w = weights(big[0]); rho = 0.05; rng = np.random.default_rng(2); low = 0.0; lay = res["lay"]
        wk = weights(pr); na = [np.sum((wk * np.abs(xb))[pr.ia(0, i, 0): pr.ia(0, i, 0) + pr.m]) for i in range(2)]; lam = abs(xb[pr.ilam(0)]); Zb = max(sum((float(res["Nn"][I, i]) + (2.5 / (2 * pr.m) if I == lay.comp_seq(0, i) else 0)) * (na[i] + lam + 4 * rho) for i in range(2)) for I in range(lay.ncomp))
        for t in range(6):
            b = np.zeros(len(X)); b[:pr.base] = 2 * rho * rng.choice([-1, 1], pr.base)
            for s in components(big[0])[0][pr.base:]: u = s + (0 if t == 0 else rng.integers(0, pr.m)); b[u] = 2 * rho * rng.choice([-1, 1]) / w[u]
            low = max(low, lower_norm(big[0], w, AA @ (big[1].DF_float(X + b) - big[0].DF_float(X + b)) / 2))
        expect("Section 4.3, %s: |A d/dbeta DF(x)| and the bound Z_beta" % name, low <= Zb, "at least %.3f, bound %.3f" % (low, Zb))


# ---------------------------------------------------------------- Section 6: multipliers
def returns(S, segs, th):
    """the return map in the scaled variables, by DOP853 with event location"""
    n = S.n; free = lambda j: [i for i in range(n) if i != segs[j]["plane"][0]]; u = np.zeros(n); u[segs[0]["plane"][0]] = float(segs[0]["plane"][1]); u[free(0)] = th; M = len(segs)
    for j, sg in enumerate(segs):
        k, s = segs[(j + 1) % M]["plane"]; sgn = [e for (kk, e, v) in S.regions[sg["region"]] if (kk, v) == (k, s)][0]; f = S.fields[sg["region"]]; ev = lambda t, y: y[k] - float(s); ev.terminal = True; ev.direction = -sgn
        sol = solve_ivp(lambda t, y: f.eval_float(y), (0, 100), u, method="DOP853", rtol=1e-13, atol=1e-14, events=ev, first_step=1e-5); u = sol.y_events[0][0].copy(); u[k] = float(s)
    return u[free(0)]


def return_derivative(pr, xb, segs, S, h=2e-5):
    q = pr.n - 1; th = np.array(xb[:q]); D = np.empty((q, q))
    for c in range(q):
        e = np.zeros(q); e[c] = h * max(1.0, abs(th[c])); D[:, c] = (returns(S, segs, th + e) - returns(S, segs, th - e)) / (2 * e[c])
    return D


def four_dimensional():
    """an example in dimension four: the Lorenz system with a relay and a variable w with w' = x + x z/10 - 3 w/2, where the term w/5 is added
    to the equation of y (z is shifted as in systems.py); the periodic orbit that continues LR is found by Newton's method for the return map"""
    _, x3, segs, S3 = setup("LR"); fields = {}
    for r, f in S3.fields_orig.items():
        B = [list(row) + [0] for row in f.B] + [[1, 0, 0, Fr(-3, 2)]]; B[1][3] = Fr(1, 5); fields[r] = Field(4, list(f.b) + [0], B, {**f.Q, (3, 0, 2): Fr(1, 10)})
    S = System("lorenz_relay_4", 4, fields, S3.regions_orig, scale=list(S3.scale) + [1]); th = np.append(x3[:2], 0.0)
    for _ in range(20):
        D = np.column_stack([(returns(S, segs, th + e) - returns(S, segs, th - e)) / 2e-5 for e in 1e-5 * np.eye(3)]); s = np.linalg.solve(D - np.eye(3), returns(S, segs, th) - th); th = th - s
        if np.abs(s).max() < 1e-10: break
    pr, x = build_problem(S, integrate_orbit(S, np.insert(th, 0, 0.0), segs[0]["region"], 1.0), 32, S_list=[sg["S"] for sg in segs]); return pr, pr.newton(x), segs, S


def multipliers():
    """Theorems 6.3 and 6.5 against difference quotients of the return map; Theorem 6.4 with the exact flow"""
    for name in ("F1", "F2", "LR", "LLR", "dimension 4"):
        pr, xb, segs, S = four_dimensional() if name == "dimension 4" else setup(name); DP = return_derivative(pr, xb, segs, S); n, M = pr.n, pr.M; th, lam, a = pr.unpack(list(xb)); bk = FloatBackend(); val = 0.0; quo = 1.0
        for p, (j, _) in enumerate(pr.pieces):
            f = S.fields[segs[j]["region"]]; ints = [2 * a[p][i][0] - 4 * sum(a[p][i][k] / (k * k - 1) for k in range(2, pr.m, 2)) for i in range(n)]; val += lam[j] * (2 * float(f.trace()) + sum(float(v) * ((ints[lp] if i == l else 0) + (ints[l] if i == lp else 0)) for (i, l, lp), v in f.Q.items()))
        for j in range(M):
            f = S.fields[segs[j]["region"]]; k0, k1 = segs[j]["plane"][0], segs[(j + 1) % M]["plane"][0]; quo *= f.eval_float(pr.entry_point(bk, j, th[j]))[k0] / f.eval_float(pr.entry_point(bk, (j + 1) % M, th[(j + 1) % M]))[k1]
        det = math.exp(val) * quo; scale = np.abs(np.linalg.eigvals(DP)).max() ** max(1, n - 2); e1 = abs(np.linalg.det(DP) - det) / scale
        J = pr.DF_float(xb); K = np.empty((n - 1, n - 1))
        for c, i in enumerate(pr.th_coords[0]): r = np.zeros(pr.N); r[pr.ieta(M - 1, i)] = 1; K[:, c] = np.linalg.solve(J, r)[:n - 1]
        e2 = np.abs(np.eye(n - 1) + np.linalg.inv(K) - DP).max() / np.abs(DP).max(); expect("Theorem 6.3 (determinant) and Theorem 6.5 (DP = I + K^{-1}), %s" % name, e1 < 1e-5 and e2 < 1e-5, "%.1e %.1e" % (e1, e2))
    rng = np.random.default_rng(3)
    for name in ("S01", "D1", "D3"):
        pr, xb, segs, S = setup(name); M = pr.M; tau = [2 * segs[j]["S"] * xb[pr.ilam(j)] for j in range(M)]; B = [np.array([[float(v) for v in row] for row in S.fields[s["region"]].B]) for s in segs]; b = [np.array([float(v) for v in S.fields[s["region"]].b]) for s in segs]; aug = [np.block([[B[j], b[j][:, None]], [np.zeros((1, 4))]]) for j in range(M)]
        def ret(th):
            u = np.zeros(3); k = segs[0]["plane"][0]; u[k] = float(segs[0]["plane"][1]); u[[i for i in range(3) if i != k]] = th
            for j in range(M):
                k, s = segs[(j + 1) % M]["plane"]; t = tau[j]
                for _ in range(8): v = (expm(aug[j] * t) @ np.append(u, 1))[:3]; t -= (v[k] - float(s)) / (B[j] @ v + b[j])[k]
                u = (expm(aug[j] * t) @ np.append(u, 1))[:3]
            return u[[i for i in range(3) if i != k]]
        D = np.empty((2, 2)); th = np.array(xb[:2])
        for c in range(2): e = np.zeros(2); e[c] = 1e-6; D[:, c] = (ret(th + e) - ret(th - e)) / 2e-6
        Mo = np.eye(3)
        for j in range(M): Mo = expm(B[j] * tau[j]) @ Mo
        big = abs(np.trace(Mo)) + 1; e1 = abs(np.trace(D) - (np.trace(Mo) - 1)) / big; e2 = abs(np.linalg.det(Mo) / math.exp(sum(tau[j] * np.trace(B[j]) for j in range(M))) - 1); r = 1e-5; Ph = [expm(B[j] * tau[j]) for j in range(M)]; ni = lambda A: np.abs(A).sum(1).max(); d = [0.0]; worst = 0.0
        def prod(i, j):
            P = np.eye(3)
            for l in range(j, i + 1): P = Ph[l] @ P
            return P
        for i in range(1, M + 1): d.append(sum(ni(prod(i - 1, j - 1)) * (math.exp(2 * segs[j - 1]["S"] * r * ni(B[j - 1])) - 1) * (ni(prod(j - 2, 0)) + d[j - 1]) for j in range(1, i + 1)))
        for _ in range(200):
            P = np.eye(3)
            for j in range(M): P = expm(B[j] * (tau[j] + 2 * segs[j]["S"] * r * rng.choice([-1, 1]))) @ P
            worst = max(worst, ni(P - Mo) / d[M])
        expect("Theorem 6.4 (trace and determinant) and eq. (6.5), %s" % name, e1 < 1e-5 and e2 < 1e-3 and worst <= 1, "%.1e %.1e, |M - Mbar| / d_M at most %.3f" % (e1, e2, worst))


def norms():
    """the norms in the proof of Lemma 6.2"""
    rng = np.random.default_rng(3); bad = 0
    def series(A, v, a0):
        s = 0.0; f = 1.0; v = np.array(v, float)
        for _ in range(4000):
            t = f * np.linalg.norm(v); s += t; v = A @ v; f /= a0
            if t < 1e-14 * s: break
        return s
    for _ in range(200):
        d = rng.integers(1, 5); Q = rng.normal(size=(d, d)); r = rng.uniform(0.2, 0.95); A = Q @ (np.diag(rng.uniform(-r, r, d)) + np.triu(rng.normal(size=(d, d)), 1)) @ np.linalg.inv(Q); a0 = (1 + r) / 2; bad += sum(series(A, A @ v, a0) > a0 * series(A, v, a0) * (1 + 1e-9) for v in rng.normal(size=(3, d)))
        U = Q @ (np.diag(rng.uniform(1.5, 3, d) * rng.choice([-1, 1], d)) + np.triu(rng.normal(size=(d, d)), 1)) @ np.linalg.inv(Q); b = 1.4; Ui = np.linalg.inv(U); bad += sum(series(Ui, U @ v, 1 / b) < b * series(Ui, v, 1 / b) * (1 - 1e-9) for v in rng.normal(size=(3, d)))
    expect("Lemma 6.2: |A xi|_* <= kappa_0 |xi|_*, |A y| <= a |y| and |A x| >= b |x| for the adapted norms", bad == 0)


# ---------------------------------------------------------------- Sections 7.1 and 8
def scaling():
    rho = lambda A: np.abs(np.linalg.eigvals(np.abs(A))).max(); rows = lambda A, d: (np.abs(A) * d[None, :] / d[:, None]).sum(1).max(); mats = lambda S: [np.array([[float(x) for x in r] for r in f.B]) for f in S.fields_orig.values()]
    for name, S, d in (("(1.2)", chua_spiral(), np.array([1, .5, 3])), ("(1.3)", chua_double_scroll(), np.array([1, .4, 1]))):
        A = mats(S); one = np.ones(3); expect("Section 7.1: row sums and spectral radii for Chua's circuit " + name, max(rows(a, d) for a in A) < max(rows(a, one) for a in A), "row sums %.4f -> %.4f, spectral radii %s" % (max(rows(a, one) for a in A), max(rows(a, d) for a in A), ", ".join("%.4f" % rho(a) for a in A)))
    A = mats(filippov_glr()); g = np.exp(np.linspace(-6, 6, 240001)); f = np.max([np.maximum(abs(a[0, 0]) + abs(a[0, 1]) * g, abs(a[1, 1]) + abs(a[1, 0]) / g) for a in A], axis=0); d = np.array([1, .3]); expect("Section 7.1: Filippov system, row sums with d = (1, 3/10), without scaling, and for the best scaling", True, "%s; %s; %.4f at d_2 = %.4f" % (" ".join("%.4f" % rows(a, d) for a in A), " ".join("%.4f" % rows(a, np.ones(2)) for a in A), f.min(), g[f.argmin()]))


def sliding():
    """Lemma 8.1 for beta = 0.83061: solutions that start near Gamma_0 reach it in finite time; the time on the sliding segment"""
    ep, al = 5e-5, 0.1; p = 0.83061 + ep; d = json.load(open(os.path.join(ROOT, "verified_extra", "G0.json"))); tp = d["landing"][0]; g1 = lambda t, u: [p * u[0] + u[1], -u[0] + p * u[1]]; g2 = lambda t, u: [-u[0] + u[1] / al + ep * u[0] ** 2, -al * u[0] - u[1] + ep * (u[0] ** 2 + u[1] ** 2)]
    N1 = lambda x: p - x; N2 = lambda x: -al * x - 1 + ep * (x * x + 1); v = lambda x: (N1(x) * g2(0, [x, 1])[0] - N2(x) * g1(0, [x, 1])[0]) / (N1(x) - N2(x)); T3 = quad(lambda x: 1 / v(x), tp, p, epsabs=1e-13)[0]; x = np.linspace(-1, p, 1001); ok = all(N2(t) < 0 and N1(t) >= -1e-15 and v(t) > 0 and g1(0, [t, 1])[0] > 0 and g2(0, [t, 1])[0] > 0 for t in x)
    expect("Lemma 8.1(a): signs on the segment, time of the sliding motion", ok and abs(T3 - d["sliding_time"][0]) < 1e-11, "T_3 = %.12f" % T3); up = lambda t, u: u[1] - 1; up.terminal = True; up.direction = 1; dn = lambda t, u: u[1] - 1; dn.terminal = True; dn.direction = -1; kw = dict(method="DOP853", rtol=1e-11, atol=1e-12, first_step=1e-6)
    a = solve_ivp(g1, (0, 20), [p, 1.0], events=up, dense_output=True, **kw); b = solve_ivp(g2, (0, 20), [a.y_events[0][0][0], 1.0], events=dn, dense_output=True, **kw); T1, T2 = a.t_events[0][0], b.t_events[0][0]; pts = np.vstack([a.sol(np.linspace(0, T1, 150)).T, b.sol(np.linspace(0, T2, 60)).T, np.column_stack([np.linspace(tp, p, 20), np.ones(20)])]); rng = np.random.default_rng(6); late = 0.0; bad = 0
    for q in pts:
        for _ in range(3):
            u = q + rng.uniform(-0.02, 0.02, 2); t = 0.0; done = False
            for _ in range(6):
                if abs(u[1] - 1) < 1e-13 and N1(u[0]) >= 0 >= N2(u[0]): done = -1 < u[0] <= p; break
                below = u[1] < 1 or (abs(u[1] - 1) < 1e-13 and N1(u[0]) < 0 and N2(u[0]) < 0); s = solve_ivp(g1 if below else g2, (0, 20), u, events=up if below else dn, **kw); t += s.t_events[0][0]; u = s.y_events[0][0].copy(); u[1] = 1.0
            bad += not done; late = max(late, t)
    expect("Lemma 8.1(b): %d solutions that start closer than 0.03 to Gamma_0 reach the sliding segment at a point with -1 < u_1 <= p" % (3 * len(pts)), bad == 0 and late < T1 + T2 + 1, "after a time of at most %.3f, T_1 + T_2 = %.3f" % (late, T1 + T2))


def symmetry():
    """Lemma 8.4(b): F(J_t x) for random x"""
    rng = np.random.default_rng(8); SW = {"chua_double_scroll": ({1: 3, 2: 2, 3: 1}, (-1, -1, -1)), "lorenz_relay": ({1: 2, 2: 1}, (-1, -1, 1))}
    for name in ("D0", "D5", "LR"):
        pr, xb, segs, S = setup(name); sw, jj = SW[S.name]; M, n, m = pr.M, pr.n, pr.m; T = [t for t in range(M) if all(segs[(j + t) % M]["region"] == sw[segs[j]["region"]] and segs[(j + t) % M]["S"] == segs[j]["S"] and segs[(j + t) % M]["plane"] == (segs[j]["plane"][0], jj[segs[j]["plane"][0]] * segs[j]["plane"][1]) for j in range(M))]; worst = 0.0
        for t in T:
            x = rng.normal(size=pr.N) / weights(pr); y = np.empty(pr.N); F = pr.F_float(x); G = np.empty(pr.N)
            for j in range(M):
                jt = (j + t) % M; y[pr.ilam(jt)] = x[pr.ilam(j)]
                for q, i in enumerate(pr.th_coords[j]): y[pr.ith(jt, q)] = jj[i] * x[pr.ith(j, q)]
                for i in range(n):
                    G[pr.ieta(jt, i)] = jj[i] * F[pr.ieta(j, i)]
                    for s in range(segs[j]["S"]): a, b = pr.ia(pr.first_piece[j] + s, i, 0), pr.ia(pr.first_piece[jt] + s, i, 0); y[b:b + m] = jj[i] * x[a:a + m]; G[b:b + m] = jj[i] * F[a:a + m]
            worst = max(worst, np.abs(pr.F_float(y) - G).max(), abs(norm(pr, weights(pr), y) - norm(pr, weights(pr), x)))
        expect("Lemma 8.4(b): F(J_t x) is F(x) with permuted equations and changed signs, %s, shifts %s" % (name, T), len(T) > 0 and worst < 1e-11, "%.1e" % worst)


if __name__ == "__main__":
    for t in (chebyshev, bounds, parameter, multipliers, norms, scaling, sliding, symmetry):
        if len(sys.argv) < 2 or t.__name__ in sys.argv[1:]: t()
    print("%d test(s) failed" % len(FAIL)); sys.exit(1 if FAIL else 0)
