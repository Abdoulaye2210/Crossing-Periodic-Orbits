"""Verification of the four orbits of the Filippov system in exact arithmetic.

The program was written from the text of the paper and shares no code with the package pws.  It uses only the integers
and fractions of Python: the coefficients of the numerical solution are dyadic rationals, the coefficients of the
fields are rationals and the weight nu = 2 is an integer, so all the bounds of Theorem 4.2, the sign of the radii
polynomial and the conditions of Theorem 5.3 are evaluated without any rounding.  NumPy is used once, to produce the
matrix A_m (any real matrix is allowed in Theorem 4.1); its entries are then used exactly.
    python3 exact_check.py [F1 F2 F3 G0]                                                                       """
import os, sys, json, time
from math import gcd
from fractions import Fraction as Q
import numpy as np
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results")

BETA, EPS, ALPHA = Q(83061, 100000), Q(5, 100000), Q(1, 10)
D = (Q(1), Q(3, 10))                                   # scaling u_i = d_i v_i
B0 = BETA + EPS
# fields in the original variables: constant, linear part, quadratic part {(l, l'): coefficient}
G = {1: ((Q(0), Q(0)), ((B0, Q(1)), (Q(-1), B0)), ({}, {})),
     2: ((Q(0), Q(0)), ((Q(-1), 1 / ALPHA), (-ALPHA, Q(-1))), ({(0, 0): EPS}, {(0, 0): EPS, (1, 1): EPS}))}


def scaled(g):
    b, B, C = g
    return (tuple(b[i] / D[i] for i in (0, 1)), tuple(tuple(B[i][l] * D[l] / D[i] for l in (0, 1)) for i in (0, 1)),
            tuple({k: v * D[k[0]] * D[k[1]] / D[i] for k, v in C[i].items()} for i in (0, 1)))


F = {s: scaled(G[s]) for s in G}
LINE = Q(1) / D[1]                                     # the switching line u_2 = 1 in the scaled variables
EPSREG = {1: -1, 2: 1}                                 # R_1 = {u_2 < 1}, R_2 = {u_2 > 1}


def dyadic(v):
    """integers X and an exponent s with v = X / 2^s"""
    fr = [Q(float(t)) for t in v]
    s = max(f.denominator.bit_length() - 1 for f in fr)
    return [int(f.numerator) * (1 << s) // f.denominator for f in fr], s


def conv(a, b, K):
    """(a*b)_k = sum over k1 + k2 = k of a_|k1| b_|k2|, k = 0..K-1 (integers)"""
    m = len(a); out = []
    for k in range(K):
        t = 0
        for k1 in range(-(m - 1), m):
            k2 = k - k1
            if -m < k2 < m:
                t += a[abs(k1)] * b[abs(k2)]
        out.append(t)
    return out


def check(name):
    t0 = time.time()
    d = json.load(open(os.path.join(RES, name + ".json")))
    m = d["m"]; n, M = 2, 2; P = 2; N = M * n + P * n * m
    xf = [float.fromhex(h) for h in d["xbar_hex"]]
    assert len(xf) == N
    regions = [1, 2] if name == "G0" else [s["region"] for s in d["segs"]]
    open_chain = name == "G0"
    X, sx = dyadic(xf); one = 1 << sx
    th = X[0:2]; lam = X[2:4]
    a = [[X[4 + (p * n + i) * m: 4 + (p * n + i) * m + m] for i in range(n)] for p in range(P)]
    line = LINE * one
    # common denominator of the coefficients of the fields and of the line
    den = 1
    for s in F:
        for v in list(F[s][0]) + [w for r in F[s][1] for w in r] + [w for c in F[s][2] for w in c.values()] + [LINE, B0]:
            den = den * v.denominator // gcd(den, v.denominator)
    I = lambda q: int(q * den)
    B = {s: [[I(F[s][1][i][l]) for l in range(n)] for i in range(n)] for s in F}
    C = {s: [{k: I(v) for k, v in F[s][2][i].items()} for i in range(n)] for s in F}
    # c = coefficients of g(gamma), with denominator den * 2^(2 sx)
    c = []
    for p in range(P):
        s = regions[p]; cp = []
        for i in range(n):
            t = [0] * (2 * m + 2)
            for l in range(n):
                for k in range(m):
                    t[k] += B[s][i][l] * a[p][l][k] * one
            for (l, l2), v in C[s][i].items():
                q = conv(a[p][l], a[p][l2], 2 * m - 1)
                for k in range(2 * m - 1):
                    t[k] += v * q[k]
            cp.append(t)
        c.append(cp)
    em = lambda v: v[0] + 2 * sum(v[k] if k % 2 == 0 else -v[k] for k in range(1, m))
    ep = lambda v: v[0] + 2 * sum(v[1:])
    # F_m(xbar) with denominator den * 2^(3 sx);  order of the equations: eta_1, eta_2, then f^p_{i,k}
    S3 = den * one * one                                # factor that turns x * 2^sx into the common denominator
    point = lambda j, i: Q(th[j]) if i == 0 else line    # q_j(theta_j) times 2^sx
    Fm = [0] * N; ne = M * n
    for j in range(M):
        for i in range(n):
            Fm[j * n + i] = int((Q(ep(a[j][i])) - point((j + 1) % M, i)) * S3)
    for p in range(P):
        for i in range(n):
            start = point(p, i)
            if open_chain and p == 0:
                start = (B0 / D[0] if i == 0 else LINE) * one
            Fm[ne + (p * n + i) * m] = int((Q(em(a[p][i])) - start) * S3)
            for k in range(1, m):
                Fm[ne + (p * n + i) * m + k] = 2 * k * a[p][i][k] * S3 + lam[p] * (c[p][i][k + 1] - c[p][i][k - 1])
    # DF_m(xbar) with denominator S2 = den * 2^(2 sx), stored by columns as lists of (row, value)
    S2 = den * one * one; col = [[] for _ in range(N)]
    for j in range(M):                                  # theta_j enters q_j, in eta_{j-1} and in f^j_0
        col[j].append((((j - 1) % M) * n, -S2))
        if not (open_chain and j == 0):
            col[j].append((ne + (j * n) * m, -S2))
        for i in range(n):                              # lambda_j
            for k in range(1, m):
                v = c[j][i][k + 1] - c[j][i][k - 1]
                if v:
                    col[2 + j].append((ne + (j * n + i) * m + k, v))
    for p in range(P):
        s = regions[p]
        for l in range(n):
            for q in range(m):
                u = 4 + (p * n + l) * m + q; w = 1 if q == 0 else 2
                col[u].append((p * n + l, w * S2)); col[u].append((ne + (p * n + l) * m, (w if q % 2 == 0 else -w) * S2))
                for i in range(n):
                    # derivative of c_{i,k} with respect to a_{l,q}
                    dc = [0] * (m + 2)
                    if q < m + 1:
                        dc[q] += B[s][i][l] * one * one
                    for (l1, l2), v in C[s][i].items():
                        for (x_, y_) in ((l1, l2), (l2, l1)):
                            if x_ == l:                  # the factor a_{x_} varies, a_{y_} is fixed
                                b_ = a[p][y_]
                                for k in range(m + 1):
                                    t = b_[abs(k - q)] if abs(k - q) < m else 0
                                    if q > 0 and k + q < m:
                                        t += b_[k + q]
                                    dc[k] += v * t * one
                    for k in range(1, m):
                        v = lam[p] * ((dc[k + 1] - dc[k - 1]) // one) + (2 * k * S2 if (i == l and k == q) else 0)
                        if v:
                            col[u].append((ne + (p * n + i) * m + k, v))
    # A_m: numerical inverse, used exactly
    J = np.zeros((N, N))
    for u in range(N):
        for e, v in col[u]:
            J[e, u] += float(Q(v, S2))
    Af = np.linalg.inv(J); Ai, sa = dyadic(Af.ravel()); A = [Ai[r * N:(r + 1) * N] for r in range(N)]
    # components: 0..3 scalars, 4.. sequences (p, i);  weights omega_0 = 1, omega_k = 2^(k+1)
    comp = [0, 1, 2, 3] + [4 + (u - 4) // m for u in range(4, N)]; idx = [0] * 4 + [(u - 4) % m for u in range(4, N)]
    om = lambda k: 1 if k == 0 else 1 << (k + 1)
    w = [1] * 4 + [om(k) for k in idx[4:]]; nc = 4 + P * n
    dA = 1 << sa
    seq = [(p, i) for p in range(P) for i in range(n)]
    nrm = {(p, i): Q(sum(om(k) * abs(a[p][i][k]) for k in range(m)), one) for (p, i) in seq}
    qq = {}; bb = {}; tt = {}; lamb = [Q(abs(v), one) for v in lam]
    for (p, i) in seq:
        s = regions[p]
        qq[p, i] = sum((abs(v) for v in F[s][2][i].values()), Q(0))
        bb[p, i] = sum((abs(v) for v in F[s][1][i]), Q(0)) + sum((abs(v) * (nrm[p, k[0]] + nrm[p, k[1]]) for k, v in F[s][2][i].items()), Q(0))
        tt[p, i] = sum((Q(2 ** k, k) * abs(c[p][i][k + 1] - c[p][i][k - 1]) for k in range(m, 2 * m)), Q(0)) / (den * one * one)
    # Y
    AF = [sum(x * y for x, y in zip(A[u], Fm)) for u in range(N)]
    Y = [0] * nc
    for u in range(N):
        Y[comp[u]] += w[u] * abs(AF[u])
    Y = [Q(v, dA * den * one ** 3) for v in Y]
    for z, (p, i) in enumerate(seq):
        Y[4 + z] += lamb[p] * tt[p, i]
    Y = max(Y)
    # Z0
    big = 1 << (m + 1); Z0 = [[0] * nc for _ in range(nc)]
    for u2 in range(N):
        cs = [0] * nc
        rows = [e for e, v in col[u2]]; vals = [v for e, v in col[u2]]
        for u in range(N):
            Au = A[u]; t = sum(Au[e] * v for e, v in zip(rows, vals))
            t = (dA * S2 if u == u2 else 0) - t
            cs[comp[u]] += w[u] * abs(t)
        f = big // w[u2]
        for cc in range(nc):
            if cs[cc] * f > Z0[cc][comp[u2]]:
                Z0[cc][comp[u2]] = cs[cc] * f
    Z0 = max(Q(sum(r), big * dA * S2) for r in Z0)
    # W and Z1
    W = [Q(0)] * N; mm = Q(1, 2 ** m)
    for e in range(M * n):
        W[e] = mm
    for (p, i) in seq:
        s = regions[p]
        h = lambda l, k: max(Q(abs(a[p][l][r]), one) / 2 ** (r + k + 1) for r in range(max(0, m - k), m))
        Yh = [Q(0)] * (m + 1)
        for k in range(1, m + 1):
            Yh[k] = sum((abs(v) * (h(ll[0], k) + h(ll[1], k)) for ll, v in F[s][2][i].items()), Q(0))
        Yh[m] += mm / 2 * sum(abs(v) for v in F[s][1][i])
        W[ne + (p * n + i) * m] = mm                    # one piece per segment
        for k in range(1, m):
            W[ne + (p * n + i) * m + k] = lamb[p] * (Yh[k + 1] + Yh[k - 1])
    dW = 1
    for v in W:
        dW = dW * v.denominator // gcd(dW, v.denominator)
    Wi = [int(v * dW) for v in W]; Z1 = [0] * nc
    for u in range(N):
        Z1[comp[u]] += w[u] * sum(abs(x) * y for x, y in zip(A[u], Wi))
    Z1 = [Q(v, dA * dW) for v in Z1]; tail = Q(5, 2) / (2 * m)
    for z, (p, i) in enumerate(seq):
        Z1[4 + z] += tt[p, i] + lamb[p] * tail * bb[p, i]
    Z1 = max(Z1)
    # N_{c,(p,i)}, Z2, Z3
    Z2 = [Q(0)] * nc; Z3 = [Q(0)] * nc
    for z, (p, i) in enumerate(seq):
        off = ne + (p * n + i) * m; best = [0] * nc
        for q in range(m + 1):
            cs = [0] * nc
            for u in range(N):
                v = (A[u][off + q - 1] if 2 <= q <= m else 0) - (A[u][off + q + 1] if q <= m - 2 else 0)
                cs[comp[u]] += w[u] * abs(v)
            f = big // om(q)
            for cc in range(nc):
                best[cc] = max(best[cc], cs[cc] * f)
        for cc in range(nc):
            NN = Q(best[cc], big * dA)
            Z2[cc] += NN * 2 * (bb[p, i] + lamb[p] * qq[p, i]); Z3[cc] += NN * 3 * qq[p, i]
        Z2[4 + z] += tail * 2 * (bb[p, i] + lamb[p] * qq[p, i]); Z3[4 + z] += tail * 3 * qq[p, i]
    Z2 = max(Z2); Z3 = max(Z3)
    r = Q(float(d["r_min"])) * Q(1001, 1000)             # slightly larger than the stored radius
    pr = Z3 * r ** 3 + Z2 * r ** 2 - (1 - Z0 - Z1) * r + Y
    assert pr < 0, "p(r) >= 0"
    # ---- itinerary: boxes of second order, exact rational end points
    boxes_used = []
    for p in range(P):
        s = regions[p]; e_ = EPSREG[s]; assert Q(lam[p], one) - r > 0
        co = [[Q(v, one) for v in a[p][i]] for i in range(n)]
        V2 = [2 * sum((abs(co[i][k]) * Q(k * k * (k * k - 1), 3) for k in range(2, m)), Q(0)) for i in range(n)]
        ok = False
        for L in (8, 16, 32, 64, 128):
            U = []
            for l in range(L):
                t = Q(2 * l + 1, L) - 1; T0, T1 = Q(1), t; U0, U1 = Q(1), 2 * t     # T_k and U_k at t
                val = [co[i][0] + 2 * co[i][1] * t for i in range(n)]; der = [2 * co[i][1] for i in range(n)]
                for k in range(2, m):
                    T0, T1 = T1, 2 * t * T1 - T0
                    for i in range(n):
                        val[i] += 2 * co[i][k] * T1; der[i] += 2 * co[i][k] * k * U1
                    U0, U1 = U1, 2 * t * U1 - U0
                rad = [abs(der[i]) / L + V2[i] / (2 * L * L) + r for i in range(n)]
                U.append([(val[i] - rad[i], val[i] + rad[i]) for i in range(n)])
            mul = lambda x, y: (min(x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1]), max(x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1]))
            add = lambda x, y: (x[0] + y[0], x[1] + y[1])
            sc = lambda v, x: (v * x[0], v * x[1]) if v >= 0 else (v * x[1], v * x[0])

            def g(i, u):
                z = (F[s][0][i], F[s][0][i])
                for l in range(n):
                    z = add(z, sc(F[s][1][i][l], u[l]))
                for (l1, l2), v in F[s][2][i].items():
                    q = mul(u[l1], u[l2])
                    if l1 == l2:
                        q = (max(q[0], Q(0)), q[1])
                    z = add(z, sc(v, q))
                return z
            inside = [sc(e_, (u[1][0] - LINE, u[1][1] - LINE))[0] > 0 for u in U]
            vin = [sc(e_, g(1, u))[0] > 0 for u in U]; vout = [sc(e_, g(1, u))[1] < 0 for u in U]
            if open_chain and p == 0:                   # fold point: second derivative of u_2 along the linear field
                Bs = F[s][1]
                vin = [sc(e_, add(sc(Bs[1][0], g(0, u)), sc(Bs[1][1], g(1, u))))[0] > 0 for u in U]
            al = 0
            while al < L and vin[al] and not (al > 0 and inside[al]):
                al += 1
            be = L
            while be > al and vout[be - 1] and not (be < L and inside[be - 1]):
                be -= 1
            if al >= 1 and be <= L - 1 and all(inside[al:be]):
                ok = True; boxes_used.append(L); break
        assert ok, "itinerary not verified"
    if open_chain:
        # The landing point (theta, 1) lies on the segment 0 < u_1 < beta + eps of the line u_2 = 1.  There
        # g^1_1 = B0 u + 1 > 0, g^1_2 = B0 - u >= 0, g^2_1 >= -B0 + 1/alpha > 0 and g^2_2 <= -alpha*lo - 1 + eps (B0^2 + 1) < 0,
        # so the segment is attracting and the sliding velocity is positive; g^1_2 = 0 at the starting point (B0, 1).
        lo, hi = Q(th[0], one) - r, Q(th[0], one) + r
        assert 0 < lo and hi < B0 and -B0 + 1 / ALPHA > 0 and -ALPHA * lo - 1 + EPS * (B0 * B0 + 1) < 0
    else:
        assert abs(Q(th[0] - th[1], one)) > 2 * r       # distinct switching points: the period is minimal
    print("%s: m = %d, N = %d, Y = %.2e, Z0 = %.2e, Z1 = %.4f, Z2 = %.3e, Z3 = %.2e, p(r) < 0 at r = %.3e, boxes %s: verified exactly  [%.0f s]" % (
        name, m, N, Y, Z0, Z1, Z2, Z3, r, boxes_used, time.time() - t0), flush=True)
    return dict(name=name, m=m, N=N, Y=float(Y), Z0=float(Z0), Z1=float(Z1), Z2=float(Z2), Z3=float(Z3), r=float(r), boxes=boxes_used, time=time.time() - t0)


if __name__ == "__main__":
    names = sys.argv[1:] or ["F1", "F2", "F3", "G0"]
    out = [check(nm) for nm in names]
    json.dump(out, open(os.path.join(RES, "..", "verified_extra", "exact_check.json"), "w"), indent=1)
