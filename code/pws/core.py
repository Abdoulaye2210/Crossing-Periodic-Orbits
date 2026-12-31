"""Zero-finding problem for crossing periodic orbits with domain decomposition.

Unknowns   x = (theta, lam, a)
  theta_j in R^{n-1}  : entry point of segment j on its switching hyperplane {u_kappa_j = s_j}
  lam_j  > 0          : half-length of each of the S_j pieces of segment j (duration tau_j = 2 S_j lam_j)
  a^{(p)}_i           : Chebyshev coefficients of component i on piece p,
                        gamma(t) = a_0 + 2 sum_{k>=1} a_k T_k(t),  t in [-1,1]
Equations  F = (eta, f)
  eta_j        = gamma^{(last piece of j)}(1) - P_{j+1}(theta_{j+1})
  f^{(p)}_0    = gamma^{(p)}(-1) - [P_j(theta_j) if p is the first piece of j, else gamma^{(p-1)}(1)]
  f^{(p)}_k    = 2k a_k + lam_j (c_{k+1} - c_{k-1}),  k >= 1,   c = Chebyshev coefficients of g(gamma)

The same assembly code runs in floating point (Newton iteration) and in ball arithmetic (proof).
"""
import numpy as np
from fractions import Fraction as Fr
from numpy.polynomial import chebyshev as Ch


# ------------------------------------------------------------------ arithmetic backends
class FloatBackend:
    name = "float"
    zero = 0.0

    def const(self, fr):
        return float(fr)

    def num(self, f):
        return float(f)

    def conv(self, a, b, K):
        a = np.asarray(a, dtype=float); b = np.asarray(b, dtype=float)
        A = np.concatenate([a[:0:-1], a]); B = np.concatenate([b[:0:-1], b])
        c = np.convolve(A, B); c0 = (len(a) - 1) + (len(b) - 1)
        out = c[c0:c0 + K]
        if len(out) < K:
            out = np.concatenate([out, np.zeros(K - len(out))])
        return [float(v) for v in out]


class ArbBackend:
    name = "arb"

    def __init__(self):
        import flint
        self.flint = flint
        self.zero = flint.arb(0)

    def const(self, fr):
        if hasattr(fr, "rad"):                    # a parameter interval (systems.BallCoef)
            up = float(np.nextafter(float(fr.rad), np.inf))
            return self.const(fr.mid) + self.flint.arb(0, up)
        fr = Fr(fr)
        return self.flint.arb(self.flint.fmpq(fr.numerator, fr.denominator))

    def num(self, f):
        return self.flint.arb(float(f))          # exact: a double is a dyadic rational

    def conv(self, a, b, K):
        """cosine convolution (a*b)_k = sum_{k1+k2=k} a_|k1| b_|k2| through polynomial multiplication"""
        P = self.flint.arb_poly
        A = P(list(a[:0:-1]) + list(a)); B = P(list(b[:0:-1]) + list(b))
        C = A * B; c0 = (len(a) - 1) + (len(b) - 1)
        return [C[c0 + k] if c0 + k <= 2 * c0 else self.zero for k in range(K)]


# ------------------------------------------------------------------ problem definition
class Problem:
    """segs: list of dicts with keys  region, plane=(kappa, s) [entry hyperplane, scaled], S (number of pieces)"""

    def __init__(self, system, segs, m, start=None):
        """start = None: periodic orbit.  start = point (Fractions, scaled coordinates) on the first hyperplane:
        open chain that starts at this given point; theta_0 is then the unknown end point of the last arc."""
        self.sys = system
        self.start = start
        self.n = system.n
        self.segs = segs
        self.M = len(segs)
        self.m = m
        self.pieces = [(j, s) for j, sg in enumerate(segs) for s in range(sg["S"])]
        self.P = len(self.pieces)
        self.first_piece = []
        k = 0
        for sg in segs:
            self.first_piece.append(k); k += sg["S"]
        self.base = self.M * self.n
        self.N = self.base + self.P * self.n * m
        # theta index maps: for segment j, coordinates i != kappa_j in increasing order
        self.th_coords = []
        for sg in segs:
            kap = sg["plane"][0]
            self.th_coords.append([i for i in range(self.n) if i != kap])

    # index helpers ------------------------------------------------------------
    def ith(self, j, t):
        return j * (self.n - 1) + t

    def ilam(self, j):
        return self.M * (self.n - 1) + j

    def ia(self, p, i, k):
        return self.base + (p * self.n + i) * self.m + k

    def ieta(self, j, i):
        return j * self.n + i

    def unpack(self, x):
        n, M, m = self.n, self.M, self.m
        th = [[x[self.ith(j, t)] for t in range(n - 1)] for j in range(M)]
        lam = [x[self.ilam(j)] for j in range(M)]
        a = [[[x[self.ia(p, i, k)] for k in range(m)] for i in range(n)] for p in range(self.P)]
        return th, lam, a

    def entry_point(self, bk, j, thj):
        kap, s = self.segs[j]["plane"]
        out = [None] * self.n
        out[kap] = bk.const(s)
        for t, i in enumerate(self.th_coords[j]):
            out[i] = thj[t]
        return out

    # vector field in coefficient space ---------------------------------------
    def G(self, bk, field, a, K):
        n, m = self.n, len(a[0])
        prods = {}
        for (i, l, lp) in field.Q:
            if (l, lp) not in prods:
                prods[(l, lp)] = bk.conv(a[l], a[lp], K)
        out = []
        for i in range(n):
            row = [bk.zero] * K
            for l in range(n):
                if field.B[i][l] != 0:
                    cB = bk.const(field.B[i][l])
                    for k in range(min(m, K)):
                        row[k] = row[k] + cB * a[l][k]
            for (ii, l, lp), q in field.Q.items():
                if ii == i:
                    cq = bk.const(q); pr = prods[(l, lp)]
                    for k in range(K):
                        row[k] = row[k] + cq * pr[k]
            if field.b[i] != 0:
                row[0] = row[0] + bk.const(field.b[i])
            out.append(row)
        return out

    def DG(self, bk, field, a):
        """matrices M[(i,l)][k][q], k=0..m, q=0..m-1, of v_l -> (DG(a) v)_i ; None entries are zero"""
        n, m = self.n, self.m
        mats = {}

        def get(i, l):
            if (i, l) not in mats:
                mats[(i, l)] = [[None] * m for _ in range(m + 1)]
            return mats[(i, l)]

        def add(Mx, k, q, v):
            Mx[k][q] = v if Mx[k][q] is None else Mx[k][q] + v

        for i in range(n):
            for l in range(n):
                if field.B[i][l] != 0:
                    Mx = get(i, l); cB = bk.const(field.B[i][l])
                    for k in range(m):
                        add(Mx, k, k, cB)

        def addconv(i, l, seq, cq):
            Mx = get(i, l)
            for k in range(m + 1):
                for q in range(m):
                    v = None
                    if q == 0:
                        if k < m:
                            v = seq[k]
                    else:
                        d = abs(k - q)
                        if d < m:
                            v = seq[d]
                        if k + q < m:
                            v = seq[k + q] if v is None else v + seq[k + q]
                    if v is not None:
                        add(Mx, k, q, cq * v)

        for (i, l, lp), q in field.Q.items():
            cq = bk.const(q)
            addconv(i, l, a[lp], cq)
            addconv(i, lp, a[l], cq)
        return mats

    # F and DF (Galerkin projection of size m) --------------------------------
    def F(self, bk, x, K=None):
        """returns list of length N (finite part).  If K is given (K > m), also returns the tail rows
        f^{(p)}_{i,k}, k = m..K-1, as a dict {(p,i): [..]} (x is assumed to have no modes >= m)."""
        n, M, m = self.n, self.M, self.m
        th, lam, a = self.unpack(x)
        out = [bk.zero] * self.N
        tails = {}
        Kc = (m + 1) if K is None else (K + 1)
        two = bk.num(2.0)
        for p, (j, s) in enumerate(self.pieces):
            field = self.sys.fields[self.segs[j]["region"]]
            c = self.G(bk, field, a[p], Kc)
            if p == 0 and self.start is not None:
                init = [bk.const(v) for v in self.start]
            elif s == 0:
                init = self.entry_point(bk, j, th[j])
            else:
                init = [self.eval_plus(bk, a[p - 1][i]) for i in range(n)]
            for i in range(n):
                out[self.ia(p, i, 0)] = self.eval_minus(bk, a[p][i]) - init[i]
                for k in range(1, m):
                    out[self.ia(p, i, k)] = bk.num(2.0 * k) * a[p][i][k] + lam[j] * (c[i][k + 1] - c[i][k - 1])
                if K is not None:
                    tails[(p, i)] = [lam[j] * (c[i][k + 1] - c[i][k - 1]) for k in range(m, K)]
            if s == self.segs[j]["S"] - 1:
                jn = (j + 1) % M
                tgt = self.entry_point(bk, jn, th[jn])
                for i in range(n):
                    out[self.ieta(j, i)] = self.eval_plus(bk, a[p][i]) - tgt[i]
        if K is None:
            return out
        return out, tails

    def eval_plus(self, bk, seq):
        s = seq[0]
        t = bk.zero
        for k in range(1, len(seq)):
            t = t + seq[k]
        return s + bk.num(2.0) * t

    def eval_minus(self, bk, seq):
        s = seq[0]
        t = bk.zero
        for k in range(1, len(seq)):
            t = t + seq[k] if k % 2 == 0 else t - seq[k]
        return s + bk.num(2.0) * t

    def DF(self, bk, x):
        """sparse Jacobian of the Galerkin projection as dict {(row, col): value}"""
        n, M, m = self.n, self.M, self.m
        th, lam, a = self.unpack(x)
        J = {}

        def add(r, c, v):
            J[(r, c)] = v if (r, c) not in J else J[(r, c)] + v

        one, two = bk.num(1.0), bk.num(2.0)
        for p, (j, s) in enumerate(self.pieces):
            field = self.sys.fields[self.segs[j]["region"]]
            c = self.G(bk, field, a[p], m + 1)
            mats = self.DG(bk, field, a[p])
            for i in range(n):
                r0 = self.ia(p, i, 0)
                for k in range(m):
                    add(r0, self.ia(p, i, k), one if k == 0 else (two if k % 2 == 0 else -two))
                if s == 0:
                    if i != self.segs[j]["plane"][0] and not (p == 0 and self.start is not None):
                        t = self.th_coords[j].index(i)
                        add(r0, self.ith(j, t), -one)
                else:
                    for k in range(m):
                        add(r0, self.ia(p - 1, i, k), -one if k == 0 else -two)
                for k in range(1, m):
                    r = self.ia(p, i, k)
                    add(r, self.ia(p, i, k), bk.num(2.0 * k))
                    add(r, self.ilam(j), c[i][k + 1] - c[i][k - 1])
            for (i, l), Mx in mats.items():
                for k in range(1, m):
                    r = self.ia(p, i, k)
                    up, dn = Mx[k + 1], Mx[k - 1]
                    for q in range(m):
                        v = None
                        if up[q] is not None:
                            v = up[q]
                        if dn[q] is not None:
                            v = -dn[q] if v is None else v - dn[q]
                        if v is not None:
                            add(r, self.ia(p, l, q), lam[j] * v)
            if s == self.segs[j]["S"] - 1:
                jn = (j + 1) % M
                for i in range(n):
                    r = self.ieta(j, i)
                    for k in range(m):
                        add(r, self.ia(p, i, k), one if k == 0 else two)
                    if i != self.segs[jn]["plane"][0]:
                        t = self.th_coords[jn].index(i)
                        add(r, self.ith(jn, t), -one)
        return J

    # floating-point Newton ----------------------------------------------------
    def F_float(self, x):
        return np.array(self.F(FloatBackend(), list(x)), dtype=float)

    def DF_float(self, x):
        J = self.DF(FloatBackend(), list(x))
        D = np.zeros((self.N, self.N))
        for (r, c), v in J.items():
            D[r, c] = v
        return D

    def newton(self, x, tol=5e-15, itmax=25, verbose=False):
        x = np.array(x, dtype=float)
        best = (np.inf, x)
        for it in range(itmax):
            Fx = self.F_float(x)
            nf = np.max(np.abs(Fx))
            if verbose:
                print("    newton it %d  |F|_max = %.3e" % (it, nf))
            if nf < best[0]:
                best = (nf, x.copy())
            if nf < tol * max(1.0, np.max(np.abs(x))) or (it > 3 and nf > 0.5 * best[0] and nf < 1e-9):
                break
            x = x - np.linalg.solve(self.DF_float(x), Fx)
        return best[1]

    # helpers ------------------------------------------------------------------
    def period(self, x):
        th, lam, a = self.unpack(list(x))
        return sum(2.0 * self.segs[j]["S"] * lam[j] for j in range(self.M))

    def eval_piece(self, x, p, t):
        """float evaluation of piece p at t in [-1,1] (array)"""
        th, lam, a = self.unpack(list(x))
        t = np.atleast_1d(np.asarray(t, dtype=float))
        out = np.zeros((self.n, len(t)))
        for i in range(self.n):
            c = 2.0 * np.array(a[p][i]); c[0] = a[p][i][0]
            out[i] = Ch.chebval(t, c)
        return out


def cheb_coeffs(fun, m):
    """coefficients (a_0, ..., a_{m-1}) with f ~ a_0 + 2 sum a_k T_k, from interpolation at m Chebyshev points"""
    c = Ch.chebinterpolate(fun, m - 1)
    a = c / 2.0
    a[0] = c[0]
    return a
