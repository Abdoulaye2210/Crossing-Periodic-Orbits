"""Rigorous verification (ball arithmetic, Arb through python-flint).

Norm on X:  max over the scalar unknowns |.| and the sequence unknowns ||a||_nu = |a_0| + 2 sum_{k>=1} |a_k| nu^k,
with nu = 2 (a power of two, so that all weights are exact in binary floating point).

Rigorous arithmetic:
  * F(xbar), DF(xbar), A F(xbar) and I - A DF(xbar) are computed in ball arithmetic;
  * upper bounds of absolute values are then converted to doubles rounded up, and sums of nonnegative
    doubles are bounded from above with the a priori estimate  sum <= fl(sum) (1 + 4 n u), u = 2^-53.
"""
import time
import numpy as np
import flint
from flint import arb, arb_mat, fmpq
from fractions import Fraction as Fr
from .core import ArbBackend

U = 2.0 ** -53
TINY = 1e-300


def fup(x):
    return np.nextafter(x, np.inf)


def ub(x):
    """double upper bound of |x| for a ball x"""
    return float(np.nextafter(float(x.abs_upper()), np.inf))


def lb(x):
    """double lower bound of |x| for a ball x (>= 0)"""
    v = float(x.abs_lower())
    return float(max(0.0, np.nextafter(v, -np.inf)))


def sum_up(x, axis=None):
    n = x.size if axis is None else x.shape[axis]
    return fup(np.sum(x, axis=axis) * (1.0 + 4.0 * (n + 2) * U)) + TINY


def group_sum_up(X, starts, axis, maxlen):
    S = np.add.reduceat(X, starts, axis=axis)
    return fup(S * (1.0 + 4.0 * (maxlen + 2) * U)) + TINY


def fr_ub(fr):
    return ub(arb(fmpq(abs(Fr(fr)).numerator, abs(Fr(fr)).denominator)))


class Layout:
    def __init__(self, prob, nu):
        assert nu == 2.0, "the implementation assumes nu = 2"
        self.prob = prob
        self.nu = nu
        m, N, base = prob.m, prob.N, prob.base
        self.ncomp = base + prob.P * prob.n
        self.starts = np.concatenate([np.arange(base), base + m * np.arange(prob.P * prob.n)]).astype(int)
        w = np.ones(N)
        wk = 2.0 * nu ** np.arange(m)
        wk[0] = 1.0
        for q in range(prob.P * prob.n):
            w[base + q * m: base + (q + 1) * m] = wk
        self.w = w
        self.wk = wk

    def comp_seq(self, p, i):
        return self.prob.base + p * self.prob.n + i


def prove_existence(prob, xb, nu=2.0, prec=100, verbose=True, polish=3, keep_A=False):
    """returns a dict with rigorous upper bounds Y, Z0, Z1, Z2, Z3 and the radii r_min, r_max.
    The numerical solution is first polished (Newton steps with residuals evaluated in ball arithmetic);
    the polished vector, returned as res["xbar"], is the centre of the ball of the proof."""
    t_start = time.time()
    flint.ctx.prec = prec
    bk = ArbBackend()
    n, M, m, N, base, P = prob.n, prob.M, prob.m, prob.N, prob.base, prob.P
    lay = Layout(prob, nu)
    w, wk, starts, ncomp = lay.w, lay.wk, lay.starts, lay.ncomp
    xb = np.array(xb, dtype=float)

    # approximate inverse (floating point)
    A = np.linalg.inv(prob.DF_float(xb))
    for _ in range(polish):
        Fm = np.array([float(v.mid()) for v in prob.F(bk, [arb(float(v)) for v in xb])])
        xb = xb - A @ Fm
    xa = [arb(float(v)) for v in xb]
    th, lam, a = prob.unpack(xa)
    # ---------------- Y and Z0  (A F(xbar) and I - A DF(xbar), evaluated block of rows by block of rows)
    K = 2 * m
    Ffin, tails = prob.F(bk, xa, K=K)
    Fvec = arb_mat(N, 1, Ffin)
    J = prob.DF(bk, xa)
    one = arb(1)
    AFub = np.empty(N)
    CH = 192
    for r0 in range(0, N, CH):                       # A F(xbar)
        r1 = min(N, r0 + CH)
        Ach = arb_mat(r1 - r0, N, [arb(v) for v in A[r0:r1].ravel().tolist()])
        AFc = Ach * Fvec
        for q in range(r1 - r0):
            AFub[r0 + q] = ub(AFc[q, 0])
        del Ach, AFc
    del Fvec
    # I - A DF(xbar).  DF(xbar) is sparse: the columns of the unknowns of one piece (or of the scalar unknowns
    # of one segment) vanish outside a small set of rows, and the product is formed block of columns by block
    # of columns with the corresponding columns of A only.  All operations are done in ball arithmetic.
    col_rows = {}
    for (r_, c_), v in J.items():
        col_rows.setdefault(c_, {})[r_] = v
    del J
    groups = []
    for j in range(M):
        groups.append([prob.ith(j, t) for t in range(n - 1)] + [prob.ilam(j)])
    for p in range(P):
        groups.append([prob.ia(p, i, k) for i in range(n) for k in range(m)])
    assert sorted(c for g in groups for c in g) == list(range(N))
    Bub = np.empty((N, N))
    for cols in groups:
        rows = sorted(set().union(*[set(col_rows.get(c, {}).keys()) for c in cols]))
        ridx = {r_: q for q, r_ in enumerate(rows)}
        Cn, Rn = len(cols), len(rows)
        Dm = arb_mat(Rn, Cn)
        for ci, c in enumerate(cols):
            for r_, v in col_rows.get(c, {}).items():
                Dm[ridx[r_], ci] = v
        Asub = np.ascontiguousarray(A[:, rows])
        colarr = np.array(cols)
        for r0 in range(0, N, 4 * CH):
            r1 = min(N, r0 + 4 * CH)
            Ach = arb_mat(r1 - r0, Rn, [arb(v) for v in Asub[r0:r1].ravel().tolist()])
            ents = (Ach * Dm).entries()
            vals = np.empty((r1 - r0) * Cn)
            for idx, e in enumerate(ents):
                vals[idx] = float(e.abs_upper())
            vals = vals.reshape(r1 - r0, Cn)
            for ci, c in enumerate(cols):            # diagonal entries: |1 - (A DF)_cc|
                if r0 <= c < r1:
                    vals[c - r0, ci] = float((one - ents[(c - r0) * Cn + ci]).abs_upper())
            Bub[r0:r1, colarr] = fup(vals)
            del ents, Ach, vals
        del Dm, Asub
    del col_rows
    Yc = group_sum_up(w * AFub, starts, 0, m)
    tail_Y = np.zeros(ncomp)
    for (p, i), tl in tails.items():
        s = arb(0)
        for k in range(m, K):
            s += abs(tl[k - m]) * arb(2.0 * nu ** k) / (2 * k)
        tail_Y[lay.comp_seq(p, i)] = ub(s)
    Y = float(np.max(fup(Yc + tail_Y)))
    R = group_sum_up(w[:, None] * Bub, starts, 0, m) / w[None, :]
    Mx = np.maximum.reduceat(R, starts, axis=1)
    Z0 = float(np.max(sum_up(Mx, axis=1)))
    del Bub, R, Mx

    # ---------------- quantities attached to the pieces
    absA = np.abs(A)
    W = np.zeros(N)
    num = 2.0 ** (-m)                       # nu^{-m}
    beta = np.zeros((P, n)); qsum = np.zeros((P, n)); tail_c = np.zeros((P, n)); lam_ub = np.zeros(P)
    for j in range(M):
        for i in range(n):
            W[prob.ieta(j, i)] = num
    for p, (j, s) in enumerate(prob.pieces):
        field = prob.sys.fields[prob.segs[j]["region"]]
        la = abs(float(xb[prob.ilam(j)]))
        lam_ub[p] = la
        # h^{(l)}_{k'} = sup |(abar_l * v^inf)_{k'}| over ||v||_nu <= 1 with modes >= m only
        h = np.zeros((n, m + 1))
        for l in range(n):
            al = np.abs(np.array([float(xb[prob.ia(p, l, k)]) for k in range(m)]))
            for kp in range(1, m + 1):
                t = np.arange(max(0, m - kp), m)
                h[l, kp] = np.max(al[t] / (2.0 * nu ** (t + kp)))        # exact scalings
        norms = []
        for l in range(n):
            s_ = arb(0)
            for k in range(m):
                s_ += abs(a[p][l][k]) * arb(float(wk[k]))
            norms.append(s_)
        c = prob.G(bk, field, a[p], K + 1)
        for i in range(n):
            rowB = arb(0)
            for l in range(n):
                rowB += abs(bk.const(field.B[i][l]))
            be = rowB
            qs = arb(0)
            Yhat = [arb(0) for _ in range(m + 1)]
            Yhat[m] = rowB / arb(2.0 * nu ** m)
            for (ii, l, lp), qv in field.Q.items():
                if ii != i:
                    continue
                aq = abs(bk.const(qv))
                be += aq * (norms[l] + norms[lp])
                qs += aq
                for kp in range(1, m + 1):
                    Yhat[kp] += aq * (arb(float(h[l, kp])) + arb(float(h[lp, kp])))
            beta[p, i] = ub(be); qsum[p, i] = ub(qs)
            W[prob.ia(p, i, 0)] = num if s == 0 else 2.0 * num
            for k in range(1, m):
                W[prob.ia(p, i, k)] = ub(arb(la) * (Yhat[k + 1] + (Yhat[k - 1] if k >= 2 else arb(0))))
            tc = arb(0)
            for k in range(m, K):
                tc += abs(c[i][k + 1] - c[i][k - 1]) * arb(2.0 * nu ** k) / (2 * k)
            tail_c[p, i] = ub(tc)

    # ---------------- Z1
    zF = fup((absA @ W) * (1.0 + 4.0 * (N + 2) * U)) + TINY
    zFc = group_sum_up(w * zF, starts, 0, m)
    zinf = np.zeros(ncomp)
    for p in range(P):
        for i in range(n):
            t = arb(float(tail_c[p, i])) + arb(float(lam_ub[p])) * arb(nu + 1 / nu) * arb(float(beta[p, i])) / (2 * m)
            zinf[lay.comp_seq(p, i)] = ub(t)
    Z1c = fup(zFc + zinf)
    Z1 = float(np.max(Z1c))
    Z1_tail = float(np.max(zinf)); Z1_fin = float(np.max(zFc))

    # ---------------- Z2, Z3
    c2 = np.zeros((P, n)); c3 = np.zeros((P, n))
    for p in range(P):
        for i in range(n):
            c2[p, i] = ub(2 * (arb(float(beta[p, i])) + arb(float(lam_ub[p])) * arb(float(qsum[p, i]))))
            c3[p, i] = ub(3 * arb(float(qsum[p, i])))
    wq = np.concatenate([wk, [2.0 * nu ** m]])
    Nn = np.zeros((ncomp, P * n))
    for p in range(P):
        for i in range(n):
            e0 = prob.ia(p, i, 0)
            Ac = A[:, e0:e0 + m]
            Dp = np.zeros((N, m + 1)); Dm = np.zeros((N, m + 1))
            Dp[:, 2:m + 1] = Ac[:, 1:m]          # q-1 in [1, m-1]
            Dm[:, 0:m - 1] = Ac[:, 1:m]          # q+1 in [1, m-1]
            Dabs = fup(np.abs(Dp - Dm))
            G_ = group_sum_up(w[:, None] * Dabs, starts, 0, m) / wq[None, :]
            Nn[:, p * n + i] = np.max(G_, axis=1)
    tailfac = ub(arb(nu + 1 / nu) / (2 * m))
    z2 = sum_up(fup(Nn * c2.reshape(1, -1)), axis=1)
    z3 = sum_up(fup(Nn * c3.reshape(1, -1)), axis=1)
    for p in range(P):
        for i in range(n):
            I = lay.comp_seq(p, i)
            z2[I] = fup(z2[I] + fup(tailfac * c2[p, i]))
            z3[I] = fup(z3[I] + fup(tailfac * c3[p, i]))
    Z2 = float(np.max(z2)); Z3 = float(np.max(z3))

    # ---------------- radii polynomial  p(r) = Z3 r^3 + Z2 r^2 - (1 - Z0 - Z1) r + Y
    res = dict(xbar=xb, N=N, m=m, nu=nu, pieces=P, segments=M, Y=Y, Z0=Z0, Z1=Z1, Z1_tail=Z1_tail, Z1_fin=Z1_fin,
               Z2=Z2, Z3=Z3, normA=float(np.max(sum_up(np.maximum.reduceat(
                   group_sum_up(w[:, None] * absA, starts, 0, m) / w[None, :], starts, axis=1), axis=1))),
               success=False)

    def pneg(r):
        r = arb(float(r))
        val = arb(Z3) * r ** 3 + arb(Z2) * r ** 2 - (1 - arb(Z0) - arb(Z1)) * r + arb(Y)
        return bool(val < 0)

    if Z0 + Z1 < 1:
        lin = 1.0 - Z0 - Z1
        r0 = 1.01 * Y / lin
        for fac in (1.0, 1.1, 1.5, 2.0, 4.0, 10.0):
            if pneg(r0 * fac):
                res["r_min"] = float(r0 * fac); res["success"] = True
                break
        if res["success"]:
            # a large admissible radius (for the uniqueness statement)
            rr = np.roots([Z3, Z2, -lin, Y]) if Z3 > 1e-200 else np.roots([Z2, -lin, Y])
            rr = sorted([x.real for x in rr if abs(x.imag) < 1e-12 * max(1.0, abs(x)) and x.real > 0])
            rmax = res["r_min"]
            if len(rr) >= 2:
                for fac in (0.99, 0.9, 0.5, 0.1):
                    if pneg(rr[1] * fac):
                        rmax = float(rr[1] * fac)
                        break
            res["r_max"] = rmax
    res["time"] = time.time() - t_start
    if keep_A:
        res["A"] = A; res["Nn"] = Nn; res["tailfac"] = tailfac; res["lay"] = lay
    if verbose:
        print("   N=%d pieces=%d  Y=%.2e Z0=%.2e Z1=%.3f (fin %.2e, tail %.3f) Z2=%.2e Z3=%.2e ||A||=%.1e -> %s r_min=%.2e r_max=%.2e  [%.0fs]" % (
            N, P, Y, Z0, Z1, Z1_fin, Z1_tail, Z2, Z3, res["normA"], "PROVED" if res["success"] else "FAILED",
            res.get("r_min", float("nan")), res.get("r_max", float("nan")), res["time"]))
    return res
