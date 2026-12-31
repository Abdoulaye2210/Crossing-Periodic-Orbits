"""Two additional rigorous computations on a proved orbit.

1. Self-symmetry.  For a system that is odd under u -> -u (regions exchanged by `swap`), the mirror image of the
   true zero x~ is again a zero of the same map F, possibly after a cyclic shift of the segments.  If the shifted
   mirror image of the numerical solution xbar is within d of xbar and d + r_min < r_max, uniqueness of the zero
   in the ball of radius r_max forces mirror(x~) = x~: the orbit is its own mirror image.

2. Floquet multipliers from the inverse of DF.  Perturbing the closing equations (the free coordinates of
   eta_{M-1}) by epsilon gives a curve of zeros x(epsilon) with P(theta_0) - theta_0 = epsilon, where P is the
   return map to the first switching hyperplane.  Hence  K := pi_theta0 DF(x~)^{-1} e_c = (DP - I)^{-1}.
   With v = A e_c and T = I - A DF(x~),  DF(x~)^{-1} e_c = (I - T)^{-1} v, and
        || DF(x~)^{-1} e_c - v ||  <=  || T v || / (1 - Z(r)),
        || T v ||  <=  || (I - A DF(xbar)) v ||  +  (Z2 r + Z3 r^2) || v ||,
   where the first norm on the right is computed exactly (F is a polynomial of degree <= 3, so DF(xbar) v is
   obtained without truncation error from four evaluations of F, tails included).
   The determinant of DP is given independently by a Liouville type formula valid in any dimension.
"""
import numpy as np
import flint
from flint import arb, arb_mat, acb, fmpq
from fractions import Fraction as Fr
from .core import ArbBackend
from .proof import Layout, ub, sum_up, group_sum_up


def q2arb(fr):
    fr = Fr(fr)
    return arb(fmpq(fr.numerator, fr.denominator))


# ---------------------------------------------------------------------------------------------- symmetry
def check_equivariance(system, swap):
    """exact check that g^{swap(s)}(u) = -g^{s}(-u) for all regions s"""
    for r, f in system.fields.items():
        g = system.fields[swap[r]]
        if any(g.B[i][l] != f.B[i][l] for i in range(f.n) for l in range(f.n)):
            return False
        if any(g.b[i] != -f.b[i] for i in range(f.n)):
            return False
        keys = set(f.Q) | set(g.Q)
        if any(g.Q.get(k, Fr(0)) != -f.Q.get(k, Fr(0)) for k in keys):
            return False
    return True


def mirror_shifts(prob, swap):
    """shifts t such that segment j of the mirror image is segment j + t of the orbit"""
    M = prob.M; out = []
    for t in range(M):
        ok = True
        for j in range(M):
            a, b = prob.segs[j], prob.segs[(j + t) % M]
            if b["region"] != swap[a["region"]] or b["S"] != a["S"]:
                ok = False; break
            if b["plane"][0] != a["plane"][0] or Fr(b["plane"][1]) != -Fr(a["plane"][1]):
                ok = False; break
        if ok:
            out.append(t)
    return out


def mirror_vector(prob, xb, t):
    """the mirror image of xbar, re-indexed by the segment shift t"""
    n, M, m = prob.n, prob.M, prob.m
    y = np.empty_like(xb)
    for j in range(M):
        jt = (j + t) % M
        for q in range(n - 1):
            y[prob.ith(jt, q)] = -xb[prob.ith(j, q)]
        y[prob.ilam(jt)] = xb[prob.ilam(j)]
        S = prob.segs[j]["S"]
        for s in range(S):
            p, pt = prob.first_piece[j] + s, prob.first_piece[jt] + s
            for i in range(n):
                for k in range(m):
                    y[prob.ia(pt, i, k)] = -xb[prob.ia(p, i, k)]
    return y


def xnorm_exact(prob, z, nu=2):
    """exact norm in X of a vector of doubles (as a Fraction)"""
    n, M, m = prob.n, prob.M, prob.m
    best = Fr(0)
    for idx in range(prob.base):
        best = max(best, abs(Fr(float(z[idx]))))
    wk = [Fr(1)] + [Fr(2) * Fr(nu) ** k for k in range(1, m)]
    for p in range(prob.P):
        for i in range(n):
            s = Fr(0)
            for k in range(m):
                s += wk[k] * abs(Fr(float(z[prob.ia(p, i, k)])))
            best = max(best, s)
    return best


def self_symmetry(prob, xb, system, swap, r_min, r_max):
    """returns (status, t, d):  status 'symmetric' (proved), 'not_symmetric_itinerary', or 'undecided'"""
    if not check_equivariance(system, swap):
        return "no_symmetry", None, None
    shifts = mirror_shifts(prob, swap)
    if not shifts:
        return "not_symmetric_itinerary", None, None
    best = None
    for t in shifts:
        y = mirror_vector(prob, xb, t)
        diff = np.array([Fr(float(a)) - Fr(float(b)) for a, b in zip(y, xb)], dtype=object)
        # exact norm of the difference (entries are Fractions)
        n, m = prob.n, prob.m
        d = Fr(0)
        for idx in range(prob.base):
            d = max(d, abs(diff[idx]))
        wk = [Fr(1)] + [Fr(2) * Fr(2) ** k for k in range(1, m)]
        for p in range(prob.P):
            for i in range(n):
                s = Fr(0)
                for k in range(m):
                    s += wk[k] * abs(diff[prob.ia(p, i, k)])
                d = max(d, s)
        if best is None or d < best[1]:
            best = (t, d)
    t, d = best
    if d + Fr(r_min) < Fr(r_max):
        return "symmetric", t, float(d)
    return "undecided", t, float(d)


# ---------------------------------------------------------------------------------------------- multipliers
def xnorm_ub(lay, prob, vals_ub, tails_ub=None):
    """upper bound of the X norm from upper bounds of |entries| (finite part) and of the weighted tail sums"""
    w, starts, m = lay.w, lay.starts, prob.m
    comp = group_sum_up(w * vals_ub, starts, 0, m)
    if tails_ub is not None:
        comp = comp + tails_ub
    return float(np.max(np.nextafter(comp, np.inf)))


def general_multipliers(prob, xb, res, nu=2.0, prec=100, dprec=256):
    """enclosure of DP - I = K^{-1} and of the multipliers, from A and the bounds of the existence proof
    (res must come from prove_existence(..., polish=0, keep_A=True) at the same xb)."""
    flint.ctx.prec = prec
    bk = ArbBackend()
    n, M, m, N, P = prob.n, prob.M, prob.m, prob.N, prob.P
    lay = Layout(prob, nu)
    A = res["A"]
    r = res["r_min"]
    rr = arb(r)
    Zr = arb(res["Z0"]) + arb(res["Z1"]) + arb(res["Z2"]) * rr + arb(res["Z3"]) * rr * rr
    assert bool(Zr < 1)
    one_minus_Z = 1 - Zr
    kap0 = prob.segs[0]["plane"][0]
    free = prob.th_coords[0]
    rows_c = [prob.ieta(M - 1, i) for i in free]
    th_idx = [prob.ith(0, t) for t in range(n - 1)]
    xa = [arb(float(t)) for t in xb]
    Kmid = np.zeros((n - 1, n - 1)); Krad = np.zeros(n - 1)
    info = []
    for c, row in enumerate(rows_c):
        v = A[:, row].copy()
        va = [arb(float(t)) for t in v]

        def Fat(s):
            xs = [xa[i] + s * va[i] for i in range(N)]
            return prob.F(bk, xs, K=2 * m)
        F1, T1 = Fat(1); Fm1, Tm1 = Fat(-1); F2, T2 = Fat(2); Fm2, Tm2 = Fat(-2)
        dfin = [(8 * (F1[i] - Fm1[i]) - (F2[i] - Fm2[i])) / 12 for i in range(N)]
        # (I - A DF(xbar)) v : finite part v - A_m DFv_fin, computed by blocks of rows in ball arithmetic
        dvec = arb_mat(N, 1, dfin)
        u_ub = np.empty(N)
        CH = 256
        for r0 in range(0, N, CH):
            r1 = min(N, r0 + CH)
            Ach = arb_mat(r1 - r0, N, [arb(x) for x in A[r0:r1].ravel().tolist()])
            prod = Ach * dvec
            for q in range(r1 - r0):
                u_ub[r0 + q] = ub(arb(float(v[r0 + q])) - prod[q, 0])
            del Ach, prod
        # tail part: -(1/2k) (DF v)_k, k = m .. 2m-1
        tails_ub = np.zeros(lay.ncomp)
        for (p, i), tl in T1.items():
            s = arb(0)
            for q in range(m):
                k = m + q
                dk = (8 * (T1[(p, i)][q] - Tm1[(p, i)][q]) - (T2[(p, i)][q] - Tm2[(p, i)][q])) / 12
                s += abs(dk) * arb(2.0 * nu ** k) / (2 * k)
            tails_ub[lay.comp_seq(p, i)] = ub(s)
        tv = xnorm_ub(lay, prob, u_ub, tails_ub)
        vn = xnorm_ub(lay, prob, np.abs(v))
        Tv = arb(tv) + (arb(res["Z2"]) * rr + arb(res["Z3"]) * rr * rr) * arb(vn)
        eps = ub(Tv / one_minus_Z)
        for t in range(n - 1):
            Kmid[t, c] = v[th_idx[t]]
        Krad[c] = eps
        info.append(dict(tv=tv, vnorm=vn, eps=eps))
    # DP = I + K^{-1}, in ball arithmetic
    flint.ctx.prec = dprec
    Kb = arb_mat(n - 1, n - 1, [arb(float(Kmid[i, j]), float(Krad[j])) for i in range(n - 1) for j in range(n - 1)])
    DPm = Kb.inv() + arb_mat.eye(n - 1) if hasattr(arb_mat, "eye") else Kb.inv() + arb_mat(n - 1, n - 1, [arb(1) if i == j else arb(0) for i in range(n - 1) for j in range(n - 1)])
    out = dict(K_mid=Kmid.tolist(), K_rad=Krad.tolist(), columns=info)
    if n - 1 == 1:
        out["mu"] = DPm[0, 0]
    else:
        tr = sum((DPm[i, i] for i in range(n - 1)), arb(0))
        out["trace"] = tr
        out["det_from_K"] = DPm.det()
        out["DP"] = DPm
    return out


def liouville_det(prob, xb, r, prec=256):
    """det DP = prod_j exp(int div g^{sigma_j}) * prod over switching points of (normal velocity after) /
    (normal velocity before), for fields of degree <= 2 (div g is affine in u).  Enclosure from xbar and r."""
    flint.ctx.prec = prec
    n, M, m = prob.n, prob.M, prob.m
    sysm = prob.sys
    rb = arb(0, float(r))
    total = arb(0)
    # integral of div over each piece: lambda * int_{-1}^{1} div(gamma(t)) dt
    for p, (j, s) in enumerate(prob.pieces):
        f = sysm.fields[prob.segs[j]["region"]]
        lam = arb(float(xb[prob.ilam(j)])) + rb
        # div g(u) = tr B + sum_l c_l u_l with c_l = sum_i dQ_i/du_i coefficient
        coef = [Fr(0)] * n
        for (i, l, lp), q in f.Q.items():
            if l == i:
                coef[lp] += q
            if lp == i:
                coef[l] += q
        integ = 2 * q2arb(f.trace())
        for l in range(n):
            if coef[l] != 0:
                a = [arb(float(xb[prob.ia(p, l, k)])) for k in range(m)]
                I = 2 * a[0]
                for k in range(2, m, 2):
                    I -= 4 * a[k] / (k * k - 1)
                I += arb(0, 2 * float(r))
                integ += q2arb(coef[l]) * I
        total += lam * integ
    det = total.exp()
    # switching points q_j (entry of segment j): normal velocity after (field of segment j) / before (segment j-1)
    for j in range(M):
        kap, sv = prob.segs[j]["plane"]
        q = [None] * n
        q[kap] = q2arb(sv)
        for t, i in enumerate(prob.th_coords[j]):
            q[i] = arb(float(xb[prob.ith(j, t)])) + rb
        fa = sysm.fields[prob.segs[j]["region"]]
        fb = sysm.fields[prob.segs[(j - 1) % M]["region"]]

        def comp(f, i):
            s = q2arb(f.b[i])
            for l in range(n):
                if f.B[i][l] != 0:
                    s += q2arb(f.B[i][l]) * q[l]
            for (ii, l, lp), qq in f.Q.items():
                if ii == i:
                    s += q2arb(qq) * q[l] * q[lp]
            return s
        det *= comp(fa, kap) / comp(fb, kap)
    return det


def multipliers_from_trace_det(tr, det):
    """the two roots of mu^2 - tr mu + det, larger modulus first (real case)"""
    disc = tr * tr - 4 * det
    if not bool(disc > 0):
        return None
    sq = disc.sqrt()
    mu1 = (tr + sq) / 2 if bool(tr > 0) else (tr - sq) / 2
    mu2 = det / mu1
    return mu1, mu2
