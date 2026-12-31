"""A posteriori certificates built on a validated zero x~ of F with ||x~ - xbar||_X <= r:
   (1) itinerary certificate: each segment stays in its region and crosses the switching planes transversally;
   (2) Floquet multipliers: planar formula (n = 2) and trace/Liouville formula for continuous
       piecewise-linear systems in R^3."""
import numpy as np
import flint
from flint import arb, arb_mat, fmpq
from fractions import Fraction as Fr
from .core import ArbBackend
from .proof import ub, lb


def clenshaw(seq, t):
    """a_0 + 2 sum_{k>=1} a_k T_k(t) for balls seq and an (exact) ball t"""
    m = len(seq)
    b1 = arb(0); b2 = arb(0)
    for k in range(m - 1, 0, -1):
        b1, b2 = 2 * seq[k] + 2 * t * b1 - b2, b1
    return seq[0] + t * b1 - b2


def field_eval(bk, field, box, i):
    v = bk.const(field.b[i])
    for l in range(field.n):
        if field.B[i][l] != 0:
            v = v + bk.const(field.B[i][l]) * box[l]
    for (ii, l, lp), q in field.Q.items():
        if ii == i:
            v = v + bk.const(q) * box[l] * box[lp]
    return v


def cheb_derivative(seq):
    """coefficients (d_k) of the derivative of a_0 + 2 sum a_k T_k, in the same normalization:
       2 k a_k = d_{k-1} - d_{k+1}"""
    m = len(seq)
    d = [arb(0)] * (m + 1)
    for k in range(m - 1, 0, -1):
        d[k - 1] = d[k + 1] + 2 * k * seq[k]
    return d[:m]


def second_derivative_bound(seq):
    """2 sum_{k>=2} |a_k| k^2 (k^2 - 1) / 3  >=  sup over [-1, 1] of the second derivative"""
    s = arb(0)
    for k in range(2, len(seq)):
        s += abs(seq[k]) * (2 * k * k * (k * k - 1)) / 3
    return s


def arc_box(ap, dap, V2p, q, nsub, rr):
    """box around the true arc for t in the q-th of nsub equal subintervals of [-1, 1] (half-length 1/nsub):
       |gamma(t) - gammabar(t_q)| <= |gammabar'(t_q)| / nsub + V2 / (2 nsub^2) + r"""
    tc = arb(2 * q + 1 - nsub) / nsub
    hw = arb(1) / nsub
    box = []
    for i in range(len(ap)):
        mid = clenshaw(ap[i], tc)
        rad = abs(clenshaw(dap[i], tc)) * hw + V2p[i] * hw * hw / 2 + rr
        box.append(mid + arb(0, float(np.nextafter(float(rad.abs_upper()), np.inf))))
    return box


def flow_derivative(bk, field, box, k):
    """enclosure of d/dt g_k(u(t)) = sum_l (dg_k/du_l) g_l along the flow, for u in the box"""
    v = arb(0)
    for l in range(field.n):
        dl = bk.const(field.B[k][l])
        for (ii, l1, l2), q in field.Q.items():
            if ii == k:
                if l1 == l: dl = dl + bk.const(q) * box[l2]
                if l2 == l: dl = dl + bk.const(q) * box[l1]
        v = v + dl * field_eval(bk, field, box, l)
    return v


def certify_itinerary(prob, xb, r, nsubs=(8, 16, 32, 64, 128, 256, 512, 1024), prec=100, fold_start=False):
    """Theorem 5.3.  With fold_start the first arc starts at a point where the normal component of its field is
    zero; condition (b) at the entry is then replaced by the sign of the second derivative of u_kappa."""
    flint.ctx.prec = prec
    bk = ArbBackend()
    n, M, m = prob.n, prob.M, prob.m
    xa = [arb(float(v)) for v in xb]
    th, lam, a = prob.unpack(xa)
    rr = arb(float(r))
    out = dict(ok=True, segments=[])
    # positivity of the times
    for j in range(M):
        if not (lam[j] - rr > 0):
            out["ok"] = False; out["reason"] = "lambda_%d not certified positive" % j
            return out
    # V2_i >= sup |d^2/dt^2 gammabar_i| on each piece, and the coefficients of d/dt gammabar_i
    V2 = [[None] * n for _ in range(prob.P)]; da = [[None] * n for _ in range(prob.P)]
    for p in range(prob.P):
        for i in range(n):
            V2[p][i] = second_derivative_bound(a[p][i]); da[p][i] = cheb_derivative(a[p][i])
    for j in range(M):
        sg = prob.segs[j]
        region = sg["region"]; field = prob.sys.fields[region]
        plane_in = sg["plane"]; plane_out = prob.segs[(j + 1) % M]["plane"]
        ineqs = prob.sys.regions[region]
        # the region entered next must lie on the other side of the exit plane
        nxt = prob.sys.regions[prob.segs[(j + 1) % M]["region"]]
        s_here = [sgn for (k, sgn, s) in ineqs if (k, s) == plane_out]
        s_next = [sgn for (k, sgn, s) in nxt if (k, s) == plane_out]
        if len(s_here) != 1 or len(s_next) != 1 or s_here[0] != -s_next[0]:
            out["ok"] = False; out["reason"] = "regions of segments %d and %d are not on opposite sides of the exit plane" % (j, j + 1)
            return out
        done = False
        for nsub in nsubs:
            hw = arb(1) / nsub
            boxes = []
            for s_ in range(sg["S"]):
                p = prob.first_piece[j] + s_
                for q in range(nsub):
                    boxes.append(arc_box(a[p], da[p], V2[p], q, nsub, rr))
            L = len(boxes)
            good = True
            info = []
            for (k, sgn, s) in ineqs:
                sc = bk.const(s)
                pos = [bool(sgn * (bx[k] - sc) > 0) for bx in boxes]
                a_idx, b_idx = 0, L
                if (k, s) == plane_in and fold_start and j == 0:
                    while a_idx < L and bool(sgn * flow_derivative(bk, field, boxes[a_idx], k) > 0):
                        a_idx += 1
                        if a_idx < L and pos[a_idx]:
                            break
                    if a_idx == 0:
                        good = False; break
                elif (k, s) == plane_in:
                    while a_idx < L and bool(sgn * field_eval(bk, field, boxes[a_idx], k) > 0):
                        a_idx += 1
                        if a_idx < L and pos[a_idx]:
                            break
                    if a_idx == 0:
                        good = False; break
                if (k, s) == plane_out:
                    while b_idx > a_idx and bool(sgn * field_eval(bk, field, boxes[b_idx - 1], k) < 0):
                        b_idx -= 1
                        if b_idx > a_idx and pos[b_idx - 1]:
                            break
                    if b_idx == L:
                        good = False; break
                if not all(pos[a_idx:b_idx]):
                    good = False; break
                info.append(dict(plane=(k, str(s)), sgn=sgn, entry_zone=a_idx, exit_zone=L - b_idx, boxes=L))
            if good:
                done = True
                # enclosures of the normal velocities at entry and exit (in the scaled variables)
                kin = plane_in[0]; kout = plane_out[0]
                vin = field_eval(bk, field, boxes[0], kin); vout = field_eval(bk, field, boxes[-1], kout)
                out["segments"].append(dict(segment=j, region=region, nsub=nsub, checks=info,
                                            v_in=(float(vin.mid()), float(vin.rad())),
                                            v_out=(float(vout.mid()), float(vout.rad()))))
                break
        if not done:
            out["ok"] = False; out["reason"] = "segment %d could not be certified" % j
            return out
    # pairwise distinct switching points  => the period is minimal
    distinct = True
    for j in range(M):
        for jp in range(j + 1, M):
            if prob.segs[j]["plane"] == prob.segs[jp]["plane"]:
                sep = False
                for t in range(n - 1):
                    if abs(th[j][t] - th[jp][t]) - 2 * rr > 0:
                        sep = True
                if not sep:
                    distinct = False
    out["distinct_switching_points"] = distinct
    return out


def count_maxima(prob, xb, r, comp, nsubs=(8, 16, 32, 64, 128, 256), prec=100):
    """Number of local maxima of u_comp on each arc of the true orbit.  Along an arc let psi = g_comp(u), the
    derivative of u_comp.  On a box where the enclosure of psi contains zero, the derivative of psi along the
    flow must have a constant sign; then a run of such boxes contains exactly one zero of psi, provided psi has
    opposite signs before and after the run, in agreement with the sign of the derivative."""
    flint.ctx.prec = prec
    bk = ArbBackend(); n = prob.n
    xa = [arb(float(v)) for v in xb]
    th, lam, a = prob.unpack(xa)
    rr = arb(float(r)); out = []; used = 0
    for j, sg in enumerate(prob.segs):
        field = prob.sys.fields[sg["region"]]
        count = None
        for nsub in nsubs:
            sig = []
            for s_ in range(sg["S"]):
                p = prob.first_piece[j] + s_
                da = [cheb_derivative(a[p][i]) for i in range(n)]
                V2 = [second_derivative_bound(a[p][i]) for i in range(n)]
                for q in range(nsub):
                    bx = arc_box(a[p], da, V2, q, nsub, rr)
                    g = [field_eval(bk, field, bx, i) for i in range(n)]
                    psi = g[comp]
                    if bool(psi > 0): sig.append((1, 0)); continue
                    if bool(psi < 0): sig.append((-1, 0)); continue
                    dpsi = flow_derivative(bk, field, bx, comp)
                    sig.append((0, 1 if bool(dpsi > 0) else (-1 if bool(dpsi < 0) else 0)))
            ok = sig[0][0] != 0 and sig[-1][0] != 0
            c = 0; prev = sig[0][0]; run = []
            for (s0, d0) in sig[1:]:
                if s0 == 0:
                    run.append(d0)
                    if d0 == 0: ok = False
                    continue
                if run:
                    if len(set(run)) != 1 or s0 == prev or run[0] != s0: ok = False
                elif s0 != prev: ok = False
                if s0 != prev and s0 < 0: c += 1
                prev = s0; run = []
            if ok:
                count = c; used = max(used, nsub * sg["S"]); break
        out.append(count)
    return out, used


# ---------------------------------------------------------------------------------------------
def _ball(x, r):
    return arb(float(x)) + arb(0, float(r))


def multiplier_planar(prob, xb, r, prec=100):
    """mu = exp( sum_j int div g ) * prod_j g_kappa_j(q_j) / g_kappa_{j+1}(q_{j+1})   (n = 2)"""
    assert prob.n == 2
    flint.ctx.prec = prec
    bk = ArbBackend()
    n, M, m = prob.n, prob.M, prob.m
    xa = [arb(float(v)) for v in xb]
    th, lam, a = prob.unpack(xa)
    rr = float(r)
    pts = []
    for j in range(M):
        thj = [th[j][t] + arb(0, rr) for t in range(n - 1)]
        pts.append(prob.entry_point(bk, j, thj))
    ratio = arb(1)
    for j in range(M):
        field = prob.sys.fields[prob.segs[j]["region"]]
        jn = (j + 1) % M
        num = field_eval(bk, field, pts[j], prob.segs[j]["plane"][0])
        den = field_eval(bk, field, pts[jn], prob.segs[jn]["plane"][0])
        ratio = ratio * num / den
    Idiv = arb(0)
    for p, (j, s) in enumerate(prob.pieces):
        field = prob.sys.fields[prob.segs[j]["region"]]
        lt = lam[j] + arb(0, rr)
        ints = []
        for l in range(n):
            v = 2 * a[p][l][0]
            for k in range(2, m, 2):
                v = v - 4 * a[p][l][k] / (k * k - 1)
            ints.append(v + arb(0, 2 * rr))
        d = 2 * bk.const(field.trace())
        for (i, l, lp), q in field.Q.items():
            if i == l:
                d = d + bk.const(q) * ints[lp]
            if i == lp:
                d = d + bk.const(q) * ints[l]
        Idiv = Idiv + lt * d
    mu = Idiv.exp() * ratio
    return dict(mu=(float(mu.mid()), float(mu.rad())), lower=float(mu.lower().mid()) if False else None,
                mu_ball=mu, int_div=(float(Idiv.mid()), float(Idiv.rad())), ratio=(float(ratio.mid()), float(ratio.rad())))


def multipliers_pwl3(prob, xb, r, prec=400):
    """Floquet multipliers of a crossing periodic orbit of a continuous piecewise-linear system in R^3:
       roots of mu^2 - (tr M - 1) mu + det M, M = prod_j exp(tau_j B_j), det M = exp(sum_j tau_j tr B_j)."""
    assert prob.n == 3
    flint.ctx.prec = prec
    bk = ArbBackend()
    n, M_, m = prob.n, prob.M, prob.m
    sysm = prob.sys
    # exact continuity of the vector field across every switching plane that is crossed
    for j in range(M_):
        jn = (j + 1) % M_
        if not sysm.continuous_across(prob.segs[j]["region"], prob.segs[jn]["region"], prob.segs[jn]["plane"]):
            raise ValueError("the vector field is not continuous across a switching plane")
    rr = arb(float(r))

    def norm_inf(Mx):
        """a ball containing an upper bound of the infinity norm (largest absolute row sum)"""
        best = None
        for i in range(n):
            s = arb(0)
            for l in range(n):
                s += abs(Mx[i, l])
            up = s.abs_upper()                 # exact upper bound (arf)
            if best is None or up > best:
                best = up
        return arb(best)
    Phi = []; eps = []; taus = []; trs = []
    for j in range(M_):
        field = sysm.fields[prob.segs[j]["region"]]
        Bm = arb_mat(n, n, [bk.const(field.B[i][l]) for i in range(n) for l in range(n)])
        tau = arb(float(xb[prob.ilam(j)])) * (2 * prob.segs[j]["S"])
        delta = rr * (2 * prob.segs[j]["S"])
        Phi.append((Bm * tau).exp())
        eps.append(((delta * norm_inf(Bm)).exp() - 1))
        taus.append(tau + arb(0, float(np.nextafter(float(delta.abs_upper()), np.inf))))
        trs.append(bk.const(field.trace()))
    # sub-products G[b][a] = || Phi_b ... Phi_a ||, 0 <= a <= b < M
    G = [[None] * M_ for _ in range(M_)]
    for a_ in range(M_):
        Pm = Phi[a_]
        G[a_][a_] = norm_inf(Pm)
        for b_ in range(a_ + 1, M_):
            Pm = Phi[b_] * Pm
            G[b_][a_] = norm_inf(Pm)
        if a_ == 0:
            Mbar = Pm
    d = [arb(0)] * (M_ + 1)                      # d[i] bounds || R_i - Rbar_i ||, products of the first i factors
    for i in range(1, M_ + 1):
        s = arb(0)
        for j in range(1, i + 1):
            left = G[i - 1][j - 1]
            right = (G[j - 2][0] if j >= 2 else arb(1)) + d[j - 1]
            s += left * eps[j - 1] * right
        d[i] = s
    dM = d[M_]
    trM = Mbar[0, 0] + Mbar[1, 1] + Mbar[2, 2]
    T = trM - 1 + arb(0, float(np.nextafter(float((n * dM).abs_upper()), np.inf)))
    D = arb(0)
    for j in range(M_):
        D += taus[j] * trs[j]
    D = D.exp()
    disc = T * T - 4 * D
    res = dict(T=(float(T.mid()), float(T.rad())), D=(float(D.mid()), float(D.rad())), pert=float(dM.abs_upper()),
               growth=float(max(float(G[b][a].abs_upper()) for a in range(M_) for b in range(a, M_))))
    if bool(disc > 0):
        sq = disc.sqrt()
        mu1 = (T + sq) / 2 if bool(T > 0) else (T - sq) / 2
        mu2 = D / mu1
        res.update(kind="real", mu1=(float(mu1.mid()), float(mu1.rad())), mu2=(float(mu2.mid()), float(mu2.rad())),
                   mu1_ball=mu1, mu2_ball=mu2,
                   saddle=bool(abs(mu1) > 1) and bool(abs(mu2) < 1))
    elif bool(disc < 0):
        mod = D.sqrt()
        res.update(kind="complex", modulus=(float(mod.mid()), float(mod.rad())), saddle=False)
    else:
        res.update(kind="undetermined", saddle=False)
    return res
