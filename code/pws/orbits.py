"""Numerical (non-rigorous) computation of crossing periodic orbits: event-driven integration,
choice of the domain decomposition, Chebyshev interpolation and Newton iteration."""
import math
import numpy as np
from scipy.integrate import solve_ivp
from .core import Problem, cheb_coeffs


def _rhs(system, region):
    f = system.fields[region]
    n = system.n
    b = np.array([float(x) for x in f.b])
    B = np.array([[float(x) for x in row] for row in f.B])
    Q = [(i, l, lp, float(v)) for (i, l, lp), v in f.Q.items()]

    def rhs(t, u):
        out = b + B @ u
        for (i, l, lp, v) in Q:
            out[i] += v * u[l] * u[lp]
        return out
    return rhs


def integrate_orbit(system, u0, region0, T, rtol=1e-13, atol=1e-13, max_step=0.02):
    """integrate from u0 (scaled coordinates, lying on a switching plane, entering region0) up to time T.
    Returns a list of segments dict(region, plane, t0, t1, sol)."""
    segs = []
    t = 0.0
    u = np.array(u0, dtype=float)
    region = region0
    # entry plane of the first segment
    plane = None
    for (k, sg, s) in system.regions[region]:
        if abs(u[k] - float(s)) < 1e-9:
            plane = (k, s)
    assert plane is not None, "the starting point must lie on a switching plane of the initial region"
    guard = 0
    while t < T - 1e-7:
        guard += 1
        assert guard < 10000
        rhs = _rhs(system, region)
        ineqs = system.regions[region]
        events = []
        for (k, sg, s) in ineqs:
            ev = (lambda tt, uu, k=k, s=float(s): uu[k] - s)
            ev.terminal = True
            events.append(ev)
        h0 = 1e-8
        s0 = solve_ivp(rhs, [0.0, h0], u, rtol=1e-13, atol=1e-15)
        u1 = s0.y[:, -1]
        sol = solve_ivp(rhs, [h0, T - t + 1.0], u1, rtol=rtol, atol=atol, events=events,
                        max_step=max_step, dense_output=True)
        hit = [(sol.t_events[q][0], q) for q in range(len(events)) if len(sol.t_events[q]) > 0]
        assert hit, "no event found"
        te, q = min(hit)
        ue = sol.y_events[q][0]

        def dense(tt, sol=sol, s0=s0, u_start=u.copy(), rhs=rhs, h0=h0):
            tt = np.atleast_1d(tt)
            out = np.empty((len(u_start), len(tt)))
            small = tt < h0
            if small.any():
                v = np.array(rhs(0.0, u_start))
                out[:, small] = u_start[:, None] + v[:, None] * tt[small][None, :]
            if (~small).any():
                out[:, ~small] = sol.sol(tt[~small])
            return out
        segs.append(dict(region=region, plane=plane, t0=t, t1=t + te, dense=dense, u_in=u.copy(), u_out=ue.copy()))
        k, sg, s = ineqs[q]
        plane = (k, s)
        v = np.array(rhs(0.0, ue))
        newr = None
        for r, iq in system.regions.items():
            if r != region and any((kk == k and ss == s) for (kk, sgg, ss) in iq):
                probe = ue + 1e-7 * v / max(1.0, np.linalg.norm(v))
                if all(sgg * (probe[kk] - float(ss)) > 0 for (kk, sgg, ss) in iq):
                    newr = r
        assert newr is not None, "could not determine the region entered"
        ue[k] = float(s)
        u = ue
        region = newr
        t = t + te
    return segs


def piece_rule(system, region, m, nu=2.0, c_tail=0.2, c_acc=None, extra_norm=0.0):
    """largest admissible half-length lam of a piece in a region:
       tail constraint        lam (nu + 1/nu) beta / (2m) <= c_tail,
       resolution constraint  (lam rho nu / 2)^m / m! <= 1e-16  (with a safety factor 3/4),
    where beta is the maximal absolute row sum and rho the spectral radius of the linear part."""
    f = system.fields[region]
    B = np.array([[float(x) for x in row] for row in f.B])
    beta = np.abs(B).sum(axis=1).max() + extra_norm
    rho = max(abs(np.linalg.eigvals(B))) + extra_norm
    if c_acc is None:
        c_acc = 0.75 * (2.0 / nu) * math.exp((math.lgamma(m + 1) + math.log(1e-16)) / m)
    return min(c_tail * 2 * m / ((nu + 1 / nu) * beta), c_acc / rho)


def initial_pieces(system, segs, m, nu=2.0, c_tail=0.2, c_acc=None, extra_norm=None):
    S = []
    for sg in segs:
        en = 0.0 if extra_norm is None else extra_norm.get(sg["region"], 0.0)
        lam_max = piece_rule(system, sg["region"], m, nu, c_tail, c_acc, en)
        tau = sg["t1"] - sg["t0"]
        S.append(max(1, int(math.ceil(tau / (2 * lam_max)))))
    return S


def build_problem(system, segs, m, nu=2.0, c_tail=0.2, c_acc=None, extra_norm=None, S_list=None, start=None):
    if S_list is None:
        S_list = initial_pieces(system, segs, m, nu, c_tail, c_acc, extra_norm)
    spec = [dict(region=sg["region"], plane=sg["plane"], S=S_list[j]) for j, sg in enumerate(segs)]
    prob = Problem(system, spec, m, start=start)
    n = system.n
    x = np.zeros(prob.N)
    for j, sg in enumerate(segs):
        tau = sg["t1"] - sg["t0"]
        S = spec[j]["S"]
        for t, i in enumerate(prob.th_coords[j]):
            x[prob.ith(j, t)] = sg["u_in"][i]
        x[prob.ilam(j)] = tau / (2 * S)
        for s in range(S):
            p = prob.first_piece[j] + s
            ta, tb = tau * s / S, tau * (s + 1) / S
            for i in range(n):
                fun = lambda sc, i=i: sg["dense"](0.5 * (ta + tb) + 0.5 * (tb - ta) * np.asarray(sc))[i]
                co = cheb_coeffs(fun, m)
                for k in range(m):
                    x[prob.ia(p, i, k)] = co[k]
    return prob, x


def resolution_indicator(prob, x, nu=2.0):
    """for each segment: the largest weighted last coefficient 2 nu^{m-1} |a_{m-1}| (and the one before),
    relative to the nu-norm of the corresponding sequence"""
    m, n = prob.m, prob.n
    wk = 2.0 * nu ** np.arange(m); wk[0] = 1.0
    ind = np.zeros(prob.M)
    for p, (j, s) in enumerate(prob.pieces):
        for i in range(n):
            a = np.abs(np.array([x[prob.ia(p, i, k)] for k in range(m)]))
            nrm = max(1.0, float(np.sum(wk * a)))
            ind[j] = max(ind[j], wk[m - 1] * a[m - 1] / nrm, wk[m - 2] * a[m - 2] / nrm)
    return ind


def solve_adaptive(system, segs, m, nu=2.0, c_tail=0.2, extra_norm=None, tol=2e-15, verbose=False):
    """Newton iteration with refinement of the decomposition.  A segment whose resolution indicator exceeds
    tol receives more pieces as long as this reduces its indicator by a factor two at least; otherwise the
    indicator has reached the level of the rounding errors and the previous number of pieces is kept."""
    S_list = initial_pieces(system, segs, m, nu, c_tail, None, extra_norm)
    prob, x0 = build_problem(system, segs, m, nu, c_tail, None, extra_norm, S_list)
    xb = prob.newton(x0)
    ind = resolution_indicator(prob, xb, nu)
    frozen = set()
    for attempt in range(12):
        if verbose:
            print("    pieces", S_list, " indicator max %.1e" % ind.max())
        bad = [j for j in range(prob.M) if ind[j] > tol and j not in frozen]
        if not bad:
            break
        S_try = list(S_list)
        for j in bad:
            S_try[j] += max(1, S_try[j] // 2)
        prob2, x02 = build_problem(system, segs, m, nu, c_tail, None, extra_norm, S_try)
        xb2 = prob2.newton(x02)
        ind2 = resolution_indicator(prob2, xb2, nu)
        improved = [j for j in bad if ind2[j] <= 0.5 * ind[j]]
        for j in bad:
            if j not in improved:
                frozen.add(j)
        if not improved:
            break
        if len(improved) == len(bad):
            S_list, prob, xb, ind = S_try, prob2, xb2, ind2
        else:
            S_list = [S_try[j] if j in improved else S_list[j] for j in range(prob.M)]
            prob, x0 = build_problem(system, segs, m, nu, c_tail, None, extra_norm, S_list)
            xb = prob.newton(x0)
            ind = resolution_indicator(prob, xb, nu)
    return prob, xb


def compute_orbit(system, u0_orig, region0, T, m=20, nu=2.0, verbose=False, **kw):
    """u0_orig in original coordinates"""
    d = [float(x) for x in system.scale]
    u0 = [u0_orig[i] / d[i] for i in range(system.n)]
    segs = integrate_orbit(system, u0, region0, T)
    prob, x0 = build_problem(system, segs, m, nu, **kw)
    xb = prob.newton(x0, verbose=verbose)
    return prob, xb, segs


def choose_m(system, segs, m_list=(16, 20, 24, 28, 32), nu=2.0, c_tail=0.2, extra_norm=None):
    """automatic parameter scan: the truncation order giving the smallest number of unknowns"""
    best = None
    for m in m_list:
        P = 0
        for sg in segs:
            en = 0.0 if extra_norm is None else extra_norm.get(sg["region"], 0.0)
            lam_max = piece_rule(system, sg["region"], m, nu, c_tail, None, en)
            P += max(1, int(math.ceil((sg["t1"] - sg["t0"]) / (2 * lam_max))))
        N = len(segs) * system.n + P * system.n * m
        if best is None or N < best[1]:
            best = (m, N, P)
    return best
