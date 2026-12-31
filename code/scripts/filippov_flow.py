"""Numerical (not rigorous) Filippov flow of the planar system (1.1), used only for Figure 4: the attracting
sliding segment of the switching line, the sliding periodic orbit inside Gamma_1 and the first-return map to the
left part of the switching line.  Integration by DOP853 with tolerances 1e-11 and event location; on the attracting
sliding segment the solution follows Filippov's sliding vector field up to the fold point u1 = beta + eps of g1,
where it leaves the line into the lower region."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
eps, beta, alpha = 5e-5, 0.83061, 0.1
b = beta + eps
def g1(t, u): return [b*u[0] + u[1], -u[0] + b*u[1]]
def g2(t, u): return [-u[0] + u[1]/alpha + eps*u[0]**2, -alpha*u[0] - u[1] + eps*(u[0]**2 + u[1]**2)]
XL = brentq(lambda x: g2(0, (x, 1.0))[1], -20, 0)      # left end of the sliding segment (g2_2 = 0)
XR = b                                                  # right end (g1_2 = 0, fold of g1)
def slide_field(t, x):
    a = g1(0, (x[0], 1.0)); c = g2(0, (x[0], 1.0))
    return [(a[1]*c[0] - c[1]*a[0]) / (a[1] - c[1])]
def hit(t, u): return u[1] - 1.0
hit.terminal = True
def flow(u0, tmax, region=None, rtol=1e-11, atol=1e-11, maxev=100000):
    """returns list of (kind, array of points) with kind in {'R1','R2','slide'}"""
    u = np.array(u0, float); t = 0.0; out = []
    reg = region or (1 if u[1] < 1 else 2)
    for _ in range(maxev):
        if t >= tmax: break
        f = g1 if reg == 1 else g2
        hit.direction = 1 if reg == 1 else -1
        sol = solve_ivp(f, (t, tmax), u, method="DOP853", rtol=rtol, atol=atol, events=hit, dense_output=True,
                        first_step=1e-6, max_step=0.05)
        out.append(("R%d" % reg, sol.y.copy()))
        if sol.status != 1: break
        t = sol.t_events[0][0]; u = sol.y_events[0][0].copy(); u[1] = 1.0
        x = u[0]
        if x < XL:            # upward crossing (both normal components positive)
            reg = 2
        elif x > XR:          # downward crossing
            reg = 1
        else:                 # attracting sliding segment: slide to the fold at XR, then leave into R1
            def atfold(t, y): return y[0] - XR
            atfold.terminal = True
            s = solve_ivp(slide_field, (t, tmax), [x], method="DOP853", rtol=rtol, atol=atol,
                          events=atfold, dense_output=True, max_step=0.02)
            pts = np.vstack([s.y[0], np.ones_like(s.y[0])]); out.append(("slide", pts))
            if s.status != 1: break
            t = s.t_events[0][0]; u = np.array([XR, 1.0]); reg = 1
            # step off the fold into R1 along g1 (u2 has a local maximum there)
            u = u + 1e-9 * np.array(g1(0, u)); u[1] = min(u[1], 1.0 - 1e-12)
    return out


def first_return(theta, tmax=400.0):
    """first return of the point (theta, 1), theta < XL, to the half-line {u2 = 1, u1 < XL} (upward crossings)"""
    u = np.array([theta, 1.0]); t = 0.0; reg = 2; slid = False
    for _ in range(50):
        f = g1 if reg == 1 else g2
        hit.direction = 1 if reg == 1 else -1
        sol = solve_ivp(f, (t, t + tmax), u + (np.array(f(0, u)) * 1e-9 if reg == 2 else 0), method="DOP853",
                        rtol=1e-11, atol=1e-11, events=hit, first_step=1e-6, max_step=0.05)
        if sol.status != 1:
            return np.nan, slid
        t = sol.t_events[0][0]; u = sol.y_events[0][0].copy(); u[1] = 1.0; x = u[0]
        if reg == 1:
            if x < XL:
                return x, slid
            return np.nan, slid                 # should not happen
        if x > XR:
            reg = 1
        elif x >= XL:
            slid = True; u = np.array([XR, 1.0 - 1e-12]); reg = 1
        else:
            return np.nan, slid
    return np.nan, slid
