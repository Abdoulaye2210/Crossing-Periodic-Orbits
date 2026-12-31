"""Numerical (not rigorous) continuation in beta of the periodic orbits of the Filippov system, for the parts of
Figure 5 outside the interval [0.79, 0.84] of Theorem 1.2.  The return map to {u2 = 1, u1 < x_L} is computed by
sim/return_map.c.  Output: data/branches_numerical.json, lists of [beta, |theta|] for the sliding orbit, the unstable
and the stable crossing orbits, the curve of all the crossing orbits with their multipliers, and its folds."""
import os, sys, json, subprocess, re
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); ROOT = os.path.dirname(CODE)
EPS, AL = 5e-5, 0.1
exe = os.path.join(CODE, "sim", "return_map")
subprocess.check_call(["gcc", "-O3", "-march=native", "-o", exe, exe + ".c", "-lm"])


def sliding(be):
    """|theta| of the orbit that starts at the fold point, and whether it lands on the sliding segment"""
    b = be + EPS
    arc = lambda t: np.array([np.exp(b * t) * (b * np.cos(t) + np.sin(t)), np.exp(b * t) * (-b * np.sin(t) + np.cos(t))])
    t1 = brentq(lambda t: arc(t)[1] - 1, 3.0, 6.2); q = arc(t1); q[1] = 1
    g2 = lambda t, u: [-u[0] + u[1] / AL + EPS * u[0] ** 2, -AL * u[0] - u[1] + EPS * (u[0] ** 2 + u[1] ** 2)]
    ev = lambda t, u: u[1] - 1; ev.terminal = True; ev.direction = -1
    s = solve_ivp(g2, (0, 50), q, method="DOP853", rtol=1e-12, atol=1e-12, events=ev, first_step=1e-5)
    return -q[0], s.y_events[0][0][0] < b


def main():
    out = dict(sliding=[], U=[], S=[])
    B = np.unique(np.round(np.concatenate([np.arange(0.772, 0.8641, 0.001), np.arange(0.7852, 0.7866, 0.0001), np.arange(0.8420, 0.8496, 0.00025), np.arange(0.8640, 0.8652, 0.0001)]), 6))
    for be in B:
        q, sl = sliding(be)
        if sl:
            out["sliding"].append([round(float(be), 6), float(q)])
        t = subprocess.check_output([exe, "%.8f" % be, "12", "20000", "1500"]).decode()
        for v, s in re.findall(r"([0-9.]+)\(([US])\)", t):
            out[s].append([round(float(be), 6), float(v)])
    json.dump(out, open(os.path.join(ROOT, "data", "branches_numerical.json"), "w"))
    for k in out:
        z = np.array(out[k]); print(k, len(z), z[:, 0].min(), z[:, 0].max())
    for be in (0.785, 0.7855, 0.786, 0.788, 0.79, 0.84, 0.845, 0.849, 0.85, 0.87, 0.872, 0.875):
        print(be, [(s, round(v, 2)) for s in ("sliding", "U", "S") for b, v in out[s] if abs(b - be) < 1e-9])


def multiplier(be, v):
    """multiplier of the crossing orbit through (-v, 1): for each of the two arcs the exponential of the integral of the divergence
    times the quotient of the normal velocities at its ends (Theorem 6.3 for n = 2)"""
    b = be + EPS
    f = {1: lambda t, u: [b * u[0] + u[1], -u[0] + b * u[1], 2 * b],
         2: lambda t, u: [-u[0] + u[1] / AL + EPS * u[0] ** 2, -AL * u[0] - u[1] + EPS * (u[0] ** 2 + u[1] ** 2), -2 + 2 * EPS * (u[0] + u[1])]}
    q = np.array([-v, 1.0]); mu = 1.0
    for reg, direction in ((2, -1), (1, 1)):
        ev = lambda t, u: u[1] - 1.0
        ev.terminal = True; ev.direction = direction
        s = solve_ivp(f[reg], (0, 50), [q[0], 1.0, 0.0], method="DOP853", rtol=1e-11, atol=1e-11, events=ev, first_step=1e-6, max_step=0.1)
        e = s.y_events[0][0]; mu *= np.exp(e[2]) * f[reg](0, [q[0], 1.0, 0])[1] / f[reg](0, [e[0], 1.0, 0])[1]; q = np.array([e[0], 1.0])
    return mu, abs(-q[0] / v - 1.0)


def next_return(be, v):
    """|theta| of the first return of (-v, 1), minus v, divided by v"""
    b = be + EPS
    f = {1: lambda t, u: [b * u[0] + u[1], -u[0] + b * u[1]],
         2: lambda t, u: [-u[0] + u[1] / AL + EPS * u[0] ** 2, -AL * u[0] - u[1] + EPS * (u[0] ** 2 + u[1] ** 2)]}
    q = -v
    for reg, direction in ((2, -1), (1, 1)):
        ev = lambda t, u: u[1] - 1.0
        ev.terminal = True; ev.direction = direction
        q = solve_ivp(f[reg], (0, 50), [q, 1.0], method="DOP853", rtol=1e-11, atol=1e-11, events=ev, first_step=1e-6, max_step=0.1).y_events[0][0][0]
    return -q / v - 1.0


def curve():
    """all the crossing orbits as one curve: for |theta| on a grid, the parameter beta of the crossing orbit through (theta, 1) and its
    multiplier; the folds are the points with multiplier one.  Stored as "curve" (rows |theta|, beta, mu) and "folds" (rows beta, |theta|)"""
    p = os.path.join(ROOT, "data", "branches_numerical.json"); d = json.load(open(p)); err = 0.0

    def solve(v, c):                                    # secant method for beta, from the value c of the neighbouring orbit
        x0, x1 = c, c + 1e-5; f0, f1 = next_return(x0, v), next_return(x1, v)
        for _ in range(30):
            x0, f0, x1 = x1, f1, x1 - f1 * (x1 - x0) / (f1 - f0); f1 = next_return(x1, v)
            if abs(x1 - x0) < 1e-13:
                return x1
        raise RuntimeError("no convergence")
    V = np.exp(np.linspace(np.log(3266.0), np.log(d["sliding"][-1][1] + 0.05), 420)); c = 0.772; rows = []
    for v in V:                                         # from the outermost orbit inwards, down to the orbit whose sliding segment is a point
        c = solve(v, c); mu, e = multiplier(c, v); err = max(err, e); rows.append([round(float(v), 6), float(c), float(mu)])
    r = np.array(rows); folds = []
    for i in np.where(np.diff(np.sign(r[:, 2] - 1.0)) != 0)[0]:
        v = brentq(lambda x: multiplier(solve(x, r[i, 1]), x)[0] - 1.0, r[i + 1, 0], r[i, 0], xtol=1e-6); folds.append([float(solve(v, r[i, 1])), float(v)])
    d["curve"], d["folds"] = rows, folds
    json.dump(d, open(p, "w")); print("largest relative closing error", err); print("folds (beta, |theta|):", folds)


def compare():
    """the points of the numerical curve inside the interval of the theorem against the proved enclosures of theta and mu"""
    from fractions import Fraction
    d = json.load(open(os.path.join(ROOT, "data", "branches_numerical.json"))); r = np.array(d["curve"]); v3, v1, v0 = [f[1] for f in d["folds"]]; n = bad = 0
    for i, part in ((3, r[r[:, 0] > v3]), (2, r[(r[:, 0] < v3) & (r[:, 0] > v1)]), (1, r[(r[:, 0] < v1) & (r[:, 0] > v0)])):
        st = json.load(open(os.path.join(ROOT, "verified_extra", "branch_G%d.json" % i)))["steps"]; lo = np.array([float(Fraction(s["lo"])) for s in st]); hi = np.array([float(Fraction(s["hi"])) for s in st])
        for v, be, mu in part:
            k = np.where((lo <= be) & (be <= hi))[0]
            if len(k):
                s = st[k[0]]; n += 1; bad += not (s["mu"][0] <= mu <= s["mu"][1] and -s["q"][1][1] <= v <= -s["q"][1][0])
    print("numerical orbits inside the interval of the theorem: %d, outside the proved enclosures: %d" % (n, bad))


if __name__ == "__main__":
    if sys.argv[1:] != ["curve"]:
        main()
    curve(); compare()
