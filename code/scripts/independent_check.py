"""Independent floating-point check of selected orbits of the Chua paper with a different integrator
(scipy DOP853 with event location at the switching planes, variational equation for the monodromy matrix).
Not part of the proofs; compares with the certified enclosures stored in results/NAME.json."""
import json, os, sys, numpy as np
from scipy.integrate import solve_ivp
RES = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "results")

def filippov(region, u):
    eps, beta, alpha = 5e-5, 0.83061, 0.1
    if region == 1:
        return np.array([(beta + eps) * u[0] + u[1], -u[0] + (beta + eps) * u[1]])
    return np.array([-u[0] + u[1] / alpha + eps * u[0] ** 2, -alpha * u[0] - u[1] + eps * (u[0] ** 2 + u[1] ** 2)])

def filippov_jac(region, u):
    eps, beta, alpha = 5e-5, 0.83061, 0.1
    if region == 1:
        return np.array([[beta + eps, 1.0], [-1.0, beta + eps]])
    return np.array([[-1 + 2 * eps * u[0], 1 / alpha], [-alpha + 2 * eps * u[0], -1 + 2 * eps * u[1]]])

def chua_field(sys_):
    if sys_ == "chua_spiral":
        C1, C2, C3, R, R0, Ga, Gb = 1, 7.65, 0.06913, 0.33065, 0.00036, -3.4429, -2.1849
        def f(u):
            g = Gb * u[0] + 0.5 * (Ga - Gb) * (abs(u[0] + 1) - abs(u[0] - 1))
            return np.array([((u[1] - u[0]) / R - g) / C1, ((u[0] - u[1]) / R + u[2]) / C2, (-u[1] - R0 * u[2]) / C3])
        def J(u):
            dg = Ga if abs(u[0]) < 1 else Gb
            return np.array([[(-1 / R - dg) / C1, 1 / (R * C1), 0], [1 / (R * C2), -1 / (R * C2), 1 / C2], [0, -1 / C3, -R0 / C3]])
    else:
        al, be, m0, m1 = 9.0, 100 / 7, -8 / 7, -5 / 7
        def f(u):
            fu = m1 * u[0] + 0.5 * (m0 - m1) * (abs(u[0] + 1) - abs(u[0] - 1))
            return np.array([al * (u[1] - u[0] - fu), u[0] - u[1] + u[2], -be * u[1]])
        def J(u):
            df = m0 if abs(u[0]) < 1 else m1
            return np.array([[al * (-1 - df), al, 0], [1, -1, 1], [0, -be, 0]])
    return f, J

def run_filippov(name):
    d = json.load(open("%s/%s.json" % (RES, name)))
    q = np.array(max(d["switching_points"], key=lambda p: p[0]))       # (theta^+, 1): start of the arc in u2 < 1
    u = q.copy(); t = 0.0; Phi = np.eye(2)
    # derivative of the return map to {u2 = 1} along e1, with the saltation at each crossing
    for region in (1, 2):
        def rhs(tt, y, region=region):
            uu = y[:2]; P = y[2:].reshape(2, 2)
            return np.concatenate([filippov(region, uu), (filippov_jac(region, uu) @ P).ravel()])
        ev = lambda tt, y: y[1] - 1.0
        ev.terminal = True; ev.direction = 1 if region == 1 else -1
        sol = solve_ivp(rhs, (0, 50), np.concatenate([u, Phi.ravel()]), method="DOP853", rtol=1e-13, atol=1e-13,
                        events=ev, first_step=1e-6)
        # leave the line first: the event at t=0 is excluded by the direction
        te = sol.t_events[0][0]; ye = sol.y_events[0][0]
        u = ye[:2]; Phi = ye[2:].reshape(2, 2); t += te
        # saltation matrix for the crossing of {u2 = 1} from region to the other one
        fm = filippov(region, u); fp = filippov(3 - region, u); n = np.array([0.0, 1.0])
        S = np.eye(2) + np.outer(fp - fm, n) / (n @ fm)
        Phi = S @ Phi
    mu = Phi[0, 0] - Phi[1, 0] * 0                                       # derivative along the line (e1 component)
    # the return map derivative in the chart u1: project the image of e1 along the flow direction
    f0 = filippov(1, u)
    v = Phi @ np.array([1.0, 0.0]); mu = v[0] - v[1] * f0[0] / f0[1]
    print("%-4s period %.13f (certified %.13f +/- %.1e)  closure %.1e  multiplier %.10f (certified %.10f)" % (
        name, t, d["period"], d["period_rad"], abs(u[0] - q[0]), mu, d["multiplier"][0]))

def run_chua(name):
    d = json.load(open("%s/%s.json" % (RES, name)))
    f, J = chua_field(d["system"])
    q = np.array(d["switching_points"][0], dtype=float)
    T = d["period"]
    def rhs(tt, y):
        uu = y[:3]; P = y[3:].reshape(3, 3)
        return np.concatenate([f(uu), (J(uu) @ P).ravel()])
    evs = []
    for s in (-1.0, 1.0):
        e = (lambda s: (lambda tt, y: y[0] - s))(s); evs.append(e)
    # integrate piecewise between crossings so that the kinks of the field are resolved exactly
    y = np.concatenate([q, np.eye(3).ravel()]); t = 0.0
    while t < T - 1e-9:
        def stop(tt, yy):
            return min(abs(yy[0] - 1.0), abs(yy[0] + 1.0)) - 0.0 if tt > 1e-9 else 1.0
        sol = solve_ivp(rhs, (t, T), y, method="DOP853", rtol=1e-13, atol=1e-13, events=[evs[0], evs[1]], first_step=1e-7)
        tes = [te for lst in sol.t_events for te in lst if te > t + 1e-9]
        if not tes:
            y = sol.y[:, -1]; t = T; break
        te = min(tes)
        sol = solve_ivp(rhs, (t, te), y, method="DOP853", rtol=1e-13, atol=1e-13, first_step=1e-7)
        y = sol.y[:, -1]; t = te
    u = y[:3]; M = y[3:].reshape(3, 3)
    ev = np.linalg.eigvals(M)
    ev = sorted(ev, key=lambda z: -abs(z))
    print("%-4s period %.12f  closure %.1e  eigenvalues of M: %s  (certified mu1 %.10g, mu2 %.6g)" % (
        name, T, np.max(np.abs(u - q)), ", ".join("%.8g" % z.real if abs(z.imag) < 1e-9 else "%.4g%+.4gi" % (z.real, z.imag) for z in ev),
        d["mu1"][0], d["mu2"][0]))

if __name__ == "__main__":
    for nm in ("F1", "F2", "F3"):
        run_filippov(nm)
    for nm in ("S1", "S01", "S0111", "S0101111111011111", "D0", "D5", "D16"):
        run_chua(nm)
