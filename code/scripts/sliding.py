"""Computer-assisted proof of the periodic orbit Gamma_0 with a sliding segment (Theorem 1.1 (ii)).

The orbit starts at the fold point p0 = (beta + eps, 1) of g1, follows an arc in R1 to the line {u2 = 1}, an arc in
R2 back to the line, and lands at (theta, 1) with 0 < theta < beta + eps, on the attracting sliding segment, where
Filippov's sliding vector field carries it to p0.  The two arcs are the zero of the map F of an open chain: the
starting point is given, and the unknown theta_0 is the landing point.
Usage:  python3 scripts/sliding.py          proof from the numerical solution (stored in results/G0.json)
        python3 scripts/sliding.py verify   proof from the stored data only"""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); ROOT = os.path.dirname(CODE)
sys.path.insert(0, CODE); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import numpy as np
import flint
from flint import arb, acb
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from pws.systems import filippov_glr
from pws.core import ArbBackend, Problem
from pws.orbits import build_problem
from pws.proof import prove_existence
from pws.certify import certify_itinerary, field_eval
from pws.extras import q2arb
from orbit_list import FILIPPOV_SCALE

SYS = filippov_glr(scale=FILIPPOV_SCALE)
INFO = SYS.info
B0 = INFO["beta"] + INFO["eps"]                     # beta + eps
D = [Fr(x) for x in SYS.scale]
P0 = [B0 / D[0], Fr(1) / D[1]]                      # the fold point in the scaled variables


def numerical(m, scale=FILIPPOV_SCALE, pieces=(1, 1)):
    S = filippov_glr(scale=scale)
    b = float(B0); d = [float(x) for x in S.scale]; start = [B0 / S.scale[0], Fr(1) / S.scale[1]]
    g2 = S.fields_orig[2]
    arc1 = lambda t: np.array([np.exp(b * t) * (b * np.cos(t) + np.sin(t)), np.exp(b * t) * (-b * np.sin(t) + np.cos(t))])
    t1 = brentq(lambda t: arc1(t)[1] - 1.0, 3.5, 6.0, xtol=1e-15)
    q1 = arc1(t1); q1[1] = 1.0
    ev = lambda t, u: u[1] - 1.0
    ev.terminal = True; ev.direction = -1
    s = solve_ivp(lambda t, u: g2.eval_float(u), (0, 50), q1, method="DOP853", rtol=1e-13, atol=1e-13, events=ev,
                  dense_output=True, max_step=0.02, first_step=1e-5)
    t2 = s.t_events[0][0]; q2 = s.y_events[0][0].copy(); q2[1] = 1.0
    sc = lambda u: np.array([u[0] / d[0], u[1] / d[1]])
    plane = S.planes()[0]
    dense1 = lambda t: np.array([arc1(np.atleast_1d(t))[i] / d[i] for i in range(2)])
    dense2 = lambda t: np.array([s.sol(np.atleast_1d(t))[i] / d[i] for i in range(2)])
    segs = [dict(region=1, plane=plane, t0=0.0, t1=t1, dense=dense1, u_in=sc(q2)),
            dict(region=2, plane=plane, t0=0.0, t1=t2, dense=dense2, u_in=sc(q1))]
    prob, x0 = build_problem(S, segs, m, S_list=list(pieces), start=start)
    return prob, prob.newton(x0)


def main(verify=False):
    t0 = time.time()
    fres = os.path.join(ROOT, "results", "G0.json")
    if verify:
        dd = json.load(open(fres)); plane = SYS.planes()[0]
        prob = Problem(SYS, [dict(region=1, plane=plane, S=1), dict(region=2, plane=plane, S=1)], dd["m"], start=P0)
        xb = np.array([float.fromhex(h) for h in dd["xbar_hex"]])
        res = prove_existence(prob, xb, polish=0, verbose=False)
        assert np.array_equal(res["xbar"], xb)
    else:
        for m in (24, 32, 48, 64):
            prob, xb = numerical(m)
            res = prove_existence(prob, xb, verbose=False)
            if res["success"] and res["r_min"] <= 1e-12:
                break
    assert res["success"]
    xb = res["xbar"]; r = res["r_min"]
    # exact checks at the fold point: it lies on the line and the normal component of g1 is zero there
    kap, s = SYS.planes()[0]
    f1 = SYS.fields[1]
    assert P0[kap] == s and f1.b[kap] + sum(f1.B[kap][l] * P0[l] for l in range(2)) == 0 and not f1.Q
    it = certify_itinerary(prob, xb, r, fold_start=True)
    assert it["ok"], it
    flint.ctx.prec = 100
    bk = ArbBackend(); rb = arb(0, float(r))
    q1 = (arb(float(xb[prob.ith(1, 0)])) + rb) * q2arb(D[0])
    th = (arb(float(xb[prob.ith(0, 0)])) + rb) * q2arb(D[0])
    tau1 = 2 * (arb(float(xb[prob.ilam(0)])) + rb); tau2 = 2 * (arb(float(xb[prob.ilam(1)])) + rb)
    b, al, ep = q2arb(B0), q2arb(INFO["alpha"]), q2arb(INFO["eps"])
    assert bool(th > 0) and bool(th < b)
    # On [theta, b] x {1}: g1_1 = b u + 1 > 0, g1_2 = b - u >= 0, g2_1 = -u + 1/al + ep u^2 > 0 and
    # g2_2 = -al u - 1 + ep (u^2 + 1) < 0, so the segment is attracting (u < b) and the sliding velocity is positive.
    box = th.union(b)
    assert bool(b * box + 1 > 0) and bool(-box + 1 / al + ep * box * box > 0) and bool(-al * box - 1 + ep * (box * box + 1) < 0)

    def inv_speed(u, _):
        a1, a2 = b * u + 1, b - u
        c1, c2 = -u + 1 / al + ep * u * u, -al * u - 1 + ep * (u * u + 1)
        return (a2 - c2) / (a2 * c1 - c2 * a1)
    # integral between exact end points, and a bound of the integrals over the short pieces between these points and the true ones
    m0, m1 = arb(th.mid()), arb(b.mid()); Ts = acb.integral(inv_speed, acb(m0), acb(m1)).real
    for end, mid in ((th, m0), (b, m1)):
        Ts = Ts + arb(0, float(np.nextafter(float((abs(end - mid) * abs(inv_speed(end, None))).abs_upper()), np.inf)))
    T = tau1 + tau2 + Ts
    pair = lambda v: (float(v.mid()), float(np.nextafter(float((v - arb(float(v.mid()))).abs_upper()), np.inf)))
    out = dict(name="G0", system="filippov", m=prob.m, N=prob.N, r_min=r, r_max=res["r_max"],
               **{k: res[k] for k in ("Y", "Z0", "Z1", "Z2", "Z3")},
               q1=pair(q1), landing=pair(th), tau1=pair(tau1), tau2=pair(tau2), sliding_time=pair(Ts), period=pair(T),
               boxes=[sg["nsub"] for sg in it["segments"]], time=time.time() - t0, xbar_hex=[float(v).hex() for v in xb])
    if not verify:
        json.dump(out, open(fres, "w"), indent=1)
    os.makedirs(os.path.join(ROOT, "verified_extra"), exist_ok=True)
    json.dump({k: v for k, v in out.items() if k != "xbar_hex"}, open(os.path.join(ROOT, "verified_extra", "G0.json"), "w"), indent=1)
    print("Gamma_0: m=%d N=%d Y=%.1e Z1=%.3f Z2=%.1e r=%.1e  switching point %s  landing point %s" % (
        prob.m, prob.N, res["Y"], res["Z1"], res["Z2"], r, q1, th))
    print("         durations %s, %s, sliding time %s, period %s  boxes %s" % (tau1, tau2, Ts, T, out["boxes"]))


if __name__ == "__main__":
    main("verify" in sys.argv[1:])
