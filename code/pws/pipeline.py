"""From a starting point to a complete certificate: existence, itinerary, period, Floquet multipliers."""
import json, time
import numpy as np
import flint
from flint import arb
from fractions import Fraction as Fr
from .orbits import integrate_orbit, build_problem, resolution_indicator
from .proof import prove_existence
from .certify import certify_itinerary, count_maxima, multiplier_planar, multipliers_pwl3
from .core import Problem


def _continuous_pwl(prob):
    """all fields affine and the field continuous across every switching plane of the itinerary"""
    S = prob.sys
    if any(not f.is_affine() for f in S.fields.values()):
        return False
    for j in range(prob.M):
        a, b = prob.segs[j - 1]["region"], prob.segs[j]["region"]
        if a != b and not S.continuous_across(a, b, (prob.segs[j]["plane"][0], prob.segs[j]["plane"][1])):
            return False
    return True


def ball_str(mid, rad, digits=None):
    return "%.17g +/- %.3g" % (mid, rad)


M_SINGLE = (16, 24, 32, 48, 64, 96, 128)


def predicted_tail(system, segs, S_list, m, nu=2.0):
    """tail term lam (nu + 1/nu) beta / (2m) of Z1 with the linear part of the fields only"""
    worst = 0.0
    for sg, S in zip(segs, S_list):
        beta = max(sum(abs(float(x)) for x in row) for row in system.fields[sg["region"]].B)
        worst = max(worst, (sg["t1"] - sg["t0"]) / (2 * S) * (nu + 1 / nu) * beta / (2 * m))
    return worst


def numerical_solution(system, segs, m, lam_max=None):
    """approximate zero with truncation order m.  lam_max None: one Chebyshev series per segment (S_j = 1);
    otherwise the segments are divided into pieces of half-length at most lam_max."""
    if lam_max is None:
        S_list = [1] * len(segs)
    else:
        S_list = [max(1, int(np.ceil((s["t1"] - s["t0"]) / (2 * lam_max)))) for s in segs]
    prob, x0 = build_problem(system, segs, m, S_list=S_list)
    return prob, prob.newton(x0)


def existence(system, segs, m=None, lam_max=None, nu=2.0, verbose=False, r_goal=1e-12):
    """existence proof.  If m is not given, one series per segment is used with the smallest truncation order of
    the list M_SINGLE for which the predicted tail term of Z1 is at most 0.5 and the proof succeeds with r <= r_goal."""
    if m is not None:
        prob, xb = numerical_solution(system, segs, m, lam_max)
        return prob, prove_existence(prob, xb, nu=nu, verbose=verbose)
    for m_ in M_SINGLE:
        if predicted_tail(system, segs, [1] * len(segs), m_, nu) > 0.5:
            continue
        prob, xb = numerical_solution(system, segs, m_)
        res = prove_existence(prob, xb, nu=nu, verbose=verbose)
        if res["success"] and res["r_min"] <= r_goal:
            break
    return prob, res


def run_orbit(system, name, u0_orig, region0, T, nu=2.0, verbose=True, m=None, lam_max=None):
    t0 = time.time()
    d = [float(x) for x in system.scale]
    u0 = [u0_orig[i] / d[i] for i in range(system.n)]
    segs = integrate_orbit(system, u0, region0, T)
    t1 = time.time()
    prob, res = existence(system, segs, m, lam_max, nu, verbose)
    m = prob.m; t_exist = time.time() - t1
    if verbose:
        print("%s: itinerary %s, m=%d" % (name, "".join(str(s["region"]) for s in prob.segs), m), flush=True)
    out = dict(name=name, system=system.name, scale=[str(x) for x in system.scale], m=m, nu=nu,
               itinerary="".join(str(s["region"]) for s in prob.segs),
               segs=[dict(region=s["region"], plane=[s["plane"][0], str(s["plane"][1])], S=s["S"]) for s in prob.segs],
               N=prob.N, pieces=prob.P, segments=prob.M)
    for k in ("Y", "Z0", "Z1", "Z1_tail", "Z1_fin", "Z2", "Z3", "normA", "success", "r_min", "r_max"):
        if k in res:
            out[k] = res[k]
    if not res["success"]:
        out["time"] = time.time() - t0
        return out, prob, res["xbar"]
    xb = res["xbar"]
    r = res["r_min"]
    out["xbar_hex"] = [float(v).hex() for v in xb]
    # period
    flint.ctx.prec = 100
    tau = arb(0)
    for j in range(prob.M):
        tau += arb(float(xb[prob.ilam(j)])) * (2 * prob.segs[j]["S"])
    out["period"] = float(tau.mid())
    out["period_rad"] = float(np.nextafter(float((2 * prob.P * arb(float(r)) + tau.rad()).abs_upper()), np.inf))
    out["durations"] = [2 * prob.segs[j]["S"] * float(xb[prob.ilam(j)]) for j in range(prob.M)]
    # switching points in the original coordinates
    pts = []
    for j in range(prob.M):
        kap, s = prob.segs[j]["plane"]
        p = [None] * prob.n
        p[kap] = float(s) * d[kap]
        for t, i in enumerate(prob.th_coords[j]):
            p[i] = float(xb[prob.ith(j, t)]) * d[i]
        pts.append(p)
    out["switching_points"] = pts
    out["switching_points_rad"] = [float(np.nextafter(1.0000001 * d[i] * r, np.inf)) for i in range(prob.n)]
    # itinerary certificate
    t2 = time.time()
    it = certify_itinerary(prob, xb, r)
    out["time_existence"] = t_exist; out["time_itinerary"] = time.time() - t2
    if system.name == "lorenz_relay":
        out["maxima_z"], out["maxima_boxes"] = count_maxima(prob, xb, r, 2)
    out["itinerary_ok"] = it["ok"]
    out["itinerary_reason"] = it.get("reason", "")
    out["minimal_period"] = bool(it.get("distinct_switching_points", False))
    out["itinerary_nsub"] = [s["nsub"] for s in it.get("segments", [])]
    out["normal_velocities"] = [(s["v_in"], s["v_out"]) for s in it.get("segments", [])]
    # multipliers
    if prob.n == 2:
        mu = multiplier_planar(prob, xb, r)
        out["multiplier"] = mu["mu"]; out["int_div"] = mu["int_div"]; out["ratio"] = mu["ratio"]
        b = mu["mu_ball"]
        out["stability"] = "stable" if bool(abs(b) < 1) else ("unstable" if bool(abs(b) > 1) else "undetermined")
    elif prob.n == 3 and not _continuous_pwl(prob):
        # nonlinear or discontinuous fields: trace of DP from Theorem 6.5, determinant from Theorem 6.3
        from .extras import general_multipliers, liouville_det, multipliers_from_trace_det
        res2 = prove_existence(prob, xb, nu=nu, polish=0, verbose=False, keep_A=True)
        g = general_multipliers(prob, xb, res2)
        det = liouville_det(prob, xb, res2["r_min"])
        mm = multipliers_from_trace_det(g["trace"], det)
        out["mult_kind"] = "general"; out["trace_str"] = str(g["trace"]); out["det_str"] = str(det)
        out["K_rad_max"] = max(g["K_rad"])
        if mm is not None:
            mu1, mu2 = mm
            out["mu1"] = float(mu1.mid()); out["mu2"] = float(mu2.mid())
            out["mu1_str"] = str(mu1); out["mu2_str"] = str(mu2)
            out["stability"] = "saddle" if (bool(abs(mu1) > 1) and bool(abs(mu2) < 1)) else "undetermined"
        else:
            out["stability"] = "undetermined"
        mu = dict(mu_ball=None)
    elif prob.n == 3:
        mu = multipliers_pwl3(prob, xb, r)
        out["mult_kind"] = mu["kind"]; out["T_trace"] = mu["T"]; out["D_det"] = mu["D"]
        out["mult_pert"] = mu["pert"]; out["mult_growth"] = mu["growth"]
        if mu["kind"] == "real":
            out["mu1"] = mu["mu1"]; out["mu2"] = mu["mu2"]
            out["mu1_str"] = str(mu["mu1_ball"]); out["mu2_str"] = str(mu["mu2_ball"])
        out["stability"] = "saddle" if mu["saddle"] else "undetermined"
    out["time"] = time.time() - t0
    if verbose:
        if prob.n == 2:
            print("   itinerary certified: %s (minimal period: %s); period = %.15g +/- %.1e; multiplier = %s -> %s  [%.0fs]" % (
                out["itinerary_ok"], out["minimal_period"], out["period"], out["period_rad"], mu["mu_ball"], out["stability"], out["time"]), flush=True)
        else:
            print("   itinerary certified: %s (minimal period: %s); period = %.15g +/- %.1e; multipliers %s, %s -> %s  [%.0fs]" % (
                out["itinerary_ok"], out["minimal_period"], out["period"], out["period_rad"], out.get("mu1_str"), out.get("mu2_str"), out["stability"], out["time"]), flush=True)
    return out, prob, xb
