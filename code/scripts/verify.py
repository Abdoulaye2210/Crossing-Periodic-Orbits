"""Independent re-verification of the stored certificates.

Usage:  python3 scripts/verify.py NAME [NAME ...]      (a single letter F, S, D or L selects a whole family)

For each orbit the script reads results/NAME.json, which contains the system, the scaling, the domain
decomposition, the truncation order and the numerical solution xbar in hexadecimal floating point notation,
and recomputes from these data alone
  (1) the bounds Y, Z0, Z1, Z2, Z3 and a radius r with p(r) < 0   (existence and local uniqueness),
  (2) the itinerary certificate and the minimality of the period,
  (3) the enclosures of the period and of the Floquet multipliers.
No Newton iteration and no numerical integration is involved.  The output is written to verified/NAME.json."""
import sys, os, json, time
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
import numpy as np
import flint
from flint import arb, fmpq
from pws.systems import filippov_glr, chua_spiral, chua_double_scroll, lorenz_relay
from pws.core import Problem
from pws.proof import prove_existence
from pws.certify import certify_itinerary, count_maxima, multiplier_planar, multipliers_pwl3
from pws.extras import general_multipliers, liouville_det, multipliers_from_trace_det

BASE = os.path.dirname(ROOT)
RES = os.path.join(BASE, 'results'); OUT = os.path.join(BASE, 'verified')
MAKE = {"filippov": filippov_glr, "chua_spiral": chua_spiral, "chua_double_scroll": chua_double_scroll,
        "lorenz_relay": lorenz_relay}


def q_arb(fr):
    fr = Fr(fr)
    return arb(fmpq(fr.numerator, fr.denominator))


def pair(b):
    """(double c, double e) with  ball b  contained in  [c - e, c + e]"""
    c = float(b.mid())
    e = float(np.nextafter(float((b - arb(c)).abs_upper()), np.inf))
    return (c, e)


def verify(name, verbose=True):
    d = json.load(open(os.path.join(RES, name + '.json')))
    t0 = time.time()
    system = MAKE[d["system"]](scale=[Fr(s) for s in d["scale"]])
    segs = [dict(region=s["region"], plane=(s["plane"][0], Fr(s["plane"][1])), S=s["S"]) for s in d["segs"]]
    prob = Problem(system, segs, d["m"])
    xb = np.array([float.fromhex(h) for h in d["xbar_hex"]])
    assert len(xb) == prob.N
    lorenz = d["system"] == "lorenz_relay"
    res = prove_existence(prob, xb, nu=d["nu"], polish=0, verbose=False, keep_A=lorenz)
    out = dict(name=name, N=prob.N, success=bool(res["success"]))
    for k in ("Y", "Z0", "Z1", "Z2", "Z3", "r_min", "r_max"):
        out[k] = res.get(k)
    if not res["success"]:
        print(name, "FAILED"); return out
    assert np.array_equal(res["xbar"], xb)
    r = res["r_min"]
    flint.ctx.prec = 100
    rb = arb(0, float(r))                      # the ball [-r, r]
    tau = arb(0)
    for j in range(prob.M):
        tau += (arb(float(xb[prob.ilam(j)])) + rb) * (2 * prob.segs[j]["S"])
    out["period"], out["period_rad"] = pair(tau); out["period_str"] = str(tau)
    # switching points in the original coordinates (rigorous enclosures)
    pts = []
    for j in range(prob.M):
        kap, s = prob.segs[j]["plane"]
        row = [None] * prob.n
        row[kap] = pair(q_arb(s) * q_arb(system.scale[kap]))
        for t, i in enumerate(prob.th_coords[j]):
            row[i] = pair((arb(float(xb[prob.ith(j, t)])) + rb) * q_arb(system.scale[i]))
        pts.append(row)
    out["switching_points"] = pts
    out["time_existence"] = time.time() - t0
    t1 = time.time()
    it = certify_itinerary(prob, xb, r)
    out["time_itinerary"] = time.time() - t1; out["boxes"] = max(s_["nsub"] for s_ in it["segments"])
    out["itinerary_ok"] = bool(it["ok"]); out["minimal_period"] = bool(it.get("distinct_switching_points", False))
    if prob.n == 2:
        mu = multiplier_planar(prob, xb, r)
        b = mu["mu_ball"]
        out["multiplier"] = pair(b); out["multiplier_str"] = str(b)
        out["stability"] = "stable" if bool(abs(b) < 1) else ("unstable" if bool(abs(b) > 1) else "undetermined")
        ms = str(b)
    elif lorenz:
        # trace of DP from Theorem 6.5, determinant from Theorem 6.3; number of maxima of z on each arc
        g = general_multipliers(prob, xb, res); det = liouville_det(prob, xb, r)
        mu1, mu2 = multipliers_from_trace_det(g["trace"], det)
        out["mu1"] = pair(mu1); out["mu2"] = pair(mu2); out["mu1_str"] = str(mu1); out["mu2_str"] = str(mu2)
        out["trace_str"] = str(g["trace"]); out["det_str"] = str(det)
        out["stability"] = "saddle" if (bool(abs(mu1) > 1) and bool(abs(mu2) < 1)) else "undetermined"
        out["maxima_z"], out["maxima_boxes"] = count_maxima(prob, xb, r, 2)
        word = "".join(("L" if sg["region"] == 1 else "R") * c for sg, c in zip(prob.segs, out["maxima_z"]))
        out["word"] = min(word[i:] + word[:i] for i in range(len(word)))
        out["itinerary_ok"] = out["itinerary_ok"] and out["word"] == name
        ms = out["mu1_str"] + ", " + out["mu2_str"]
    else:
        mu = multipliers_pwl3(prob, xb, r)
        out["mu1"] = mu.get("mu1"); out["mu2"] = mu.get("mu2")
        out["mu1_str"] = str(mu.get("mu1_ball")); out["mu2_str"] = str(mu.get("mu2_ball"))
        out["T_trace"] = mu["T"]; out["D_det"] = mu["D"]
        out["stability"] = "saddle" if mu["saddle"] else "undetermined"
        ms = out["mu1_str"] + ", " + out["mu2_str"]
    out["time"] = time.time() - t0
    os.makedirs(OUT, exist_ok=True)
    json.dump(out, open(os.path.join(OUT, name + '.json'), 'w'), indent=1)
    if verbose:
        print("%-4s N=%5d  r=%.2e (stored %.2e)  itinerary %s  minimal period %s  period %.15g +/- %.1e  multipliers %s  %s  [%.0fs]" % (
            name, prob.N, r, d["r_min"], out["itinerary_ok"], out["minimal_period"], out["period"], out["period_rad"],
            ms, out["stability"], out["time"]), flush=True)
    return out


if __name__ == "__main__":
    names = sorted(f[:-5] for f in os.listdir(RES) if f.endswith('.json'))
    flags = [a for a in sys.argv[1:] if a.startswith("--")]
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    sel = [nm for nm in names if any(nm == a or (len(a) == 1 and nm.startswith(a)) for a in args)] if args else names
    for nm in sel:
        if os.path.exists(os.path.join(OUT, nm + '.json')) and '--force' not in flags:
            continue
        verify(nm)
