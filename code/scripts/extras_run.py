"""Self-symmetry of the orbits and Floquet multipliers by the general method (inverse of DF), for the stored
certificates.  Usage: python3 scripts/extras_run.py [NAME ...]   (a single letter F, S or D selects a family)
With CERTIFICATES=results_pieces the certificates of D10, D13 and D14 with several pieces per segment are used, and it is
checked that they prove the same orbits as those of results/; the output is written to verified_extra/pieces_NAME.json."""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); ROOT = os.path.dirname(CODE)
sys.path.insert(0, CODE); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import numpy as np
import flint
from flint import arb
from pws.systems import filippov_glr, chua_spiral, chua_double_scroll
from pws.core import Problem
from pws.proof import prove_existence
from pws.extras import self_symmetry, general_multipliers, liouville_det, multipliers_from_trace_det
from pws import identify

RES = os.path.join(ROOT, os.environ.get("CERTIFICATES", "results")); VER = os.path.join(ROOT, 'verified'); OUT = os.path.join(ROOT, 'verified_extra')
MAKE = {"filippov": filippov_glr, "chua_spiral": chua_spiral, "chua_double_scroll": chua_double_scroll}
SWAP = {1: 3, 2: 2, 3: 1}


def pair(b):
    c = float(b.mid())
    return (c, float(np.nextafter(float((b - arb(c)).abs_upper()), np.inf)))


def run(name):
    d = json.load(open(os.path.join(RES, name + '.json')))
    t0 = time.time()
    system = MAKE[d["system"]](scale=[Fr(s) for s in d["scale"]])
    segs = [dict(region=s["region"], plane=(s["plane"][0], Fr(s["plane"][1])), S=s["S"]) for s in d["segs"]]
    prob = Problem(system, segs, d["m"])
    xb = np.array([float.fromhex(h) for h in d["xbar_hex"]])
    res = prove_existence(prob, xb, nu=d["nu"], polish=0, verbose=False, keep_A=True)
    assert res["success"]
    out = dict(name=name, r_min=res["r_min"], r_max=res["r_max"])
    if d["system"] != "filippov":
        st, t, dist = self_symmetry(prob, xb, system, SWAP, res["r_min"], res["r_max"])
        out.update(symmetry=st, shift=t, mirror_distance=dist)
    g = general_multipliers(prob, xb, res)
    det = liouville_det(prob, xb, res["r_min"])
    out["K_rad_max"] = max(g["K_rad"])
    out["det_liouville"] = pair(det); out["det_liouville_str"] = str(det)
    if prob.n == 2:
        mu = g["mu"]
        out["mu_general"] = pair(mu); out["mu_general_str"] = str(mu)
        out["det_check"] = bool((mu - det).contains(0))
    else:
        tr = g["trace"]
        out["trace"] = pair(tr)
        r = multipliers_from_trace_det(tr, det)
        if r is not None:
            mu1, mu2 = r
            out["mu1_general"] = pair(mu1); out["mu2_general"] = pair(mu2)
            out["mu1_general_str"] = str(mu1); out["mu2_general_str"] = str(mu2)
        out["det_from_K"] = pair(g["det_from_K"])
        out["det_consistent"] = bool((g["det_from_K"] - det).contains(0)) or bool(abs(g["det_from_K"] - det) < 1)
    out["time"] = time.time() - t0
    if os.path.basename(RES) != "results":
        a = json.load(open(os.path.join(ROOT, "results", name + ".json"))); assert a["scale"] == d["scale"] and a["itinerary"] == d["itinerary"]
        q = lambda z: [Fr(float.fromhex(h)) for h in z["xbar_hex"]]
        dist, r, same = identify.same_orbit(q(a), a["m"], a["r_min"], q(d), d["m"], res["r_max"], [s["plane"][0] for s in segs],
                                            [s["S"] for s in segs], prob.n, [Fr(1)] * prob.n)
        out["same_orbit"] = dict(distance=float(dist), error=float(r), radius_of_uniqueness=res["r_max"], same=same)
        assert same, name
    pre = "" if os.path.basename(RES) == "results" else "pieces_"
    json.dump(out, open(os.path.join(OUT, pre + name + '.json'), 'w'), indent=1)
    v = json.load(open(os.path.join(VER, name + '.json')))
    if prob.n == 2:
        print("%-4s mu general %s | theorem 6.3 %s  [%.0fs]" % (name, out["mu_general_str"][:60], v.get("multiplier_str", "")[:60], out["time"]), flush=True)
    else:
        print("%-4s %-24s d=%.1e | mu1 %s | thm 6.4 %s | mu2 %s | thm 6.4 %s [%.0fs]" % (
            name, out.get("symmetry"), out.get("mirror_distance") or 0, out.get("mu1_general_str", "-")[:34],
            v.get("mu1_str", "")[:34], out.get("mu2_general_str", "-")[:34], v.get("mu2_str", "")[:34], out["time"]), flush=True)
    return out


if __name__ == "__main__":
    names = sorted(f[:-5] for f in os.listdir(RES) if f.endswith('.json'))
    args = sys.argv[1:]
    sel = [nm for nm in names if any(nm == a or (len(a) == 1 and nm.startswith(a)) for a in args)] if args else names
    for nm in sel:
        run(nm)
