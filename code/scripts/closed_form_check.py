"""Second proof of the periodic orbits of Chua's circuit, with the flow in closed form (pws/closedform.py), and
comparison with the enclosures obtained from Chebyshev series.  Usage: python3 scripts/closed_form_check.py
Output: verified_extra/closed_form.json"""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); ROOT = os.path.dirname(CODE)
sys.path.insert(0, CODE); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import numpy as np
from flint import arb
from pws.systems import chua_spiral, chua_double_scroll
from pws.closedform import ClosedForm

MAKE = {"chua_spiral": chua_spiral, "chua_double_scroll": chua_double_scroll}
RES = os.path.join(ROOT, "results")


def hits(ball, mid, rad):
    """the ball and the interval [mid - rad, mid + rad] have a common point"""
    return bool(abs(ball - arb(mid)) <= arb(rad)) or (ball - arb(mid)).overlaps(arb(0, float(np.nextafter(rad, np.inf))))


def main():
    out = {}; t_all = 0.0
    names = sorted((f[:-5] for f in os.listdir(RES) if f[0] in "SD"), key=lambda s: (s[0], len(s), s))
    for nm in names:
        d = json.load(open(os.path.join(RES, nm + ".json")))
        v = json.load(open(os.path.join(ROOT, "verified", nm + ".json")))
        S = MAKE[d["system"]]()
        t0 = time.time()
        for prec in (128, 192, 256):                 # working precision in bits, increased when a proof fails
            C = ClosedForm(S, [int(c) for c in d["itinerary"]], [Fr(s["plane"][1]) for s in d["segs"]], prec=prec)
            x = C.refine(list(d["durations"]) + d["switching_points"][0][1:])
            p = C.prove(x)
            if p["success"]:
                break
        assert p["success"], nm
        ok, L = C.certify(x, p["r"]); assert ok, nm
        T, mu1, mu2 = C.multipliers(x, p["r"])
        dt = time.time() - t0; t_all += dt
        agree = hits(T, v["period"], v["period_rad"]) and hits(mu1, *v["mu1"]) and hits(mu2, *v["mu2"])
        assert agree, nm
        out[nm] = dict(M=C.M, unknowns=len(x), prec=prec, r=p["r"], Y=p["Y"], Z=p["Z"], boxes=L, period=str(T), mu1=str(mu1), mu2=str(mu2),
                       agree=agree, time=dt, time_chebyshev=v["time"])
        print("%-14s M=%2d r=%.1e boxes=%d T=%s mu1=%s  agree %s  %.2fs (Chebyshev %.1fs)" % (nm, C.M, p["r"], L, str(T)[:24], str(mu1)[:22], agree, dt, v["time"]), flush=True)
    json.dump(out, open(os.path.join(ROOT, "verified_extra", "closed_form.json"), "w"), indent=1)
    print("%d orbits proved a second time, all enclosures agree; closed form %.1f s, Chebyshev series %.1f s" % (len(out), t_all, sum(o["time_chebyshev"] for o in out.values())))


if __name__ == "__main__":
    main()
