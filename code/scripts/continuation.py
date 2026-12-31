"""Rigorous continuation in beta of the four periodic orbits of the planar Filippov system (Theorem 1.2).

The parameter interval is covered by small intervals [b0 - h, b0 + h].  On each of them the numerical solution is
x(s) = x0 + s x1, s = beta - b0, and the bounds of Theorem 4.2 are made uniform in s:
  Y      : F(x0 + s x1; b0 + s) is a polynomial of degree 3 in s; its coefficients are obtained from its values at
           s = -h, 0, h, 2h, and the norms of A times the coefficients are added;
  Z(r)   : || I - A DF(x; b0 + s) || <= Z0 + Z1 + Z2 (r + rho) + Z3 (r + rho)^2 + h Zb(r + rho),
           for || x - x(s) || <= r, with rho = h ||x1|| and Zb a bound of || A d/dbeta DF ||.
The itinerary certificate and the multiplier are evaluated with the radius r + rho and with beta replaced by the
interval.  Neighbouring intervals share an end point, and the two zeros found there are equal, because the second
one lies in the ball of radius r_max in which the first one is unique.
For Gamma_0 the two arcs form an open chain that starts at the fold point (beta + eps, 1), as in sliding.py.

The orbits of Theorem 1.1 were proved with one series per arc and another scaling.  same_orbit() cuts the arc in R1
of the stored solution into two halves, rescales it, and checks that the zero of Theorem 1.1 lies in the ball in
which the zero of the first interval is unique at beta = 0.83061.  Hence the branch passes through that orbit.
Usage: python3 scripts/continuation.py G0 [G1 G2 G3]        (writes verified_extra/branch_G0.json ...)
       python3 scripts/continuation.py same G0 [G1 G2 G3]   (only the first interval and same_orbit, a few seconds;
                                                             writes verified_extra/same_orbits.json)
The exit code is zero only if every branch has been proved on the whole interval [0.79, 0.84] without a gap."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); ROOT = os.path.dirname(CODE)
sys.path.insert(0, CODE); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import numpy as np
import flint
from flint import arb, arb_mat
from pws.systems import filippov_glr, BallCoef
from pws.core import Problem, ArbBackend
from pws.orbits import integrate_orbit, build_problem
from pws.proof import prove_existence, ub
from pws.extras import xnorm_ub
from pws.certify import certify_itinerary, multiplier_planar
from pws import identify
from orbit_list import ORBITS

BMIN, BMAX = Fr(79, 100), Fr(84, 100)
START = Fr(83061, 100000)
# name: (name in orbit_list, scale d of the variables (d, 3d/10), truncation order, expected position of mu)
CASES = {"G0": (None, 40, 24, 0), "G1": ("F1", 50, 24, +1), "G2": ("F2", 250, 28, -1), "G3": ("F3", 2000, 32, +1)}
PIECES = (2, 1)                                   # pieces of the arcs in R1 and R2
DEN = 10 ** 12                                    # the interval end points are multiples of 1/DEN


EPS = Fr(5, 100000)


def problem(d, beta, m, chain=False):
    S = filippov_glr(scale=[Fr(d), Fr(3 * d, 10)], beta=beta)
    plane = S.planes()[0]
    start = [(beta + EPS) / d, Fr(10, 3 * d)] if chain else None
    return Problem(S, [dict(region=1, plane=plane, S=PIECES[0]), dict(region=2, plane=plane, S=PIECES[1])], m, start=start)


def F_ball(d, beta, m, x, chain=False):
    """finite part and tails of F at the (exact) vector of balls x"""
    p = problem(d, beta, m, chain)
    return p.F(ArbBackend(), x, K=2 * m)


def norm_of_A_times(res, prob, A, fin, tails):
    """|| A (fin, tails) ||_X, upper bound"""
    m = prob.m
    v = arb_mat(prob.N, 1, fin); Am = res["A_arb"]
    w = Am * v
    vals = np.array([ub(w[i, 0]) for i in range(prob.N)])
    t = np.zeros(res["lay"].ncomp)
    for (p, i), tl in tails.items():
        s = arb(0)
        for k in range(m, 2 * m):
            s += abs(tl[k - m]) * arb(2.0 ** (k + 1)) / (2 * k)
        t[res["lay"].comp_seq(p, i)] = ub(s)
    return xnorm_ub(res["lay"], prob, vals, t)


def step(d, m, sign, b0, h, x0):
    """try to prove the branch on [b0 - h, b0 + h]; returns a dict or None"""
    chain = (sign == 0)
    prob = problem(d, b0, m, chain)
    x0 = prob.newton(x0)
    res = prove_existence(prob, x0, verbose=False, polish=1, keep_A=True)
    if not res["success"]:
        return None
    x0 = res["xbar"]; A = res["A"]; N = prob.N
    # predictor: dF/dbeta by a symmetric difference (F is affine in beta)
    from pws.core import FloatBackend
    dFb = (np.array(problem(d, b0 + 1, m, chain).F(FloatBackend(), list(x0))) - np.array(problem(d, b0 - 1, m, chain).F(FloatBackend(), list(x0)))) / 2
    x1 = -A @ dFb
    flint.ctx.prec = 100
    res["A_arb"] = arb_mat(N, N, [arb(v) for v in A.ravel().tolist()])
    hb = arb(flint.fmpq(h.numerator, h.denominator))
    xa = [arb(float(v)) for v in x0]; xd = [arb(float(v)) * hb for v in x1]
    val = {}
    for q in (-1, 0, 1, 2):
        val[q] = F_ball(d, b0 + q * h, m, [xa[i] + q * xd[i] for i in range(N)], chain)

    def comb(fun):
        fin = [fun(val[-1][0][i], val[0][0][i], val[1][0][i], val[2][0][i]) for i in range(N)]
        tl = {key: [fun(val[-1][1][key][k], val[0][1][key][k], val[1][1][key][k], val[2][1][key][k]) for k in range(m)] for key in val[0][1]}
        return fin, tl
    g2 = lambda a, b, c, e: (c + a) / 2 - b
    g3 = lambda a, b, c, e: (e - b - 4 * g2(a, b, c, e) - (c - a)) / 6
    g1 = lambda a, b, c, e: (c - a) / 2 - g3(a, b, c, e)
    Y = arb(0)
    for fun in (lambda a, b, c, e: b, g1, g2, g3):
        Y += arb(norm_of_A_times(res, prob, A, *comb(fun)))
    lay = res["lay"]
    x1n = xnorm_ub(lay, prob, np.abs(x1))
    rho = hb * arb(x1n)
    # Zb(R): only the pieces in R1 (0 .. PIECES[0]-1) contain beta, with coefficient delta_{il}
    th, lam, a = prob.unpack([abs(v) for v in xa])
    an = [[sum((a[p][i][k] * arb(2.0 ** (k + 1) if k else 1.0) for k in range(m)), arb(0)) for i in range(2)] for p in range(PIECES[0])]

    def Zb(R):
        s = np.zeros(lay.ncomp)
        best = arb(0)
        for I in range(lay.ncomp):
            t = arb(0)
            for p in range(PIECES[0]):
                for i in range(2):
                    c = an[p][i] + R + lam[0] + R
                    f = arb(float(res["Nn"][I, 2 * p + i])) + (arb(float(res["tailfac"])) if I == lay.comp_seq(p, i) else arb(0))
                    t += f * c
            up = arb(ub(t))
            if bool(up > best): best = up
        return best
    Zb1 = Zb(rho * 2)

    def Z(r):
        R = r + rho
        return arb(res["Z0"]) + arb(res["Z1"]) + arb(res["Z2"]) * R + arb(res["Z3"]) * R * R + hb * Zb1
    good = lambda r: bool(r <= rho) and bool(Y + Z(r) * r < r)
    Zs = Z(arb(0))
    if not bool(Zs < 1):
        return None
    r = arb(ub(Y / (1 - Zs))); ok = False
    for fac in (1.0, 1.05, 1.2, 1.5, 2.0):
        if good(r * arb(fac)):
            r = arb(ub(r * arb(fac))); ok = good(r)
            if ok: break
    if not ok:
        return None
    rmax = r
    for fac in (1.0, 0.5, 0.25, 0.1, 0.05, 0.02):
        if good(rho * arb(fac)) and bool(rho * arb(fac) > r):
            rmax = arb(float(np.nextafter(float((rho * arb(fac)).mid()), 0.0))); break
    if not good(rmax):
        rmax = r
    # itinerary and multiplier, uniformly in beta
    R = ub(r + rho)
    pb = problem(d, BallCoef(b0, h), m, chain)
    it = certify_itinerary(pb, x0, R, nsubs=(8, 16, 32, 64), fold_start=chain)
    if not it["ok"] or not (chain or it["distinct_switching_points"]):
        return None
    if chain:
        # landing point on the attracting sliding segment, positive sliding velocity up to the fold point
        th = (arb(float(x0[prob.ith(0, 0)])) + arb(0, R)) * d
        bb = ArbBackend().const(BallCoef(b0 + EPS, h)); ep = ArbBackend().const(EPS); box = th.union(bb)
        if not (bool(th < bb) and bool(bb * box + 1 > 0) and bool(-box + 10 + ep * box * box > 0)
                and bool(-box / 10 - 1 + ep * (box * box + 1) < 0)):
            return None
        mu = arb(0)
    else:
        mu = multiplier_planar(pb, x0, R)["mu_ball"]
        if (sign > 0 and not bool(mu > 1)) or (sign < 0 and not (bool(mu < 1) and bool(mu > 0))):
            return None
    q = [(arb(float(x0[prob.ith(j, 0)])) + arb(0, R)) * d for j in range(2)]
    return dict(b0=b0, h=h, x0=x0, x1=x1, r=float(r.abs_upper()), rmax=float(rmax.abs_lower()), Y=ub(Y), Z=ub(Zs), rho=ub(rho),
                mu=(float(mu.lower()), float(mu.upper())), q=[(float(v.lower()), float(v.upper())) for v in q], prob=prob, lay=lay)


def glued(left, right):
    """the zeros of the two neighbouring steps at the common end point coincide"""
    hl = arb(flint.fmpq(left["h"].numerator, left["h"].denominator)); hr = arb(flint.fmpq(right["h"].numerator, right["h"].denominator))
    N = len(left["x0"])
    dif = np.array([ub(arb(float(left["x0"][i])) + hl * arb(float(left["x1"][i])) - arb(float(right["x0"][i])) + hr * arb(float(right["x1"][i]))) for i in range(N)])
    dist = xnorm_ub(left["lay"], left["prob"], dif)
    return bool(arb(dist) + arb(right["r"]) < arb(left["rmax"])) or bool(arb(dist) + arb(left["r"]) < arb(right["rmax"]))


def first_guess(case):
    """numerical solution for beta = START"""
    nm, d, m, sign = CASES[case]
    if sign == 0:
        from sliding import numerical
        return numerical(m, [Fr(d), Fr(3 * d, 10)], PIECES)[1]
    o = [q for q in ORBITS if q[0] == nm][0]
    S = filippov_glr(scale=[Fr(d), Fr(3 * d, 10)])
    segs = integrate_orbit(S, [o[2][0] / d, o[2][1] / (0.3 * d)], 1, o[4])
    prob, x = build_problem(S, segs, m, S_list=list(PIECES))
    return prob.newton(x)


def same_orbit(case, st):
    """Theorem 1.1 and the branch give the same orbit at beta = START.  st: the interval [START, START + 2h]."""
    nm, d, m, sign = CASES[case]
    f = json.load(open(os.path.join(ROOT, "results", "%s.json" % (nm or "G0"))))
    x = [Fr(float.fromhex(v)) for v in f["xbar_hex"]]         # variables scaled by (1, 3/10), here by (d, 3d/10)
    c = [Fr(float(u)) - st["h"] * Fr(float(v)) for u, v in zip(st["x0"], st["x1"])]       # the centre at beta = START
    assert st["b0"] - st["h"] == START
    dist, r, ok = identify.same_orbit(x, f["m"], f["r_min"], c, m, st["rmax"], [1, 1], PIECES, 2, [Fr(1, d)] * 2)
    return dict(distance=float(dist), error_of_theorem_1=float(r), radius_of_uniqueness=st["rmax"], same=ok)


def same(cases):
    out = {}
    for case in cases:
        nm, d, m, sign = CASES[case]; h = Fr(1, 10 ** 6)
        st = step(d, m, sign, START + h, h, first_guess(case))
        o = same_orbit(case, st) if st else dict(same=False)
        f = os.path.join(ROOT, "verified_extra", "branch_%s.json" % case)
        if st and os.path.exists(f):                          # the same interval as in the stored branch
            z = [q for q in json.load(open(f))["steps"] if q["lo"] == str(START)][0]
            o["agrees_with_stored_interval"] = z["hi"] == str(START + 2 * h) and all(abs(z[k] - st[k]) < 1e-3 * z[k] for k in ("r", "rmax", "Y", "Z", "rho"))
        out[case] = o; print(case, o, flush=True)
    json.dump(out, open(os.path.join(ROOT, "verified_extra", "same_orbits.json"), "w"), indent=1)
    if not all(o["same"] and o.get("agrees_with_stored_interval", True) for o in out.values()):
        sys.exit(1)


def branch(case):
    """prove the branch; True if the intervals cover [BMIN, BMAX] without a gap"""
    nm, d, m, sign = CASES[case]
    t0 = time.time()
    xs = first_guess(case)
    rec = []
    for direction in (+1, -1):
        edge = START; x0 = xs; h = Fr(1, 10 ** 6); prev = None; x1 = None
        end = BMAX if direction > 0 else BMIN
        while (end - edge) * direction > 0:
            if (end - edge) * direction < 2 * h:
                h = (end - edge) * direction / 2
            b0 = edge + direction * h
            guess = x0 if x1 is None else x0 + float((b0 - bprev)) * x1
            st = step(d, m, sign, b0, h, guess)
            if st is not None and prev is not None:
                L, Rr = (prev, st) if direction > 0 else (st, prev)
                if not glued(L, Rr):
                    st = None
            if st is None:
                h = Fr(int(h * DEN * 6 / 10), DEN)
                if h < Fr(1, 10 ** 10):
                    print(case, "stopped at beta =", float(edge), flush=True); break
                continue
            if prev is None:
                first = st if direction > 0 else first
                if direction > 0:
                    identity = same_orbit(case, st)
                    if not identity["same"]:
                        print("the orbit of Theorem 1.1 is not in the ball"); return False
                if direction < 0 and not glued(st, first):
                    print("the two halves are not glued"); return False
            rec.append(dict(lo=str(b0 - h), hi=str(b0 + h), r=st["r"], rmax=st["rmax"], mu=st["mu"], q=st["q"], Y=st["Y"], Z=st["Z"], rho=st["rho"]))
            x0, x1, bprev, prev = st["x0"], st["x1"], b0, st
            edge = b0 + direction * h
            h = Fr(int(h * DEN * 12 / 10), DEN)
            if len(rec) % 500 == 0:
                print(case, len(rec), "beta edge %.6f h %.2e mu [%.4f, %.4f] q %s  %.0fs" % (float(edge), float(h), *st["mu"], [round(v[0], 3) for v in st["q"]], time.time() - t0), flush=True)
    if not rec:
        return False
    rec.sort(key=lambda z: Fr(z["lo"]))
    ok = all(rec[i]["hi"] == rec[i + 1]["lo"] for i in range(len(rec) - 1))
    out = dict(case=case, m=m, scale=[str(Fr(d)), str(Fr(3 * d, 10))], beta_min=rec[0]["lo"], beta_max=rec[-1]["hi"], intervals=len(rec), contiguous=ok,
               mu_min=min(z["mu"][0] for z in rec), mu_max=max(z["mu"][1] for z in rec),
               q0=[min(z["q"][0][0] for z in rec), max(z["q"][0][1] for z in rec)], q1=[min(z["q"][1][0] for z in rec), max(z["q"][1][1] for z in rec)],
               h_min=min(float(Fr(z["hi"]) - Fr(z["lo"])) / 2 for z in rec), h_max=max(float(Fr(z["hi"]) - Fr(z["lo"])) / 2 for z in rec),
               same_as_theorem_1=identity, time=time.time() - t0, steps=rec)
    json.dump(out, open(os.path.join(ROOT, "verified_extra", "branch_%s.json" % case), "w"))
    print(case, "proved on [%s, %s] with %d intervals, contiguous %s, mu in [%.4f, %.4f], %.0f s" % (
        float(Fr(out["beta_min"])), float(Fr(out["beta_max"])), len(rec), ok, out["mu_min"], out["mu_max"], out["time"]), flush=True)
    return ok and Fr(out["beta_min"]) == BMIN and Fr(out["beta_max"]) == BMAX


if __name__ == "__main__":
    if sys.argv[1] == "same":
        same(sys.argv[2:])
    else:
        done = [branch(c) for c in sys.argv[1:]]
        sys.exit(0 if all(done) else 1)
