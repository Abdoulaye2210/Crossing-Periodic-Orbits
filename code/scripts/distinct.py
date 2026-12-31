"""The finite comparisons used in the proofs of Theorems 1.1 to 1.4, in rational arithmetic, from the enclosures in verified/
and verified_extra/ (written by verify.py, sliding.py, symmetry.py and continuation.py).

Theorem 1.1  the order of the switching points that gives the nesting, and the stability types.
Theorem 1.2  the same inequalities for the ranges over [0.79, 0.84], and the bounds of the multipliers.
Theorem 1.3  two orbits of the same circuit have itineraries that are not cyclic permutations of each other, or disjoint
             enclosures of the period; the same for an orbit and the mirror image of another one; two real multipliers with
             |mu_2| < 1 < |mu_1|; exactly D0 and D5 are symmetric.
Theorem 1.4  the twelve words and their images under L <-> R are all the primitive cyclic words of length two to six;
             z > 0 at every switching point; 0 < mu_2 < 1 < mu_1; the orbits of LR, LLRR and LLLRRR are symmetric.
Usage: python3 distinct.py      the exit code is 0 if and only if everything holds"""
import os, json
from fractions import Fraction as Fr
from itertools import product
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def J(*p):
    return json.load(open(os.path.join(ROOT, *p)))


def iv(pair):
    """[c - e, c + e] with rational end points"""
    c, e = Fr(float(pair[0])), Fr(float(pair[1]))
    return c - e, c + e


def apart(u, v):
    return u[1] < v[0] or v[1] < u[0]


def turns(w):
    return {w[i:] + w[:i] for i in range(len(w))}


def main():
    names = [f[:-5] for f in sorted(os.listdir(os.path.join(ROOT, "results"))) if f.endswith(".json")]
    ver = {n: J("verified", n + ".json") for n in names if n != "G0"}
    assert all(v["success"] and v["itinerary_ok"] and v["minimal_period"] for v in ver.values())
    sym = J("verified_extra", "symmetry.json")

    # ---- Theorem 1.1:  verified points are listed as q_1 = (theta^+, 1), q_2 = (theta^-, 1)
    th = {}
    for k in (1, 2, 3):
        p = ver["F%d" % k]["switching_points"]; th[k] = (iv(p[1][0]), iv(p[0][0]))
    g = J("verified_extra", "G0.json"); th[0] = (iv(g["q1"]), iv(g["landing"])); fold = Fr(83061, 100000) + Fr(5, 100000)
    less = lambda *u: all(a[1] < b[0] for a, b in zip(u, u[1:]))
    assert less(th[3][0], th[2][0], th[1][0], th[1][1], th[2][1], th[3][1]) and less(th[1][0], th[0][0], th[1][1])
    assert -1 < th[0][1][0] and th[0][1][1] < fold < 1
    mu = {k: iv(ver["F%d" % k]["multiplier"]) for k in (1, 2, 3)}
    assert mu[1][0] > 1 and 0 < mu[2][0] and mu[2][1] < 1 and mu[3][0] > 1
    print("Theorem 1.1: order of the switching points and stability types verified")

    # ---- Theorem 1.2:  ranges over the whole parameter interval
    B = {k: J("verified_extra", "branch_G%d.json" % k) for k in range(4)}
    for b in B.values():
        s = sorted(b["steps"], key=lambda z: Fr(z["lo"]))
        assert Fr(s[0]["lo"]) == Fr(79, 100) and Fr(s[-1]["hi"]) == Fr(84, 100) and all(Fr(u["hi"]) == Fr(v["lo"]) for u, v in zip(s, s[1:]))
    assert all(o["same"] for o in J("verified_extra", "same_orbits.json").values())
    rng = lambda b, i: (min(Fr(z["q"][i][0]) for z in b["steps"]), max(Fr(z["q"][i][1]) for z in b["steps"]))
    tm = {k: rng(b, 1) for k, b in B.items()}; tp = {k: rng(b, 0) for k, b in B.items()}
    assert less(tm[3], tm[2], tm[1], tp[1], tp[2], tp[3]) and less(tm[1], tm[0], tp[1]) and tp[0][0] > -1
    assert all(Fr(z["q"][0][1]) < Fr(z["lo"]) + Fr(5, 100000) for z in B[0]["steps"])
    m = {k: (min(Fr(z["mu"][0]) for z in B[k]["steps"]), max(Fr(z["mu"][1]) for z in B[k]["steps"])) for k in (1, 2, 3)}
    q = lambda s: Fr(s)
    assert q("1.13") < m[1][0] and m[1][1] < q("1.58") and q("0.81") < m[2][0] and m[2][1] < q("0.91") and q("1.20") < m[3][0] and m[3][1] < q("1.37")
    print("Theorem 1.2: %d intervals, order of the switching points and bounds of the multipliers verified" % sum(len(b["steps"]) for b in B.values()))

    # ---- Theorem 1.3
    swap = str.maketrans("13", "31")
    for fam in ("S", "D"):
        O = [n for n in names if n[0] == fam]; it = {n: "".join(str(s["region"]) for s in J("results", n + ".json")["segs"]) for n in O}
        T = {n: iv((ver[n]["period"], ver[n]["period_rad"])) for n in O}; same = mirror = 0
        for a in O:
            m1, m2 = iv(ver[a]["mu1"]), iv(ver[a]["mu2"])
            assert (m1[0] > 1 or m1[1] < -1) and -1 < m2[0] and m2[1] < 1
            for b in O:
                if a < b and it[a] in turns(it[b]):
                    same += 1; assert apart(T[a], T[b]), (a, b)
                if a != b and it[a].translate(swap) in turns(it[b]):
                    mirror += 1; assert apart(T[a], T[b]), (a, b)
        inv = [n for n in O if sym[n]["status"] == "symmetric"]; assert inv == ([] if fam == "S" else ["D0", "D5"])
        assert all(sym[n]["status"].startswith("not symmetric") for n in O if n not in inv)
        cand = [n for n in O if sym[n]["status"] == "not symmetric (switching points)"]
        print("Theorem 1.3 (%s): %d orbits; %d pairs with the same cyclic itinerary and %d ordered pairs with mirror itineraries have disjoint periods; invariant %s; itinerary allows the symmetry but the points do not: %s" % (fam, len(O), same, mirror, inv, cand))

    # ---- Theorem 1.4
    O = [n for n in names if n[0] in "LR"]; ex = str.maketrans("LR", "RL"); words = set()
    for n in O:
        v = ver[n]; assert v["word"] == n == min(turns(n)); words |= {n, min(turns(n.translate(ex)))}
        m1, m2 = iv(v["mu1"]), iv(v["mu2"]); assert m1[0] > 1 and 0 < m2[0] and m2[1] < 1
        for p in v["switching_points"]:                      # third coordinate: z - 27
            assert iv(p[2])[0] + 27 > 0 and Fr(p[0][0]) == 0
    prim = {min(turns("".join(w))) for k in range(2, 7) for w in product("LR", repeat=k) if len(turns("".join(w))) == k}
    assert words == prim and [n for n in O if sym[n]["status"] == "symmetric"] == sorted(["LR", "LLRR", "LLLRRR"])
    assert all(sym[n]["status"].startswith("not symmetric") for n in O if n not in ("LR", "LLRR", "LLLRRR"))
    print("Theorem 1.4: %d orbits, %d words, z > 0 at all switching points" % (len(O), len(prim)))


if __name__ == "__main__":
    main()
