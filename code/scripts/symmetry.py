"""Symmetry of the periodic orbits of Chua's circuit (u -> -u) and of the Lorenz system with a relay
((x,y,z) -> (-x,-y,z)): Lemma 8.4.

A linear map J = diag(+-1) with J R_s = R_{s'} and g^{s'}(J u) = J g^s(u) sends orbits to orbits.  An orbit equal to its
image satisfies J q_j = q_{j+t} for a shift t of the segments that maps the regions, the planes and the numbers of
pieces to those of the image.
  1. no such shift for the regions                                -> the orbit is not symmetric
  2. for every such shift some pair of enclosures is disjoint      -> the orbit is not symmetric
  3. for some shift |J_t xbar - xbar| + r_min < r_max (exact)       -> the orbit is symmetric (uniqueness)
Usage: python3 symmetry.py      results in verified_extra/symmetry.json"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); ROOT = os.path.dirname(CODE)
sys.path.insert(0, CODE); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
from run_all import SYS
from orbit_list import ORBITS

J = {"chua_spiral": (-1, -1, -1), "chua_double_scroll": (-1, -1, -1), "lorenz_relay": (-1, -1, 1)}
SWAP = {"chua_spiral": {1: 3, 2: 2, 3: 1}, "chua_double_scroll": {1: 3, 2: 2, 3: 1}, "lorenz_relay": {1: 2, 2: 1}}


def equivariant(system, jj, swap):
    """exact check of g^{swap(s)}(J u) = J g^s(u) and of J R_s = R_{swap(s)}"""
    for s, f in system.fields.items():
        g = system.fields[swap[s]]; n = f.n
        if any(g.b[i] != jj[i] * f.b[i] for i in range(n)):
            return False
        if any(g.B[i][l] * jj[l] != jj[i] * f.B[i][l] for i in range(n) for l in range(n)):
            return False
        qf = {}; qg = {}
        for (q, h) in ((qf, f), (qg, g)):
            for key, v in h.Q.items():
                i, l, l2 = key
                q[key] = Fr(v)
        if any(qg.get(k, 0) * jj[k[1]] * jj[k[2]] != jj[k[0]] * qf.get(k, 0) for k in set(qf) | set(qg)):
            return False
        image = sorted((k, jj[k] * sg, jj[k] * Fr(v)) for (k, sg, v) in system.regions[s])
        if image != sorted((k, sg, Fr(v)) for (k, sg, v) in system.regions[swap[s]]):
            return False
    return True


def main():
    out = {}
    for sysname in J:
        S = SYS[sysname](); jj, sw = J[sysname], SWAP[sysname]
        assert equivariant(S, jj, sw), sysname
        for (name, sn, *_r) in ORBITS:
            if sn != sysname:
                continue
            d = json.load(open(os.path.join(ROOT, "results", name + ".json"))); segs = d["segs"]; M, m, n = len(segs), d["m"], 3
            v = json.load(open(os.path.join(ROOT, "verified", name + ".json")))
            r, R = Fr(float(v["r_min"])), Fr(float(v["r_max"]))
            x = [Fr(float.fromhex(h)) for h in d["xbar_hex"]]
            plane = [(s["plane"][0], Fr(s["plane"][1])) for s in segs]; first = [sum(s["S"] for s in segs[:j]) for j in range(M)]
            shifts = [t for t in range(M) if all(segs[(j + t) % M]["region"] == sw[segs[j]["region"]] and
                      plane[(j + t) % M] == (plane[j][0], jj[plane[j][0]] * plane[j][1]) for j in range(M))]
            free = lambda j: [i for i in range(n) if i != plane[j][0]]
            base = M * n; status = "not symmetric (itinerary)"; info = {}
            if shifts:
                status = "not symmetric (switching points)"
                for t in shifts:
                    gap = max(abs(jj[i] * x[j * (n - 1) + q] - x[((j + t) % M) * (n - 1) + q]) for j in range(M) for q, i in enumerate(free(j)))
                    if gap > 2 * r:
                        info[t] = float(gap); continue
                    assert all(segs[(j + t) % M]["S"] == segs[j]["S"] for j in range(M))
                    dist = max([gap] + [abs(x[M * (n - 1) + j] - x[M * (n - 1) + (j + t) % M]) for j in range(M)])
                    for j in range(M):
                        jt = (j + t) % M
                        for s in range(segs[j]["S"]):
                            for i in range(n):
                                a = base + ((first[j] + s) * n + i) * m; b = base + ((first[jt] + s) * n + i) * m
                                dist = max(dist, sum((1 if k == 0 else Fr(2) ** (k + 1)) * abs(jj[i] * x[a + k] - x[b + k]) for k in range(m)))
                    if dist + r < R:
                        status = "symmetric"; info = dict(shift=t, distance=float(dist))
                    else:
                        status = "undecided"
                    break
            out[name] = dict(status=status, info=info); print("%-20s %s %s" % (name, status, info if status == "symmetric" else ("smallest gap %.2e" % min(info.values()) if info else "")), flush=True)
    json.dump(out, open(os.path.join(ROOT, "verified_extra", "symmetry.json"), "w"), indent=1)
    print({s: sum(1 for v in out.values() if v["status"] == s) for s in set(v["status"] for v in out.values())})


if __name__ == "__main__":
    main()
