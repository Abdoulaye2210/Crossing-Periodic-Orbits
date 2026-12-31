"""Numerical estimates used in Section 8 and in the appendix on periodic orbit averages (not part of the proofs):
largest Lyapunov exponent of the attractors of Chua's circuit with an error bar, mean return time to {u_1 = 1}, and, for
the spiral regime, the sums over the periodic points of the return map with the weights 1/|Lambda|.
The trajectories use the exact flow in each region (code/sim).   python3 exponents.py"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); ROOT = os.path.dirname(CODE)
sys.path.insert(0, os.path.join(CODE, "sim"))
import numpy as np
from plsim import PLSim, mean_err
from cycleexp import expansion


def dimless(alpha=9.0, beta=100 / 7, m0=-8 / 7, m1=-5 / 7):
    A0 = np.array([[-alpha * (1 + m1), alpha, 0], [1, -1, 1], [0, -beta, 0.]]); W = np.zeros((3, 3)); W[0, 0] = -alpha * (m0 - m1)
    return PLSim(A0, W, np.zeros(3))


def circuit(C1=1.0, C2=7.65, C3=0.06913, R=0.33065, R0=0.00036, Ga=-3.4429, Gb=-2.1849):
    A0 = np.array([[(-1 / R - Gb) / C1, 1 / R / C1, 0], [1 / R / C2, -1 / R / C2, 1 / C2], [0, -1 / C3, -R0 / C3]])
    W = np.zeros((3, 3)); W[0, 0] = -(Ga - Gb) / C1
    return PLSim(A0, W, np.zeros(3))


if __name__ == "__main__":
    out = {}
    for name, S, z0, nb, tb in (("spiral", circuit(), [1.3, 0.2, -0.5], 40, 25000.0), ("dscroll", dimless(), [0.1, 0.2, -0.1], 40, 25000.0)):
        for sgn in (1, -1):
            L, Iz, I2, R, z = S.lyap(sgn * np.array(z0), 3, ttrans=5000.0, nb=nb, tb=tb, hmax=0.05)
            if R.mean() > 0:
                break
        m, e = mean_err(L); r, re = mean_err(R)
        out[name] = dict(lyap=m.tolist(), err=e.tolist(), rate=r, rate_err=re, Tbar=1 / r, time=nb * tb, batches=nb)
        print(name, "lambda", m, "+/-", e, "mean return time", 1 / r)
    # periodic orbit sums for the spiral regime
    O = []
    for f in sorted(os.listdir(os.path.join(ROOT, "results"))):
        if f.startswith("S") and f.endswith(".json"):
            d = json.load(open(os.path.join(ROOT, "results", f)))
            O.append((d["name"], len(d["segs"]) // 2, d["period"], d["mu1"][0] if isinstance(d["mu1"], list) else d["mu1"]))
    K = 12; rows = []
    for k in range(1, K + 1):
        N = G = a = b = eq = 0.0
        for nm, d, T, mu in O:
            if d <= K and k % d == 0:
                q = k // d; w = abs(mu) ** (-q)
                N += d; G += d * w; a += d * w * q * np.log(abs(mu)); b += d * w * q * T; eq += d * q * np.log(abs(mu)) / k
        rows.append(dict(k=k, orbits=sum(1 for o in O if o[1] == k), N=int(N), Gamma=G, lam=a / b if b else None, equal=eq / N if N else None))
        print(rows[-1])
    out["spiral_sums"] = rows
    o = [z for z in O if z[1] <= K]; mu = np.abs([z[3] for z in o])
    E = expansion([z[1] for z in o], mu, [z[2] for z in o], np.log(mu), K)
    out["spiral_cycle_expansion"] = dict(length=K, zeta=float(E["value"][K]), lam=float(E["A"][K, 0] / E["T"][K]), Tbar=float(E["T"][K] / E["n"][K]))
    print(out["spiral_cycle_expansion"])
    json.dump(out, open(os.path.join(ROOT, "verified_extra", "exponents.json"), "w"), indent=1)
