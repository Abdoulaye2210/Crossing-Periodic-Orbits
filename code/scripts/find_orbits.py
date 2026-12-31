"""Locate candidate crossing periodic orbits of the two Chua systems (non-rigorous)."""
import sys, json, time
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__))))
import numpy as np
from scipy.optimize import fsolve
from pws.systems import chua_spiral, chua_double_scroll
from pws.pwlflow import PWLFlow

def search(system, u0, kmax, nret, tol_close, max_per_k, seed=0):
    fl = PWLFlow(system)
    pts, times = fl.returns(u0, PWLFlow.region(u0[0]) if abs(u0[0]) != 1 else 3, nret, transient=200)
    Y = pts[:, 1:]
    found = []
    for k in range(1, kmax + 1):
        d = np.linalg.norm(Y[k:] - Y[:-k], axis=1)
        order = np.argsort(d)
        nk = 0
        tried = 0
        for i in order:
            if d[i] > tol_close or nk >= max_per_k or tried > 60:
                break
            tried += 1
            try:
                sol, info, ier, msg = fsolve(lambda y: fl.pmap(y, k)[0] - y, Y[i], xtol=1e-13, full_output=True)
                yy, T, itin, durs = fl.pmap(sol, k)
            except Exception:
                continue
            if ier != 1 or np.linalg.norm(yy - sol) > 1e-9:
                continue
            # primitive period k ?
            prim = True
            for q in range(1, k):
                if k % q == 0 and np.linalg.norm(fl.pmap(sol, q)[0] - sol) < 1e-6:
                    prim = False
            if not prim:
                continue
            # canonical representative: the return point with the smallest u_2
            orb = [sol]
            y = sol
            for q in range(k - 1):
                y = fl.pmap(y, 1)[0]; orb.append(y)
            orb = np.array(orb); j0 = np.argmin(orb[:, 0]); start = orb[j0]
            if any(abs(T - f["T"]) < 1e-7 and np.linalg.norm(start - np.array(f["start"][1:])) < 1e-6 for f in found):
                continue
            yy, T, itin, durs = fl.pmap(start, k)
            mu = np.linalg.eigvals(fl.monodromy(itin, durs))
            mu = mu[np.argsort(-np.abs(mu))]
            found.append(dict(k=k, start=[1.0, float(start[0]), float(start[1])], T=float(T),
                              itinerary="".join(map(str, itin)), mult=[complex(z).real for z in mu]))
            nk += 1
        print("  k=%d: %d orbit(s)" % (k, nk), flush=True)
    return found

if __name__ == "__main__":
    out = {}
    t0 = time.time()
    S = chua_spiral()
    out["chua_spiral"] = search(S, [1.6, 0.05, -4.4], kmax=int(sys.argv[1]), nret=int(sys.argv[2]), tol_close=0.02, max_per_k=int(sys.argv[3]))
    print("spiral done %.0fs" % (time.time() - t0), flush=True)
    S = chua_double_scroll()
    out["chua_double_scroll"] = search(S, [0.1, 0.0, 0.0], kmax=int(sys.argv[4]), nret=int(sys.argv[2]), tol_close=0.02, max_per_k=int(sys.argv[3]))
    print("double scroll done %.0fs" % (time.time() - t0), flush=True)
    json.dump(out, open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__)))), 'data', 'candidates.json'), 'w'), indent=1)
    for name, lst in out.items():
        print(name)
        for f in lst:
            print("  k=%d T=%.8f itin=%s  mult=%s" % (f["k"], f["T"], f["itinerary"], np.array2string(np.array(f["mult"]), precision=4)))
