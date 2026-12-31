"""A zero of F that is not a periodic orbit (Remark 5.5).

For Chua's circuit in the spiral regime and the itinerary (R3, R2) the map F has, besides the orbit with the word 1, a
zero whose first arc leaves the region R3 and comes back.  The existence of the zero is proved by Theorem 4.1, and
Lemma 5.1 shows that the arc is outside R3 at some time.   python3 false_chain.py"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); ROOT = os.path.dirname(CODE)
sys.path.insert(0, CODE); sys.path.insert(0, HERE)
import numpy as np
import flint
from flint import arb
from scipy.linalg import expm
from pws.systems import chua_spiral
from pws.orbits import build_problem
from pws.proof import prove_existence
from pws.certify import certify_itinerary, cheb_derivative, second_derivative_bound, arc_box
from orbit_list import SPIRAL_SCALE

S = chua_spiral(scale=SPIRAL_SCALE); d = np.array([float(x) for x in S.scale]); plane = S.planes()[-1]


def aug(reg):
    f = S.fields[reg]; A = np.zeros((4, 4))
    A[:3, :3] = [[float(f.B[i][l]) for l in range(3)] for i in range(3)]; A[:3, 3] = [float(x) for x in f.b]
    return A


A3, A2 = aug(3), aug(2)
t1, t2 = 9.390709, 3.533596; q = np.array([1.0, 0.24530 / d[1], -1.73118 / d[2], 1.0])
for _ in range(30):                                   # Newton's method for the closed chain
    E3, E2 = expm(A3 * t1), expm(A2 * t2); z = E3 @ q; w = E2 @ z; f3, f2 = A3 @ z, A2 @ w; M = E2 @ E3
    J = np.array([[f3[0], 0, E3[0, 1], E3[0, 2]]] + [[(E2 @ f3)[k], f2[k], M[k, 1] - (k == 1), M[k, 2] - (k == 2)] for k in (0, 1, 2)])
    dx = np.linalg.solve(J, -np.array([z[0] - 1, w[0] - 1, w[1] - q[1], w[2] - q[2]]))
    t1 += dx[0]; t2 += dx[1]; q[1] += dx[2]; q[2] += dx[3]
z = expm(A3 * t1) @ q
planes = [p for p in S.planes() if float(p[1]) == 1.0]; plane = planes[0]
dense = lambda A, p: (lambda t: np.array([(expm(A * s) @ p)[:3] for s in np.atleast_1d(t)]).T)
segs = [dict(region=3, plane=plane, t0=0.0, t1=t1, dense=dense(A3, q), u_in=q[:3]), dict(region=2, plane=plane, t0=0.0, t1=t2, dense=dense(A2, z), u_in=z[:3])]
for m in (24, 32, 48):
    prob, x0 = build_problem(S, segs, m, S_list=[1, 1]); xb = prob.newton(x0); res = prove_existence(prob, xb, verbose=False)
    if res["success"] and res["r_min"] < 1e-12:
        break
assert res["success"]; xb = res["xbar"]; r = res["r_min"]
it = certify_itinerary(prob, xb, r); assert not it["ok"]
flint.ctx.prec = 100; th, lam, a = prob.unpack([arb(float(v)) for v in xb]); n = 64; low = None
da = [cheb_derivative(a[0][i]) for i in range(3)]; V2 = [second_derivative_bound(a[0][i]) for i in range(3)]
for s in range(n):
    b = arc_box(a[0], da, V2, s, n, arb(float(r)))[0]
    if bool(b < 1) and (low is None or float(b.upper()) < low):
        low = float(b.upper())
assert low is not None and low < 1
out = dict(m=prob.m, N=prob.N, r_min=r, tau=[2 * float(xb[prob.ilam(j)]) for j in range(2)], point=[1.0, float(q[1] * d[1]), float(q[2] * d[2])], u1_below=low, reason=it.get("reason"))
json.dump(out, open(os.path.join(ROOT, "verified_extra", "false_chain.json"), "w"), indent=1); print(out)
