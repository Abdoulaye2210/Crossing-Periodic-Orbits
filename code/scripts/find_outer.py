"""Saddle cycle on the boundary of the basin of the double scroll (non-rigorous search by bisection)."""
import sys; sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__))))
import numpy as np
from scipy.optimize import fsolve
from pws.systems import chua_double_scroll
from pws.pwlflow import PWLFlow
S = chua_double_scroll(); fl = PWLFlow(S)
def escapes(u0, tmax=120.0, big=60.0):
    u = np.array(u0, float); r = PWLFlow.region(u[0]); t = 0.0
    while t < tmax:
        dt, u, plane, r = fl.next_event(u, r)
        t += dt
        if np.max(np.abs(u)) > big: return True
    return False
a = np.array([0.5, 0.1, 0.0]); b = np.array([8.0, 0.5, 0.0])
print("inner escapes:", escapes(a), " outer escapes:", escapes(b))
for it in range(60):
    c = 0.5*(a+b)
    if escapes(c): b = c
    else: a = c
print("boundary point", a, np.linalg.norm(b-a))
# follow the boundary trajectory and collect its upward crossings of u1 = 1
u = a.copy(); r = PWLFlow.region(u[0]); t = 0.0; ups = []
while t < 40.0:
    dt, u, plane, r = fl.next_event(u, r); t += dt
    if plane == 1.0 and r == 3: ups.append((t, u.copy()))
for t_, p in ups[-6:]: print("  t=%.4f  return point %s" % (t_, p))
y0 = ups[-3][1][1:]
for k in (1, 2):
    try:
        sol, info, ier, msg = fsolve(lambda y: fl.pmap(y, k)[0] - y, y0, xtol=1e-13, full_output=True)
        yy, T, itin, durs = fl.pmap(sol, k)
        mu = np.linalg.eigvals(fl.monodromy(itin, durs)); mu = mu[np.argsort(-np.abs(mu))]
        print("k=%d ier=%d start (1, %.10f, %.10f) closure %.1e T=%.10f itin=%s mult=%s" % (k, ier, sol[0], sol[1], np.linalg.norm(yy-sol), T, "".join(map(str,itin)), mu))
    except Exception as e:
        print("k=%d failed: %s" % (k, e))
