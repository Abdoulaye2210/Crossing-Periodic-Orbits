"""Fast non-rigorous flow of a continuous piecewise-linear system with switching planes u_1 = +-1
(used only to locate candidate periodic orbits)."""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq


class PWLFlow:
    def __init__(self, system, h=0.01):
        """works in the ORIGINAL coordinates of `system` (three regions 1,2,3 separated by u_1 = -1 and u_1 = 1)"""
        self.n = system.n
        self.h = h
        self.B, self.b, self.aug, self.E = {}, {}, {}, {}
        for r, f in system.fields_orig.items():
            B = np.array([[float(x) for x in row] for row in f.B]); b = np.array([float(x) for x in f.b])
            A = np.zeros((self.n + 1, self.n + 1)); A[:self.n, :self.n] = B; A[:self.n, self.n] = b
            self.B[r], self.b[r], self.aug[r] = B, b, A
            self.E[r] = expm(A * h)

    @staticmethod
    def region(x):
        return 1 if x < -1 else (3 if x > 1 else 2)

    def step(self, r, u, t):
        v = expm(self.aug[r] * t) @ np.append(u, 1.0)
        return v[:self.n]

    def next_event(self, u, r, tmax=1e4):
        """from u in (the closure of) region r, flow until u_1 hits a boundary plane of r.
        Returns (time, point, plane value, new region)"""
        E = self.E[r]
        v = np.append(u, 1.0)
        lo = -1.0 if r == 2 else (1.0 if r == 3 else -np.inf)
        hi = 1.0 if r == 2 else (-1.0 if r == 1 else np.inf)
        t = 0.0
        # first small step to leave the plane
        first = True
        while t < tmax:
            w = E @ v
            x = w[0]
            out_hi = (r in (1, 2)) and x > hi
            out_lo = (r in (2, 3)) and x < lo
            if (out_hi or out_lo) and not (first and False):
                plane = hi if out_hi else lo
                fun = lambda s: (expm(self.aug[r] * s) @ v)[0] - plane
                a = 0.0
                if abs(v[0] - plane) < 1e-13:      # started on this plane: skip the starting root
                    a = 1e-9
                    if fun(a) * fun(self.h) > 0:
                        v = w; t += self.h; first = False
                        continue
                s = brentq(fun, a, self.h, xtol=1e-15, rtol=1e-15)
                w = expm(self.aug[r] * s) @ v
                p = w[:self.n].copy(); p[0] = plane
                newr = (3 if plane == 1.0 else 1) if r == 2 else 2
                return t + s, p, plane, newr
            v = w; t += self.h; first = False
        raise RuntimeError("no event")

    def returns(self, u0, r0, nret, transient=0):
        """successive upward crossings of u_1 = 1 (entries into region 3): arrays of points and times"""
        u, r, t = np.array(u0, float), r0, 0.0
        pts, times = [], []
        while len(pts) < nret + transient:
            dt, u, plane, r = self.next_event(u, r)
            t += dt
            if plane == 1.0 and r == 3:
                pts.append(u.copy()); times.append(t)
        return np.array(pts[transient:]), np.array(times[transient:])

    def pmap(self, y, k):
        """k-th return map on {u_1 = 1, entering region 3}; y = (u_2, u_3).  Returns (y', T, itinerary, durations)"""
        u = np.array([1.0, y[0], y[1]]); r = 3; T = 0.0
        itin, durs = [], []
        cnt = 0
        while cnt < k:
            dt, u, plane, rn = self.next_event(u, r)
            itin.append(r); durs.append(dt)
            T += dt; r = rn
            if plane == 1.0 and r == 3:
                cnt += 1
        return u[1:], T, itin, durs

    def monodromy(self, itin, durs):
        M = np.eye(self.n)
        for r, d in zip(itin, durs):
            M = expm(self.B[r] * d) @ M
        return M
