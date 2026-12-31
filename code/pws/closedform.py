"""Second, independent proof for periodic orbits of continuous piecewise-linear systems in R^3 whose switching
planes are {u_1 = s}: the flow is known in closed form in each region, and the orbit is a zero of a shooting map in
the M durations and the two free coordinates of the first switching point.  All computations are done in ball
arithmetic (Arb) with the exponentials of the augmented matrices [[B, b], [0, 0]].  Nothing is taken from the
Chebyshev proof except approximate starting values and the itinerary."""
import numpy as np
import flint
from flint import arb, arb_mat, fmpq
from fractions import Fraction as Fr


def q2arb(fr):
    fr = Fr(fr)
    return arb(fmpq(fr.numerator, fr.denominator))


def ub(x):
    return float(np.nextafter(float(x.abs_upper()), np.inf))


class ClosedForm:
    def __init__(self, system, regions, planes, prec=128):
        """system: affine fields in the original variables; regions[j]: region of arc j; planes[j]: value s of
        u_1 at the start of arc j (arc j ends on the plane planes[j+1], cyclically)"""
        self.S, self.reg, self.pl, self.M, self.prec = system, list(regions), [Fr(s) for s in planes], len(regions), prec
        self.n = n = system.n
        flint.ctx.prec = prec
        self.A = {}
        for r, f in system.fields_orig.items():
            assert f.is_affine()
            A = arb_mat(n + 1, n + 1)
            for i in range(n):
                for l in range(n):
                    A[i, l] = q2arb(f.B[i][l])
                A[i, n] = q2arb(f.b[i])
            self.A[r] = A

    def evaluate(self, x, jac=True):
        n, M = self.n, self.M
        tau, theta = x[:M], x[M:]
        z = arb_mat(n + 1, 1, [q2arb(self.pl[0])] + list(theta) + [arb(1)])
        pts = [z]; F = []; rows = []
        V = arb_mat(n, M + n - 1)
        for c in range(n - 1):
            V[c + 1, M + c] = arb(1)
        for j in range(M):
            A = self.A[self.reg[j]]
            E = (A * tau[j]).exp()
            z = E * z; z[n, 0] = arb(1); pts.append(z)
            F.append(z[0, 0] - q2arb(self.pl[(j + 1) % M]))
            if jac:
                V = arb_mat(n, n, [E[a, b] for a in range(n) for b in range(n)]) * V
                f = A * z
                for a in range(n):
                    V[a, j] = V[a, j] + f[a, 0]
                rows.append([V[0, c] for c in range(M + n - 1)])
        for c in range(1, n):
            F.append(z[c, 0] - pts[0][c, 0])
            if jac:
                rows.append([V[c, q] - (1 if q == M + c - 1 else 0) for q in range(M + n - 1)])
        return F, (arb_mat(M + n - 1, M + n - 1, [v for r in rows for v in r]) if jac else None), pts

    def refine(self, x, steps=8):
        flint.ctx.prec = self.prec
        x = [arb(float(v)) for v in x]
        for _ in range(steps):
            F, DF, _ = self.evaluate(x)
            dx = DF.solve(arb_mat(len(F), 1, F))
            x = [arb((x[i] - dx[i, 0]).mid()) for i in range(len(x))]
            if max(ub(v) for v in F) < 2.0 ** (-self.prec + 30):
                break
        return x

    def prove(self, x):
        d = len(x)
        F, DF, _ = self.evaluate(x)
        Ai = arb_mat(d, d, [arb(DF[i, j].mid()) for i in range(d) for j in range(d)]).inv()
        A = arb_mat(d, d, [arb(Ai[i, j].mid()) for i in range(d) for j in range(d)])
        AF = A * arb_mat(d, 1, F); Y = max(ub(AF[i, 0]) for i in range(d))
        for fac in (1e3, 1e6, 1e9):
            r = max(Y * fac, 2.0 ** (-self.prec + 40))
            _, D, _ = self.evaluate([v + arb(0, r) for v in x])
            B = A * D
            Z = max(ub(sum((abs(B[i, j] - (1 if i == j else 0)) for j in range(d)), arb(0))) for i in range(d))
            if Z < 1 and bool(arb(Y) + arb(Z) * arb(r) < arb(r)):
                return dict(success=True, Y=Y, Z=Z, r=r)
        return dict(success=False, Y=Y, Z=Z)

    def certify(self, x, r, L0=8, depth=12):
        """every arc stays in its region and crosses transversally (boxes from a rough enclosure of the flow)"""
        n, M = self.n, self.M
        xb = [v + arb(0, r) for v in x]
        if any(not bool(t > 0) for t in xb[:M]):
            return False, 0
        _, _, pts = self.evaluate(xb, jac=False)
        used = 0
        for j in range(M):
            A = self.A[self.reg[j]]; s_in = self.pl[j]; s_out = self.pl[(j + 1) % M]
            ineqs = [(sg, s) for (k, sg, s) in self.S.regions_orig[self.reg[j]]]
            nxt = [(sg, s) for (k, sg, s) in self.S.regions_orig[self.reg[(j + 1) % M]]]
            here = [sg for sg, s in ineqs if s == s_out]; there = [sg for sg, s in nxt if s == s_out]
            if len(here) != 1 or len(there) != 1 or here[0] != -there[0]:
                return False, 0
            L = L0; done = False
            while not done and L <= L0 * 2 ** depth:
                h = xb[j] / L; hu = arb(ub(h)) / 2 + arb(0, ub(h)) / 2
                Eh = (A * h).exp(); z = pts[j]; bx = []
                for c in range(L):
                    b = self._box(A, z, hu)
                    if b is None: break
                    bx.append(b); z = Eh * z; z[n, 0] = arb(1)
                ok = len(bx) == L
                if ok:
                    v = [sum((A[0, l] * b[l] for l in range(n)), A[0, n]) for b in bx]
                    for sg, s in ineqs:
                        pos = [bool(sg * (b[0] - q2arb(s)) > 0) for b in bx]
                        a, e = 0, L
                        if s == s_in:
                            while a < L and not pos[a] and bool(sg * v[a] > 0): a += 1
                            ok = ok and bool(sg * v[0] > 0)
                        if s == s_out:
                            while e > a and not pos[e - 1] and bool(sg * v[e - 1] < 0): e -= 1
                            ok = ok and bool(sg * v[L - 1] < 0)
                        ok = ok and all(pos[a:e])
                done = ok
                if not done: L *= 2
            if not done:
                return False, used
            used = max(used, L)
        P = [[pts[j][c, 0] for c in range(n)] for j in range(M)]
        distinct = all(any(bool(abs(P[i][c] - P[j][c]) > 0) for c in range(n)) for i in range(M) for j in range(i + 1, M))
        return distinct, used

    def _box(self, A, z, hu):
        n = self.n
        f = A * z
        rho = [1.5 * ub(f[a, 0] * hu) + 1e-30 for a in range(n)]
        for _ in range(12):
            B = arb_mat(n + 1, 1, [z[a, 0] + arb(0, rho[a]) for a in range(n)] + [arb(1)])
            fB = A * B; need = [ub(fB[a, 0] * hu) for a in range(n)]
            if all(need[a] < rho[a] for a in range(n)):
                return [z[a, 0] + arb(0, need[a]) for a in range(n)]
            rho = [max(rho[a], 1.2 * need[a]) + 1e-30 for a in range(n)]
        return None

    def multipliers(self, x, r):
        """period, and the roots of mu^2 - (tr M - 1) mu + det M"""
        n, M = self.n, self.M
        xb = [v + arb(0, r) for v in x]
        P = None; T = arb(0); D = arb(0)
        for j in range(M):
            A = self.A[self.reg[j]]
            E = (arb_mat(n, n, [A[a, b] for a in range(n) for b in range(n)]) * xb[j]).exp()
            P = E if P is None else E * P
            T += xb[j]; D += xb[j] * sum((A[a, a] for a in range(n)), arb(0))
        t = sum((P[a, a] for a in range(n)), arb(0)) - 1; D = D.exp()
        q = (t * t - 4 * D)
        if not bool(q > 0):
            return T, None, None
        s = q.sqrt(); mu1 = (t + s) / 2 if bool(t > 0) else (t - s) / 2
        return T, mu1, D / mu1
