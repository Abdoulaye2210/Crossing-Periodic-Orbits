"""Exact (rational) descriptions of the piecewise-smooth systems.

A vector field of degree <= 2 on R^n is stored as
    g_i(u) = b_i + sum_l B[i][l] u_l + sum_{l<=l'} Q[(i,l,l')] u_l u_l'
with Fraction coefficients.  Regions are intersections of open half-spaces
    sgn * (u_kappa - s) > 0
bounded by coordinate hyperplanes {u_kappa = s}.
"""
from fractions import Fraction as Fr


class BallCoef:
    """coefficient that ranges over the interval [mid - rad, mid + rad] (mid, rad rational); used for a parameter"""
    def __init__(self, mid, rad):
        self.mid, self.rad = Fr(mid), Fr(rad)

    def __mul__(self, c):
        return BallCoef(self.mid * Fr(c), self.rad * abs(Fr(c)))
    __rmul__ = __mul__

    def __truediv__(self, c):
        return self * (1 / Fr(c))

    def __add__(self, o):
        return BallCoef(self.mid + o.mid, self.rad + o.rad) if isinstance(o, BallCoef) else BallCoef(self.mid + Fr(o), self.rad)
    __radd__ = __add__

    def __float__(self):
        return float(self.mid)


def _coef(x):
    return x if isinstance(x, BallCoef) else Fr(x)


class Field:
    def __init__(self, n, b, B, Q=None):
        self.n = n
        self.b = [Fr(x) for x in b]
        self.B = [[_coef(x) for x in row] for row in B]
        self.Q = {}
        for (i, l, lp), v in (Q or {}).items():
            if l > lp:
                l, lp = lp, l
            v = Fr(v)
            if v != 0:
                self.Q[(i, l, lp)] = self.Q.get((i, l, lp), Fr(0)) + v

    def scaled(self, d):
        """Field in the variables uhat = u/d (componentwise)."""
        n = self.n
        b = [self.b[i] / d[i] for i in range(n)]
        B = [[self.B[i][l] * d[l] / d[i] for l in range(n)] for i in range(n)]
        Q = {(i, l, lp): v * d[l] * d[lp] / d[i] for (i, l, lp), v in self.Q.items()}
        return Field(n, b, B, Q)

    def eval_float(self, u):
        n = self.n
        out = [float(self.b[i]) + sum(float(self.B[i][l]) * u[l] for l in range(n)) for i in range(n)]
        for (i, l, lp), v in self.Q.items():
            out[i] += float(v) * u[l] * u[lp]
        return out

    def trace(self):
        return sum(self.B[i][i] for i in range(self.n))

    def is_affine(self):
        return len(self.Q) == 0


class System:
    """fields: {region_id: Field}; regions: {region_id: [(kappa, sgn, s), ...]}"""

    def __init__(self, name, n, fields, regions, scale=None, info=None):
        self.name = name
        self.n = n
        self.scale = [Fr(x) for x in (scale or [1] * n)]
        d = self.scale
        self.fields_orig = fields
        self.regions_orig = regions
        self.fields = {r: f.scaled(d) for r, f in fields.items()}
        self.regions = {r: [(k, sg, Fr(s) / d[k]) for (k, sg, s) in ineqs] for r, ineqs in regions.items()}
        self.info = info or {}

    def region_of(self, u, tol=0.0):
        """region containing the (scaled) point u, or None"""
        for r, ineqs in self.regions.items():
            if all(sg * (u[k] - float(s)) > tol for (k, sg, s) in ineqs):
                return r
        return None

    def planes(self):
        P = set()
        for ineqs in self.regions.values():
            for (k, sg, s) in ineqs:
                P.add((k, s))
        return sorted(P)

    def continuous_across(self, r1, r2, plane):
        """exact check that the two (scaled) fields coincide on the hyperplane u_kappa = s"""
        k, s = plane
        f1, f2 = self.fields[r1], self.fields[r2]
        if f1.Q or f2.Q:
            return False
        n = self.n
        for i in range(n):
            for l in range(n):
                if l != k and f1.B[i][l] != f2.B[i][l]:
                    return False
            if (f1.B[i][k] - f2.B[i][k]) * s + (f1.b[i] - f2.b[i]) != 0:
                return False
        return True


# ----------------------------------------------------------------------------------------------
def filippov_glr(scale=None, beta=Fr(83061, 100000)):
    """Planar Filippov system of Gameiro-Lessard-Ricaud, eq. (48)-(49):
       eps = 5e-5, beta = 0.83061, alpha = 0.1.   R1 = {u2 < 1}, R2 = {u2 > 1}."""
    eps, alpha = Fr(5, 100000), Fr(1, 10)
    g1 = Field(2, [0, 0], [[beta + eps, 1], [-1, beta + eps]])
    g2 = Field(2, [0, 0], [[-1, 1 / alpha], [-alpha, -1]],
               {(0, 0, 0): eps, (1, 0, 0): eps, (1, 1, 1): eps})
    regions = {1: [(1, -1, 1)], 2: [(1, +1, 1)]}
    return System("filippov", 2, {1: g1, 2: g2}, regions, scale,
                  info=dict(eps=eps, beta=beta, alpha=alpha))


def chua_spiral(scale=None):
    """Chua's circuit in the form (55) of Gameiro-Lessard-Ricaud with the parameters used there
       (spiral attractor regime):
       C1 u1' = (u2-u1)/R - g(u1),  C2 u2' = (u1-u2)/R + u3,  C3 u3' = -u2 - R0 u3,
       g(u1) = Gb u1 + (Ga-Gb)(|u1+1|-|u1-1|)/2."""
    C1, C2, C3 = Fr(1), Fr(765, 100), Fr(6913, 100000)
    R, R0 = Fr(33065, 100000), Fr(36, 100000)
    Ga, Gb = Fr(-34429, 10000), Fr(-21849, 10000)

    def mat(G):
        return [[(-1 / R - G) / C1, 1 / (R * C1), 0],
                [1 / (R * C2), -1 / (R * C2), 1 / C2],
                [0, -1 / C3, -R0 / C3]]
    c = (Ga - Gb) / C1        # g = Gb u + (Ga-Gb) for u>1 ;  g = Gb u - (Ga-Gb) for u<-1
    fields = {1: Field(3, [c, 0, 0], mat(Gb)), 2: Field(3, [0, 0, 0], mat(Ga)), 3: Field(3, [-c, 0, 0], mat(Gb))}
    regions = {1: [(0, -1, -1)], 2: [(0, +1, -1), (0, -1, 1)], 3: [(0, +1, 1)]}
    return System("chua_spiral", 3, fields, regions, scale,
                  info=dict(C1=C1, C2=C2, C3=C3, R=R, R0=R0, Ga=Ga, Gb=Gb))


def chua_double_scroll(scale=None):
    """Dimensionless Chua system  u1' = alpha (u2 - u1 - f(u1)), u2' = u1 - u2 + u3, u3' = -beta u2,
       f(u) = m1 u + (m0-m1)(|u+1|-|u-1|)/2, with alpha = 9, beta = 100/7, m0 = -8/7, m1 = -5/7."""
    al, be, m0, m1 = Fr(9), Fr(100, 7), Fr(-8, 7), Fr(-5, 7)

    def mat(mm):
        return [[al * (-1 - mm), al, 0], [1, -1, 1], [0, -be, 0]]
    c = al * (m0 - m1)        # f = m1 u + (m0-m1) for u>1
    fields = {1: Field(3, [c, 0, 0], mat(m1)), 2: Field(3, [0, 0, 0], mat(m0)), 3: Field(3, [-c, 0, 0], mat(m1))}
    regions = {1: [(0, -1, -1)], 2: [(0, +1, -1), (0, -1, 1)], 3: [(0, +1, 1)]}
    return System("chua_double_scroll", 3, fields, regions, scale,
                  info=dict(alpha=al, beta=be, m0=m0, m1=m1))


def lorenz_relay(scale=None):
    """Lorenz system with a relay term in the second equation,
       x' = sigma (y - x),  y' = r x - y - x z + k sgn(x),  z' = x y - b z,
    with sigma = 10, r = 28, b = 8/3, k = 2.  R1 = {x < 0}, R2 = {x > 0}.  The field is discontinuous across
    {x = 0}; its normal component sigma y is the same on both sides, so that every point of the plane with
    y != 0 is a crossing point.  The third variable is shifted: u = (x, y, z - 27), which reduces the norms."""
    sg, rr, bb, kk, z0 = Fr(10), Fr(28), Fr(8, 3), Fr(2), Fr(27)
    B = [[-sg, sg, 0], [rr - z0, -1, 0], [0, 0, -bb]]
    Q = {(1, 0, 2): -1, (2, 0, 1): 1}
    fields = {1: Field(3, [0, -kk, -bb * z0], B, Q), 2: Field(3, [0, kk, -bb * z0], B, Q)}
    regions = {1: [(0, -1, 0)], 2: [(0, +1, 0)]}
    return System("lorenz_relay", 3, fields, regions, scale, info=dict(sigma=sg, r=rr, b=bb, k=kk, shift=(0, 0, z0)))
