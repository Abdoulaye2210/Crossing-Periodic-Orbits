"""When do two certificates prove the same orbit (Lemma 8.3)?  Everything here is exact rational arithmetic.

Certificate A has one Chebyshev series per segment, certificate B cuts segment j into S_j pieces of equal length and may use
other scaled variables, v_B = ratio * v_A componentwise.  Let x~ be the true zero of A, |x~ - xbar_A| <= r_A.  The same arcs,
cut and rescaled, are a zero R x~ of the map F of B.  If | R xbar_A - xbar_B | + | R (x~ - xbar_A) | < r_max of B, then R x~ is
the zero of B, because that zero is unique in the ball of radius r_max.

Bound of | R (x~ - xbar_A) |:  let nu = 2 and | a |_nu <= r.  The function f with coefficients a is bounded by r on the ellipse
|z - 1| + |z + 1| < 5/2.  For t = (s + e)/S, a part of [-1, 1] of relative length 1/S <= 1/2, the triangle inequality shows that
this ellipse contains the image of |s - 1| + |s + 1| < 3, whose parameter is rho = (3 + sqrt 5)/2.  Hence the coefficients of
s -> f(t) are at most r rho^(-k), and their norm is at most r (1 + 2 sum (2/rho)^k) = (3 + 2 sqrt 5) r < 7.5 r."""
from fractions import Fraction as Fr

HALF = Fr(15, 2)                                              # an upper bound of 3 + 2 sqrt 5


def restrict(a, S, l):
    """a: rational coefficients of f(t) = a_0 + 2 sum a_k T_k(t); returns those of s -> f((s + 2l + 1 - S)/S), the l-th of S equal parts"""
    if S == 1:
        return list(a)
    m, e = len(a), 2 * l + 1 - S; out = [Fr(0)] * m
    prev, cur = None, [Fr(1)] + [Fr(0)] * m                   # T_0(t) and T_k(t) in the basis T_0(s), T_1(s), ...
    for k in range(m):
        c = a[0] if k == 0 else 2 * a[k]
        for j in range(k + 1):
            out[j] += c * cur[j]
        mul = [Fr(0)] * (m + 2)                               # t * cur, t = (s + e)/S
        for j in range(k + 1):
            v = cur[j] / S; mul[j] += e * v
            if j == 0:
                mul[1] += v
            else:
                mul[j + 1] += v / 2; mul[j - 1] += v / 2
        new = mul[:m + 1] if k == 0 else [2 * mul[j] - prev[j] for j in range(m + 1)]
        prev, cur = cur, new
    return [out[0]] + [v / 2 for v in out[1:]]


def norm(a):
    return abs(a[0]) + sum(2 ** (k + 1) * abs(a[k]) for k in range(1, len(a)))


def same_orbit(xA, mA, r_A, centre_B, mB, r_max_B, planes, S, n, ratio):
    """xA, centre_B: vectors (theta, lambda, a) of Fractions; planes[j]: index kappa_j of the normal coordinate at the start of
    segment j; S[j]: number of pieces of segment j in B.  Returns (distance, bound of |R (x~ - xbar_A)|, True or False)."""
    M = len(S); base = M * n
    free = [[i for i in range(n) if i != planes[j]] for j in range(M)]
    assert len(xA) == base + M * n * mA and len(centre_B) == base + sum(S) * n * mB
    d = Fr(0)
    for j in range(M):
        for t, i in enumerate(free[j]):
            d = max(d, abs(ratio[i] * xA[j * (n - 1) + t] - centre_B[j * (n - 1) + t]))
        d = max(d, abs(xA[M * (n - 1) + j] / S[j] - centre_B[M * (n - 1) + j]))
    p = 0; m = max(mA, mB)
    for j in range(M):
        for l in range(S[j]):
            for i in range(n):
                q = base + (j * n + i) * mA; u = [ratio[i] * v for v in restrict(xA[q: q + mA], S[j], l)] + [Fr(0)] * (m - mA)
                q = base + (p * n + i) * mB; w = list(centre_B[q: q + mB]) + [Fr(0)] * (m - mB)
                d = max(d, norm([a - b for a, b in zip(u, w)]))
            p += 1
    r = Fr(r_A) * max(Fr(1), max(ratio) * (HALF if max(S) > 1 else 1))
    return d, r, bool(d + r < Fr(r_max_B))
