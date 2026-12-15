"""Exact test of the ordered-opening transfer against the recurrence of the paper.

Waestlund's triangular recurrence [W26, Eq. (41)], in a normalized form with m >= n: x=1/m, y=1/n,
 beta_i = 1-(k-i) y, theta_i = z/(k beta_i), d=i-j,
 (1-jx-d theta_i) Phi_{i,j} = Phi_{i-1,j} + (1-jx) Phi_{i-1,j-1} + (d+1)(1-jx) theta_i Phi_{i,j-1},
 Phi_{0,0}=1, Phi_{k,k}(z) = F(mn z/k).
Transfer (n = max): lambda_i=n-i, q_i=1-mn z/(k(a+i)), a=m-k,
 (lambda_i + r q_i) f_i(r) = r f_i(r-1) + lambda_i f_{i+1}(r+1), f_{k+1}=1, F=f_1(1).
Forward form: D_i(d) P_{i+1}(d) = n(1-g_i z) P_i(d) + (i-d+1) P_{i+1}(d-1),
 D_i(d)=n(1-g_i z)+d l_i, l_i = n g_i z/i - 1, P_1(0)=1, F = p0 F0 sum_d P_{k+1}(d).
All in exact rational arithmetic at rational z.
"""
from fractions import Fraction as Fr
import itertools, random, sys


def F_paper(k, M, N, z):
    # M >= N in the paper's convention
    x = Fr(1, M); y = Fr(1, N)
    Phi = {(0, 0): Fr(1)}
    for i in range(1, k + 1):
        bi = 1 - (k - i) * y
        th = z / (k * bi)
        for j in range(0, i + 1):
            d = i - j
            rhs = Phi.get((i - 1, j), 0)
            if j >= 1:
                rhs += (1 - j * x) * Phi.get((i - 1, j - 1), 0)
                rhs += (d + 1) * (1 - j * x) * th * Phi[(i, j - 1)]
            Phi[(i, j)] = rhs / (1 - j * x - d * th)
    return Phi[(k, k)]


def F_backward(k, m, n, z):
    # m <= n
    a = m - k
    f = {(k + 1, r): Fr(1) for r in range(0, k + 2)}
    for i in range(k, 0, -1):
        lam = n - i
        q = 1 - Fr(m * n) * z / (k * (a + i))
        for r in range(0, i + 1):
            rhs = lam * f[(i + 1, r + 1)]
            if r >= 1:
                rhs += r * f[(i, r - 1)]
            den = lam + r * q
            if den == 0:
                if lam == 0 and r == 0:
                    f[(i, r)] = Fr(1)  # n == k, no opening possible
                    continue
                raise ZeroDivisionError
            f[(i, r)] = rhs / den
    return f[(1, 1)]


def F_forward(k, m, n, z):
    a = m - k
    g = [None] + [Fr(m * i, k * (a + i)) for i in range(1, k + 1)]
    P = {0: Fr(1)}  # P_1
    for i in range(1, k + 1):
        B = n * (1 - g[i] * z)
        l = n * g[i] * z / i - 1
        Pn = {}
        for d in range(0, i + 1):
            val = B * P.get(d, 0)
            if d >= 1:
                val += (i - d + 1) * Pn[d - 1]
            Pn[d] = val / (B + d * l)
        P = Pn
    p0 = Fr(1)
    F0 = Fr(1)
    for i in range(1, k + 1):
        p0 *= 1 - Fr(i, n)
        F0 /= (1 - g[i] * z)
    return p0 * F0 * sum(P.values())


def main():
    random.seed(1)
    cases = []
    for k in range(1, 6):
        for m in range(k, k + 4):
            for n in range(m, m + 5):
                if n > k:
                    cases.append((k, m, n))
    cases += [(3, 3, 50), (4, 4, 4 + 1), (5, 9, 40), (6, 6, 7), (6, 10, 11), (7, 7, 300)]
    zs = [Fr(1, 3), Fr(-2, 7), Fr(5, 11), Fr(-9, 10), Fr(1, 97)]
    bad = 0
    for (k, m, n) in cases:
        for z in zs:
            Fp = F_paper(k, n, m, z)
            Fb = F_backward(k, m, n, z)
            Ff = F_forward(k, m, n, z)
            if not (Fp == Fb == Ff):
                bad += 1
                print("MISMATCH", k, m, n, z, float(Fp), float(Fb), float(Ff))
    print("cases", len(cases), "x", len(zs), "z values; mismatches:", bad)
    # k = 1: F = 1/(1-z)
    for m, n in [(1, 5), (3, 8)]:
        assert F_backward(1, m, n, Fr(1, 3)) == Fr(3, 2)
    print("k=1 gives 1/(1-z): ok")
    assert bad == 0, "mismatch between the recurrences"
    print("all checks passed")


if __name__ == "__main__":
    main()
