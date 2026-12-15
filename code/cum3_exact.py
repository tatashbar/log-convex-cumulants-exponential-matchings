#!/usr/bin/env python3
"""cum3_exact.py -- exact check of the finite formula for the third cumulant.

Model: n x n matrix of independent Exp(1) costs, C_n = minimum cost of a perfect matching.

What it checks, in exact rational arithmetic (Python standard library only), for n = 1..30:
  (1) E C_n   = E A                        (urn identity, first moment),
  (2) Var C_n = Var A - 2 E B              (second moment),
  (3) kappa_3(C_n) = kappa_3(A) - 6 Cov(A,B) + E T,
with every term computed from the finite harmonic sums of Section "Exact finite sums"
(the sums are coded directly as printed there), against the cumulants obtained from
Wastlund's triangular recurrence for the moment generating function F(t) = E exp(t C_n)
(arXiv:2602.07563, Eq. (41)), expanded as a truncated power series.

Run time: a few seconds on a laptop (n up to 30).
"""
from fractions import Fraction as Fr
import sys


def mgf_series(k, m, n, P):
    """Coefficients [t^0..t^P] of F_{k,m,n}(t) by the recurrence
       L_{i,j} = (1 - (i-j)t/((m-j)(n-k+i)))^{-1} *
                 ( L_{i-1,j}/(m-j) + (i-j+1)t/(n-k+i) L_{i,j-1} + L_{i-1,j-1} )."""
    prev = [[Fr(1)] + [Fr(0)] * P]
    for i in range(1, k + 1):
        cur = []
        for j in range(i + 1):
            s = [Fr(0)] * (P + 1)
            if j < i:
                for r in range(P + 1):
                    s[r] += prev[j][r] / (m - j)
            if j >= 1:
                c = Fr(i - j + 1, n - k + i)
                for r in range(1, P + 1):
                    s[r] += c * cur[j - 1][r - 1]
                for r in range(P + 1):
                    s[r] += prev[j - 1][r]
            if i != j:
                c = Fr(i - j, (m - j) * (n - k + i))
                for r in range(1, P + 1):
                    s[r] += c * s[r - 1]
            cur.append(s)
        prev = cur
    return prev[k]


def log_series(f):
    """Coefficients of log f for a power series f with f[0] = 1."""
    a = [Fr(0)] * len(f)
    for r in range(1, len(f)):
        a[r] = (r * f[r] - sum(p * a[p] * f[r - p] for p in range(1, r))) / r
    return a


def cumulants_recurrence(n):
    a = log_series(mgf_series(n, n, n, 3))
    return a[1], 2 * a[2], 6 * a[3]


def cumulants_sums(n):
    """Mean, variance and third cumulant from the finite harmonic sums."""
    N = n + 1
    R = range(1, n + 1)
    H = {N: Fr(0)}
    Q = {N: Fr(0)}
    for a in range(n, 0, -1):
        H[a] = H[a + 1] + Fr(1, a)
        Q[a] = Q[a + 1] + Fr(1, a * a)
    U = {a: H[N - a] for a in R}
    V = {a: Q[N - a] for a in R}
    shape = [(a, b) for a in R for b in R if a + b >= N]
    layer0 = [(a, N - a) for a in R]
    EA = sum(Fr(1, a * b) for a, b in shape)
    EB = sum(H[a] / a * H[b] / b for a, b in layer0)
    VarA = 2 * sum(U[a] ** 2 / Fr(a * a) for a in R) + sum(Fr(1, a * a * b * b) for a, b in shape)
    k3A = (4 * sum(U[a] ** 3 / Fr(a ** 3) for a in R)
           + 4 * sum(Fr(1, a ** 3 * b ** 3) for a, b in shape)
           + 6 * sum(U[a] * U[b] / Fr(a * a * b * b) for a, b in shape)
           + 12 * sum(U[a] * V[a] / Fr(a ** 3) for a in R))

    def gamma(u, a):
        if u < a:
            return Fr(0)
        if u == a:
            return (H[a] + Fr(1, a)) / (a * a)
        return Fr(1, a * u * u)

    Gam = {a: sum(gamma(u, a) for u in range(a, n + 1)) for a in R}
    Cov = (2 * sum(H[b] / b * sum(gamma(u, a) * U[u] for u in range(a, n + 1)) for a, b in layer0)
           + sum(Gam[a] * Gam[b] for a, b in layer0))
    d = {a: (H[a] ** 2 + Q[a]) / a for a in R}

    def G(h):  # layer sum over a + b = N + h, 1 <= a, b <= n
        return sum(d[a] * d[N + h - a] for a in R if 1 <= N + h - a <= n)

    ET = (3 * (G(0) - G(1))
          + 12 * sum(H[a] * H[b] / Fr(a * a * b * b) for a, b in layer0)
          + 6 * sum(H[ap] * H[b] / Fr(ap * b * a * (N - ap))
                    for a, b in layer0 for ap in R if ap > a))
    return EA, VarA - 2 * EB, k3A - 6 * Cov + ET


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    ok = True
    for n in range(1, nmax + 1):
        rec = cumulants_recurrence(n)
        sums = cumulants_sums(n)
        good = tuple(x == y for x, y in zip(rec, sums))
        ok = ok and all(good)
        print(f"n={n:2d}  mean {good[0]}  variance {good[1]}  kappa3 {good[2]}  "
              f"n^2 kappa3 = {float(n * n * sums[2]):.15f}")
    print(f"n = 1..{nmax}: mean, variance and third cumulant agree exactly: "
          + ("all passed" if ok else "FAILED"))
