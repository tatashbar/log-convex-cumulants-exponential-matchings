#!/usr/bin/env python3
"""cum3_rate.py -- n^2 kappa_3(C_n) - K from the exact finite formula, n = 10 ... 10^5.

The exact formula kappa_3(C_n) = kappa_3(A) - 6 Cov(A,B) + E T (finite harmonic sums, N = n+1)
is evaluated in 40-digit floating point (mpmath).  All double sums are reduced to single
sums with suffix sums, so the cost is O(n).  For small n the O(n) evaluation is compared
in exact rational arithmetic with a direct transcription of the double sums.
Prints n^2 kappa_3 - K, n (n^2 kappa_3 - K), and the six retained groups (scaled by N^2)
next to their limits.

Run time: about 1 minute.
"""
from fractions import Fraction as F
from mpmath import mp, mpf, zeta

mp.dps = 40


def groups(n, num):
    N = n + 1
    one = num(1)
    H = [num(0)] * (N + 2)
    Q = [num(0)] * (N + 2)
    for a in range(n, 0, -1):
        H[a] = H[a + 1] + one / a
        Q[a] = Q[a + 1] + one / (a * a)
    U = lambda a: H[N - a]
    V = lambda a: Q[N - a]
    R3 = [num(0)] * (N + 2)
    RU = [num(0)] * (N + 2)
    RW = [num(0)] * (N + 2)
    for b in range(n, 0, -1):
        R3[b] = R3[b + 1] + one / b ** 3
        RU[b] = RU[b + 1] + U(b) / (b * b)
        RW[b] = RW[b + 1] + H[b] / (b * (N - b))
    g = {}
    g["lin"] = 4 * sum((U(a) ** 3 / a ** 3 for a in range(1, N)), num(0))
    g["cube"] = 4 * sum((R3[N - a] / a ** 3 for a in range(1, N)), num(0))
    g["area"] = 6 * sum((U(a) / (a * a) * RU[N - a] for a in range(1, N)), num(0))
    g["UV"] = 12 * sum((U(a) * V(a) / a ** 3 for a in range(1, N)), num(0))
    cd = co = gg = num(0)
    Gam = lambda a: (H[a] + one / a) / (a * a) + Q[a + 1] / a
    for a in range(1, N):
        b = N - a
        hb = H[b] / b
        cd += 2 * hb * (H[a] + one / a) * U(a) / (a * a)
        co += 2 * hb * (RU[a + 1] / a)
        gg += Gam(a) * Gam(b)
    g["covdiag"], g["covoff"], g["covGG"] = cd, co, gg
    d = [num(0)] * (N + 2)
    for a in range(1, N):
        d[a] = (H[a] ** 2 + Q[a]) / a
    g["layer"] = 3 * sum((d[a] * (d[N - a] - d[N - a + 1]) for a in range(1, N)), num(0))
    g["C"] = 12 * sum((H[a] * H[N - a] / (a * a * (N - a) ** 2) for a in range(1, N)), num(0))
    g["W"] = 6 * sum((H[N - a] / ((N - a) * a) * RW[a + 1] for a in range(1, N)), num(0))
    tot = (g["lin"] + g["cube"] + g["area"] + g["UV"] - 6 * (g["covdiag"] + g["covoff"] + g["covGG"])
           + g["layer"] + g["C"] + g["W"])
    return g, tot


def direct(n):
    N = n + 1
    H = {N: F(0)}
    Q = {N: F(0)}
    for a in range(n, 0, -1):
        H[a] = H[a + 1] + F(1, a)
        Q[a] = Q[a + 1] + F(1, a * a)
    U = lambda a: H[N - a]
    V = lambda a: Q[N - a]
    R = range(1, N)
    kA = (4 * sum(U(a) ** 3 / F(a) ** 3 for a in R)
          + 4 * sum(F(1, a ** 3 * b ** 3) for a in R for b in R if a + b >= N)
          + 6 * sum(U(a) * U(b) / F(a * a * b * b) for a in R for b in R if a + b >= N)
          + 12 * sum(U(a) * V(a) / F(a) ** 3 for a in R))
    gam = lambda u, a: F(0) if u < a else ((H[a] + F(1, a)) / F(a * a) if u == a else F(1, a * u * u))
    Gm = lambda a: sum(gam(u, a) for u in range(a, N))
    cov = (2 * sum(H[N - a] / (N - a) * sum(gam(u, a) * U(u) for u in range(a, N)) for a in R)
           + sum(Gm(a) * Gm(N - a) for a in R))
    d = lambda a: (H[a] ** 2 + Q[a]) / a if a <= n else F(0)
    G = lambda h: sum(d(a) * d(N + h - a) for a in R if 1 <= N + h - a <= n)
    ET = (3 * (G(0) - G(1)) + 12 * sum(H[a] * H[N - a] / F(a * a * (N - a) ** 2) for a in R)
          + 6 * sum(H[ap] * H[N - a] / F(ap * (N - a) * a * (N - ap)) for a in R for ap in R if a < ap))
    return kA - 6 * cov + ET


if __name__ == "__main__":
    for n in range(1, 13):
        assert groups(n, F)[1] == direct(n), n
    print("O(n) evaluation equals the direct double sums exactly for n = 1..12")
    z2, z3, z4, z5 = zeta(2), zeta(3), zeta(4), zeta(5)
    K = 24 * z2 - 48 * z3 + 18 * z4 + 48 * z5 - 24 * z2 * z3
    I1, I2 = 3 * (z2 + z3), 2 * (z2 + z3)
    A3 = -2 * z2 + 4 * z3
    I3 = A3 + mpf(5) / 2 * z4
    I4 = -2 * A3 + 5 * z4 + 8 * (2 * z5 - z2 * z3)
    B0 = 3 * z4
    lim = {"lin": 4 * I1, "area": 6 * I2, "covdiag": 2 * I3, "covoff": 2 * I2,
           "layer": 3 * (I4 + 2 * I3), "W": 6 * B0}
    print("K =", mp.nstr(K, 25))
    print(f"{'n':>7s} {'n^2 kappa_3':>22s} {'n^2 kappa_3 - K':>16s} {'n(n^2 kappa_3 - K)':>20s}")
    rows = []
    for n in [10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000]:
        g, t = groups(n, mpf)
        e = n * n * t - K
        rows.append((n, g))
        print(f"{n:7d} {mp.nstr(n * n * t, 18):>22s} {mp.nstr(e, 6):>16s} {mp.nstr(n * e, 8):>20s}")
    n, g = rows[-1]
    N = n + 1
    print(f"retained groups at n = {n}, scaled by N^2 (value, limit):")
    for k in lim:
        print(f"   {k:8s} {mp.nstr(N * N * g[k], 10):>14s} {mp.nstr(lim[k], 10):>14s}")
    print("table of n^2 kappa_3(C_n) - K done")
