#!/usr/bin/env python3
"""cumulant_growth.py

Purpose: exact cumulants kappa_p(C_N) of the minimum assignment cost C_N in an
N-by-N array of independent rate-one exponential costs, from Waestlund's ghost
recurrence (arXiv:2602.07563, Eq. (9)), for N = 8, 16, 32, 64 and p = 3..12.
For the standardised variable Z_N = (C_N - E C_N)/sigma_N it prints
    a(N,p) = log|kappa_p(Z_N)| - (1 - p/2) log N,
the ratio a(N,p)/(p log(p+1)), and N^(p-1) kappa_p(C_N)/(p-1)!.

Requirements: Python 3 with mpmath (only for printing logarithms).
All cumulants are computed in exact rational arithmetic (fractions).
Run time: a few seconds.
Usage: python3 cumulant_growth.py
"""
from fractions import Fraction as Q
from math import factorial
import mpmath as mp


def mgf_coefficients(n, order):
    """Taylor coefficients [t^j] E exp(t C_n), j = 0..order, exact.

    F[d][j] is the t^j coefficient of the ghost transform with d ghost
    rows at the current step k; the recurrence below is Eq. (9) of
    arXiv:2602.07563 for the square case, with r + d - 1 = n - k + d.
    """
    old = [[Q(0)] * (order + 1) for _ in range(order + 2)]
    old[0][0] = Q(1)
    for k in range(1, n + 1):
        new = [[Q(0)] * (order + 1) for _ in range(order + 2)]
        for d in range(min(k, order), 0, -1):
            rr = n - k + d
            for j in range(order - d + 1):
                new[d][j] = old[d - 1][j] / rr + old[d][j]
                if j:
                    new[d][j] += ((d + 1) * new[d + 1][j - 1]
                                  + d * new[d][j - 1] / rr) / k
        new[0][0] = Q(1)
        for j in range(1, order + 1):
            new[0][j] = old[0][j] + new[1][j - 1] / k
        old = new
    return old[0]


def cumulants(m):
    """kappa_p from Taylor coefficients m_j = E C^j / j! (m_0 = 1)."""
    logs = [Q(0)] * len(m)
    for p in range(1, len(m)):
        logs[p] = m[p] - sum((j * logs[j] * m[p - j]
                              for j in range(1, p)), Q(0)) / p
    return [logs[p] * factorial(p) for p in range(len(m))]


def main():
    mp.mp.dps = 30
    P = 12
    for N in (8, 16, 32, 64):
        ks = cumulants(mgf_coefficients(N, P))
        assert ks[1] == sum(Q(1, j * j) for j in range(1, N + 1))  # exact mean
        var = mp.mpf(ks[2].numerator) / ks[2].denominator
        assert ks[2] * N >= 1          # Var(C_N) >= 1/N
        sig = mp.sqrt(var)
        print(f"N = {N}:  N*Var(C_N) = {mp.nstr(var * N, 8)}")
        print("   p   kappa_p(Z_N)      a(N,p)   a/(p log(p+1))   "
              "N^(p-1) kappa_p(C_N)/(p-1)!")
        for p in range(3, P + 1):
            kp = mp.mpf(ks[p].numerator) / ks[p].denominator
            kz = kp / sig ** p
            a = mp.log(abs(kz)) - (1 - mp.mpf(p) / 2) * mp.log(N)
            print(f"  {p:2d}  {mp.nstr(kz, 8):>14}  {mp.nstr(a, 6):>9}"
                  f"  {mp.nstr(a / (p * mp.log(p + 1)), 4):>10}"
                  f"  {mp.nstr(kp * mp.mpf(N) ** (p - 1) / factorial(p - 1), 6):>12}")
    print("DONE: exact cumulants computed for N = 8, 16, 32, 64 and p = 3..12")


if __name__ == "__main__":
    main()
