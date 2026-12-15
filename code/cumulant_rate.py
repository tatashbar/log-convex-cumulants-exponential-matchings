#!/usr/bin/env python3
"""cumulant_rate.py -- rate of the fixed-order cumulant limits for the n x n
exponential assignment cost C_n.

What it does.  For each n in (25, 50, 100, 200, 400, 800, 1600) it computes the
first four moments of C_n from Waestlund's ghost recurrence (arXiv:2602.07563,
equation (9)), in mpmath floating point with 90 significant digits, converts
them to cumulants kappa_p(C_n), and prints

    n * (n^{p-1} kappa_p(C_n) - K_p),   p = 2, 3, 4,

together with n^{p-1} kappa_p(C_n).  The limits used are
    K_2 = 4 zeta(2) - 4 zeta(3),
    K_3 = 24 zeta(2) - 48 zeta(3) + 18 zeta(4) + 48 zeta(5) - 24 zeta(2) zeta(3),
    K_4 = 24 (8 zeta(2) - 24 zeta(3) + 17 zeta(4) + 92 zeta(5) - 48 zeta(2) zeta(3)
              + 18 zeta(3)^2 - (169/6) zeta(6) - 120 zeta(7) + 48 zeta(2) zeta(5)
              + 30 zeta(3) zeta(4)).
As a control, the floating-point cumulants are compared with exact rational
arithmetic (Python fractions) for n = 10 and n = 25, and the exact mean is
compared with sum_{j<=n} 1/j^2.

Requirements: Python 3 with mpmath.  Run time: a few seconds on a laptop.
Usage: python3 cumulant_rate.py
"""
from fractions import Fraction
from math import factorial
import mpmath as mp

mp.mp.dps = 90
ORDER = 4


def moments(n, order, one):
    """Coefficients [t^j] E exp(t C_n), j = 0..order, via the ghost recurrence.

    F[d][j] is the t^j coefficient of the ghost-degree-d generating function at
    the current step k; the d = 0 row at step n is the moment generating
    function of C_n."""
    zero = one * 0
    old = [[zero] * (order + 1) for _ in range(order + 2)]
    old[0][0] = one
    for k in range(1, n + 1):
        new = [[zero] * (order + 1) for _ in range(order + 2)]
        for d in range(min(k, order), 0, -1):
            r = n - k + d
            for j in range(order - d + 1):
                new[d][j] = old[d - 1][j] / r + old[d][j]
                if j:
                    new[d][j] += ((d + 1) * new[d + 1][j - 1]
                                  + d * new[d][j - 1] / r) / k
        new[0][0] = one
        for j in range(1, order + 1):
            new[0][j] = old[0][j] + new[1][j - 1] / k
        old = new
    return old[0]


def cumulants(mgf):
    """Cumulants from the coefficients of a moment generating function."""
    zero = mgf[0] * 0
    logs = [zero] * len(mgf)
    for p in range(1, len(mgf)):
        s = zero
        for j in range(1, p):
            s += j * logs[j] * mgf[p - j]
        logs[p] = mgf[p] - s / p
    return [logs[p] * factorial(p) for p in range(len(mgf))]


z = mp.zeta
K = {2: 4 * z(2) - 4 * z(3),
     3: 24 * z(2) - 48 * z(3) + 18 * z(4) + 48 * z(5) - 24 * z(2) * z(3),
     4: 24 * (8 * z(2) - 24 * z(3) + 17 * z(4) + 92 * z(5) - 48 * z(2) * z(3)
              + 18 * z(3) ** 2 - mp.mpf(169) / 6 * z(6) - 120 * z(7)
              + 48 * z(2) * z(5) + 30 * z(3) * z(4))}


def main():
    for p in (2, 3, 4):
        print("K_%d = %s" % (p, mp.nstr(K[p], 20)))
    for n in (10, 25):
        ex = cumulants(moments(n, ORDER, Fraction(1)))
        assert ex[1] == sum(Fraction(1, j * j) for j in range(1, n + 1))
        fl = cumulants(moments(n, ORDER, mp.mpf(1)))
        dev = max(abs(mp.mpf(ex[p].numerator) / ex[p].denominator - fl[p])
                  for p in (1, 2, 3, 4))
        print("control n = %d: exact mean ok, max |float - exact| = %s"
              % (n, mp.nstr(dev, 3)))
    print()
    print("n\tn(n k2-K2)\tn(n^2 k3-K3)\tn(n^3 k4-K4)\tn k2\tn^2 k3\tn^3 k4")
    for n in (25, 50, 100, 200, 400, 800, 1600):
        ks = cumulants(moments(n, ORDER, mp.mpf(1)))
        sc = [mp.mpf(n) ** (p - 1) * ks[p] for p in (2, 3, 4)]
        row = [n * (s - K[p]) for s, p in zip(sc, (2, 3, 4))]
        print(n, *[mp.nstr(x, 8) for x in row], *[mp.nstr(x, 12) for x in sc],
              sep="\t", flush=True)


if __name__ == "__main__":
    main()
