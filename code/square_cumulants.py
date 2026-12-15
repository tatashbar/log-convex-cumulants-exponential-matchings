#!/usr/bin/env python3
"""square_cumulants.py

Purpose: compute the cumulants kappa_p(C_N), p = 1..6, of the minimum cost C_N of a
perfect matching in the N-by-N array of independent rate-one exponential costs, from
Waestlund's ghost recurrence (arXiv:2602.07563, Eq. (9) and the d = 0 identity) along
the path (k, N, k), and print N^(p-1) kappa_p(C_N) for p = 2..6.

Exact rational arithmetic is used for N <= 40, mpmath with 80 digits beyond.
Checks: the mean equals sum_{j<=N} 1/j^2 exactly for N <= 30, and the exact and the
80-digit computations agree at N = 30.

Run: python3 -I square_cumulants.py      (about 20 seconds; needs mpmath)
"""
from fractions import Fraction as Fr
from math import factorial
import mpmath as mp

mp.mp.dps = 80
P = 6  # highest cumulant order


def mgf_coefficients(N, one, P=P):
    """[t^j] F_{N,N,N}(t), j = 0..P.

    F[d][j] = [t^j] F^{(d)}_{k,N,k}(t). Along the path (k, N, k), with r = N - k + 1,
    x = t/k, the recurrence is, for d >= 1,
        (r+d-1-d x) F_{k,d} = F_{k-1,d-1} + (r+d-1) F_{k-1,d} + (r+d-1)(d+1) x F_{k,d+1},
    and for d = 0:  F_{k,0} = F_{k-1,0} + x F_{k,1}.
    Only d <= P is needed: F_{k,d} enters F_{k,0} with the factor t^d, and the coefficient
    of t^j of F_{k,d} is exact whenever d + j <= P."""
    zero = one - one
    old = [[zero] * (P + 1) for _ in range(P + 2)]
    old[0][0] = one
    for k in range(1, N + 1):
        r = N - k + 1
        new = [[zero] * (P + 1) for _ in range(P + 2)]
        for j in range(P + 1):
            for d in range(min(k, P), 0, -1):
                R = r + d - 1
                val = old[d - 1][j] + R * old[d][j]
                if j:
                    val += (d * new[d][j - 1] + R * (d + 1) * new[d + 1][j - 1]) / k
                new[d][j] = val / R
            new[0][j] = old[0][j] + (new[1][j - 1] / k if j else zero)
        old = new
    return old[0]


def cumulants(N, one):
    m = mgf_coefficients(N, one)
    logs = [one - one] * (P + 1)
    for p in range(1, P + 1):
        logs[p] = m[p] - sum((j * logs[j] * m[p - j] for j in range(1, p)), one - one) / p
    return [logs[p] * factorial(p) for p in range(P + 1)]


def to_mp(v):
    return mp.mpf(v.numerator) / v.denominator if isinstance(v, Fr) else v


def main():
    for N in range(1, 31):
        assert cumulants(N, Fr(1))[1] == sum(Fr(1, j * j) for j in range(1, N + 1))
    print("mean = sum_{j<=N} 1/j^2 exactly for N = 1..30: OK")
    ex, fl = cumulants(30, Fr(1)), cumulants(30, mp.mpf(1))
    rel = max(abs(to_mp(ex[p]) - fl[p]) / abs(fl[p]) for p in range(1, P + 1))
    assert rel < mp.mpf(10) ** -60
    print("exact vs 80-digit at N = 30, max relative difference:", mp.nstr(rel, 3))
    z = mp.zeta
    print("4 zeta(2) - 4 zeta(3) =", mp.nstr(4 * z(2) - 4 * z(3), 10))
    print("N     " + "".join(("N^%d k_%d" % (p - 1, p)).ljust(14) for p in range(2, P + 1))
          + "sqrt(N)(E C_N - zeta(2))  arithmetic")
    for N in [5, 10, 20, 40, 80, 160, 320, 640, 1280, 2560]:
        one = Fr(1) if N <= 40 else mp.mpf(1)
        kk = [to_mp(v) for v in cumulants(N, one)]
        print(str(N).ljust(6) + "".join(mp.nstr(kk[p] * mp.mpf(N) ** (p - 1), 8).ljust(14)
                                        for p in range(2, P + 1))
              + mp.nstr(mp.sqrt(N) * (kk[1] - z(2)), 6).ljust(26)
              + ("exact" if N <= 40 else "80 digits"))
    print("DONE: square_cumulants.py finished, all checks passed.")


if __name__ == "__main__":
    main()
