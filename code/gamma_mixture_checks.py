#!/usr/bin/env python3
"""Exact checks for the Gamma mixture of the k-by-k assignment cost.

1. k = 2: the transform of mu_2 = 1/2 delta_2 + 4 lambda^-3 dlambda on (2,inf)
   is (8-2t)/(2-t)^3; it equals the series of the moment generating function
   from the recurrence of Waestlund (arXiv:2602.07563) through order 40, and
   the transform of the density (2x+2x^2)e^{-2x} of min of two Gamma(2,1).
2. k = 2..8: with m_j = E C^j Gamma(a)/Gamma(a+j), the leading principal
   minors of the Hankel matrices (m_{i+j}), (m_{i+j+1}), (m_{i+j}/k-m_{i+j+1}),
   (m_{i+j+1}/k-m_{i+j+2}) are all positive for a = 2k-1 (moments to order 20).
3. k = 2..7: for a = 2k-2 one of these leading minors is negative, so C is not
   a Gamma mixture of shape 2k-2 with rates at least k.
4. A Gamma mixture with rates at least k can have negative cumulants:
   shape 5, rates k and 10k with probability 1/2 each: kappa_5, kappa_6 < 0.
All arithmetic is exact (fractions). Pure Python standard library.
"""
from fractions import Fraction as Q
from math import factorial, comb


def mgf_coefficients(n, order):
    """[t^j] E exp(tC) for the n-by-n assignment, j = 0..order (exact)."""
    old = [[Q(0) for _ in range(order + 1)] for _ in range(order + 2)]
    old[0][0] = Q(1)
    for k in range(1, n + 1):
        new = [[Q(0) for _ in range(order + 1)] for _ in range(order + 2)]
        for d in range(min(k, order), 0, -1):
            r = n - k + d
            for j in range(order - d + 1):
                new[d][j] = old[d - 1][j] / r + old[d][j]
                if j:
                    new[d][j] += ((d + 1) * new[d + 1][j - 1]
                                  + d * new[d][j - 1] / r) / k
        new[0][0] = Q(1)
        for j in range(1, order + 1):
            new[0][j] = old[0][j] + new[1][j - 1] / k
        old = new
    return old[0]


def leading_minors(M):
    n = len(M)
    A = [row[:] for row in M]
    out, det = [], Q(1)
    for i in range(n):
        if A[i][i] == 0:
            # zero pivot: the remaining minors are not computed this way
            out.append(Q(0))
            return out
        det *= A[i][i]
        out.append(det)
        for r in range(i + 1, n):
            f = A[r][i] / A[i][i]
            for c in range(i, n):
                A[r][c] -= f * A[i][c]
    return out


def hankel_families(m, b, N):
    return {
        "(m_{i+j})": [[m[i + j] for j in range(N + 1)] for i in range(N + 1)],
        "(m_{i+j+1})": [[m[i + j + 1] for j in range(N)] for i in range(N)],
        "(b m_{i+j} - m_{i+j+1})": [[b * m[i + j] - m[i + j + 1] for j in range(N + 1)] for i in range(N + 1)],
        "(b m_{i+j+1} - m_{i+j+2})": [[b * m[i + j + 1] - m[i + j + 2] for j in range(N)] for i in range(N)],
    }


def series_coeffs_rational(num, den_root, power, order):
    """Coefficients of num(t)/(den_root - t)^power, num a list of coefficients."""
    # (a - t)^{-p} = a^{-p} sum_j C(p+j-1, j) (t/a)^j
    base = [Q(comb(power + j - 1, j)) / Q(den_root) ** (power + j) for j in range(order + 1)]
    return [sum(num[i] * base[j - i] for i in range(len(num)) if j - i >= 0) for j in range(order + 1)]


def cumulants_from_moments(mom, P):
    kap = [Q(0)] * (P + 1)
    for n in range(1, P + 1):
        kap[n] = mom[n] - sum(comb(n - 1, j - 1) * kap[j] * mom[n - j] for j in range(1, n))
    return kap


def main():
    ok = True
    # ---- 1. k = 2 ----
    order = 40
    rec = mgf_coefficients(2, order)
    closed = series_coeffs_rational([Q(8), Q(-2)], 2, 3, order)
    # transform of mu_2: 1/2 (2/(2-t))^3 + 4 int_2^inf (lambda-t)^-3 dlambda = 4/(2-t)^3 + 2/(2-t)^2
    mix = [a + b for a, b in zip(series_coeffs_rational([Q(4)], 2, 3, order),
                                 series_coeffs_rational([Q(2)], 2, 2, order))]
    # density (2x+2x^2)e^{-2x}: transform 2/(2-t)^2 + 4/(2-t)^3 (same expression)
    mass = Q(1, 2) + Q(4) * Q(1, 2) / Q(2) ** 2  # int_2^inf 4 l^-3 dl = 1/2
    c1 = rec == closed == mix and mass == 1
    print("k=2: recurrence series = (8-2t)/(2-t)^3 = transform of mu_2 through t^%d, mass 1:" % order, c1)
    ok &= c1

    # ---- 2. and 3. ----
    N = 9
    top = 2 * N + 2
    for k in range(2, 9):
        c = mgf_coefficients(k, top)
        EC = [c[j] * factorial(j) for j in range(top + 1)]
        b = Q(1, k)
        # shape 2k-1: all minors positive
        a = 2 * k - 1
        m = [EC[j] * Q(factorial(a - 1), factorial(a - 1 + j)) for j in range(top + 1)]
        allpos = True
        for name, M in hankel_families(m, b, N).items():
            mins = leading_minors(M)
            if len(mins) < len(M) or any(d <= 0 for d in mins):
                allpos = False
        print(f"k={k}: shape {a}, rates >= {k}: all leading minors positive (sizes up to {N + 1}):", allpos)
        ok &= allpos
        # shape 2k-2: look for a strictly negative leading minor
        a = 2 * k - 2
        m = [EC[j] * Q(factorial(a - 1), factorial(a - 1 + j)) for j in range(top + 1)]
        neg = None
        for name, M in hankel_families(m, b, N).items():
            for s, d in enumerate(leading_minors(M)):
                if d < 0:
                    neg = (name, s + 1, d)
                    break
            if neg:
                break
        if neg:
            print(f"      shape {a}: negative leading minor of order {neg[1]} of {neg[0]} "
                  f"(value {float(neg[2]):.3e}) -> not a Gamma({a}) mixture with rates >= {k}")
        else:
            print(f"      shape {a}: no negative leading minor found up to order {N + 1}")
        if k <= 7:
            ok &= neg is not None

    # ---- 4. cumulant example (scale invariant: take rates 1 and 10) ----
    P = 6
    poch = [Q(factorial(4 + j), factorial(4)) for j in range(P + 1)]
    mom = [poch[j] * (Q(1, 2) * Q(1) + Q(1, 2) * Q(1, 10) ** j) for j in range(P + 1)]
    kap = cumulants_from_moments(mom, P)
    c4 = kap[5] < 0 and kap[6] < 0
    print("shape 5, rates {k,10k} equal weights: kappa_5 = %.6g, kappa_6 = %.6g (in units of 1/k^p), both negative:"
          % (float(kap[5]), float(kap[6])), c4)
    ok &= c4

    if not ok:
        raise SystemExit("a check failed")
    print("all checks passed")


if __name__ == "__main__":
    main()
