#!/usr/bin/env python3
"""Illustration (not part of the proof): Monte Carlo evaluation, for k = 3, of
    F_3(t) = 3! 4! int N(p,v) (3 + H(p,v) - t)^(-5) dp dv,
H(p,v) = sum_{i != j} (v_i - v_j - p_i)_+, N(p,v) = number of arborescences
rooted at 1 whose edges have p_i + v_j - v_i >= 0, compared with the exact
moment generating function (series from the recurrence of Waestlund,
arXiv:2602.07563, radius of convergence 3). Fixed seed; numpy required.
"""
import math
import numpy as np
from fractions import Fraction as Q
import importlib.util, os

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("chk", os.path.join(here, "gamma_mixture_checks.py"))
chk = importlib.util.module_from_spec(spec)
spec.loader.exec_module(chk)

K = 3
coef = [float(c) for c in chk.mgf_coefficients(K, 120)]


def F_exact(t):
    return sum(c * t ** j for j, c in enumerate(coef))


def main():
    rng = np.random.default_rng(20261215)
    ts = [0.0, -2.0, 1.0, 1.5, 1 + 1j, -1 + 2j]
    batches, M, s = 8, 1_000_000, 0.6
    acc = {t: [] for t in ts}
    const = math.factorial(K) * math.factorial(2 * K - 2)
    for _ in range(batches):
        u1, u2 = rng.random(M), rng.random(M)
        sw = u1 + u2 > 1
        u1[sw], u2[sw] = 1 - u1[sw], 1 - u2[sw]
        p = np.stack([u1, u2, 1 - u1 - u2])           # uniform on the simplex, density 2
        c = rng.standard_cauchy((2, M)) * s             # v_2, v_3 Cauchy(0, s)
        v = np.stack([np.zeros(M), c[0], c[1]])
        dens = np.prod(1 / (np.pi * s * (1 + (c / s) ** 2)), axis=0)
        w = 1.0 / (2.0 * dens)
        a = lambda i, j: p[i] + v[j] - v[i]
        H = sum(np.maximum(-a(i, j), 0) for i in range(3) for j in range(3) if i != j)
        N = (((a(0, 1) >= 0) & (a(0, 2) >= 0)).astype(float)
             + ((a(0, 1) >= 0) & (a(1, 2) >= 0)) + ((a(0, 2) >= 0) & (a(2, 1) >= 0)))
        for t in ts:
            acc[t].append(np.mean(const * N * w * (K + H - t) ** (-(2 * K - 1))))
    for t in ts:
        x = np.array(acc[t])
        print(f"t = {t}: Monte Carlo {complex(x.mean()):.5f} +- {x.std(ddof=1) / np.sqrt(batches):.5f}"
              f"   exact {complex(F_exact(t)):.5f}")


if __name__ == "__main__":
    main()
