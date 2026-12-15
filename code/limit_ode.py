#!/usr/bin/env python3
"""limit_ode.py

Purpose: numerical solution of the triangular limit equation
    d/du L = log[ (u - t h)(b + z + z P) / ((u - t P)(b + z P) - t z P) ],
    L(0, z, t) = 0,  b = 1 - u,  P = dL/dz,  h = P(u, 0, t),
for the coefficients of L(u, z, t) = sum_{d>=1, s>=0} L_{d,s}(u) z^d t^s up to
grade d + 2s <= 7, and evaluation of the limit formula
    K_p = p! * int_0^1 [t^p] { -log(1 - t h(u,t)/u) } du ,   p = 1, 2, 3, 4,
compared with zeta(2), 4 zeta(2) - 4 zeta(3),
    24 zeta(2) - 48 zeta(3) + 18 zeta(4) + 48 zeta(5) - 24 zeta(2) zeta(3)
for p = 1, 2, 3; for p = 4 only the numerical value is printed.

Method: truncated bivariate power series in (z, t) with grade z -> 1, t -> 2
(a graded truncation, hence compatible with products); the coefficient
vector, together with the four integrals, is integrated as an ODE system in
the variable w = -log(1 - u) (so 1 - u = exp(-w)) with the explicit
Runge-Kutta method DOP853, rtol 1e-13, from u0 = 1e-9 to w = 40 and w = 50.
The initial value L(u0) = u0 * (d/du L)(0) + O(u0^2) is obtained by fixed-point
iteration (finitely many steps, by triangularity).

Requirements: Python 3 with numpy, scipy and mpmath.
Run time: about 2 to 4 minutes on one core (two cut-offs).
Usage: python3 limit_ode.py
"""
import math
import numpy as np
from scipy.integrate import solve_ivp
import mpmath as mp

G = 7                      # grade bound d + 2s <= G
PM = (G - 1) // 2 + 1      # orders p = 1..PM need h_s = L_{1,s}, s <= PM - 1
D, S = G + 1, G // 2 + 1
MASK = np.array([[d + 2 * s <= G for s in range(S)] for d in range(D)])
IDX = [(d, s) for d in range(1, D) for s in range(S) if d + 2 * s <= G]
ONE = np.zeros((D, S)); ONE[0, 0] = 1.0
Z = np.zeros((D, S)); Z[1, 0] = 1.0
T = np.zeros((D, S)); T[0, 1] = 1.0


def mul(a, b):
    c = np.zeros((D, S))
    for d in range(D):
        for s in range(S):
            if a[d, s] != 0.0:
                c[d:, s:] += a[d, s] * b[:D - d, :S - s]
    return c * MASK


def log1p_series(y):
    """log(1 + y) for a series y with zero constant term."""
    out = np.zeros((D, S)); pw = ONE.copy()
    for m in range(1, G + 1):
        pw = mul(pw, y)
        out += (-1) ** (m + 1) * pw / m
    return out


def rhs(u, b, L):
    P = np.zeros((D, S))
    for d in range(D - 1):
        P[d, :] = (d + 1) * L[d + 1, :]
    P *= MASK
    h = np.zeros((D, S)); h[0, :] = P[0, :]
    zP, tP = mul(Z, P), mul(T, P)
    # numerator and denominator divided by u*b, so that every factor is 1 + (positive grade)
    num = log1p_series(-mul(T, h) / u) + log1p_series((Z + zP) / b)
    X = mul(ONE - tP / u, ONE + zP / b) - mul(Z, tP) / (u * b) - ONE
    return num - log1p_series(X)


def unpack(y):
    L = np.zeros((D, S))
    for i, (d, s) in enumerate(IDX):
        L[d, s] = y[i]
    return L


def integrand(u, L):
    """[t^p] -log(1 - t h/u) = sum_j [t^(p-j)] h^j / (j u^j), p = 1..PM."""
    hs = np.zeros(PM + 1)
    for s in range(min(S, PM + 1)):
        hs[s] = L[1, s]
    pows = [np.eye(1, PM + 1, 0)[0]]
    for j in range(1, PM + 1):
        pows.append(np.convolve(pows[-1], hs)[:PM + 1])
    return np.array([sum(pows[j][p - j] / (j * u ** j) for j in range(1, p + 1))
                     for p in range(1, PM + 1)])


def f(w, y):
    b = math.exp(-w); u = -math.expm1(-w)
    L = unpack(y[:len(IDX)])
    R = rhs(u, b, L)
    return np.concatenate([[R[d, s] for (d, s) in IDX], integrand(u, L)]) * b


def main():
    u0 = 1e-9
    L = np.zeros((D, S))
    for _ in range(G + 2):
        L = u0 * rhs(u0, 1 - u0, L) * MASK
        L[0, :] = 0.0
    y0 = np.concatenate([[L[d, s] for (d, s) in IDX], u0 * integrand(u0, L)])
    w0 = -math.log1p(-u0)
    z2, z3, z4, z5 = [float(mp.zeta(j)) for j in (2, 3, 4, 5)]
    target = {1: z2, 2: 4 * z2 - 4 * z3,
              3: 24 * z2 - 48 * z3 + 18 * z4 + 48 * z5 - 24 * z2 * z3}
    res = {}
    for W in (40.0, 50.0):
        sol = solve_ivp(f, (w0, W), y0, method="DOP853", rtol=1e-13, atol=1e-16)
        I = sol.y[len(IDX):, -1]
        res[W] = [math.factorial(p) * I[p - 1] for p in range(1, PM + 1)]
        print(f"cut-off w = {W:.0f} (1 - u = {math.exp(-W):.1e}), {sol.t.size} steps")
        for p in range(1, PM + 1):
            line = f"  K_{p} = {res[W][p - 1]:.16g}"
            if p in target:
                line += f"   closed form {target[p]:.16g}   difference {res[W][p - 1] - target[p]:.1e}"
            print(line)
    print("DONE: K_1..K_4 =", ", ".join(f"{v:.13f}" for v in res[50.0]))


if __name__ == "__main__":
    main()
