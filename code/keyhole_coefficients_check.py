"""Weighted Taylor coefficients of log U at a tilt, the sums s_p, and the determinant numerator.

Phi(v) = log U(z0 + w v), w = 1-z0, e_p = [v^p] Phi (by FFT on |v| = 1; U is analytic on
|v| < 1 + 1/(2kw) roughly, so aliasing is negligible), E_p = p e_p.
lambda_i = g_i w/(1-g_i z0), s_p = sum lambda_i^p, B_p = s_p + E_p,
Num(B) = p^2 B_{p-1} B_{p+1} - (p^2-1) B_p^2  (sign of -D_p).
Printed ratios (all must stay bounded as k grows; constants are not the paper's):
 W_j  = max_p |[v^p](1-v)^j Phi| p^(j+1) / (x Lam^(j+1)),  Lam = min(1/beta, sqrt p)
 S_j  = max_{p>=4} p^j sum lambda^(p-1)(1-lambda)^j / s_p
 Zr   = max_{p>=2} rel_p / (x Lam^3 / s_p),  rel_p = |Num(B)-Num(s)| / s_p^2
 Mk, Mh, Mb = max_p rel_p / (x k), / (x sqrt k) [beta = 0], / (x beta^-2) [beta > 0]
 sign: min_p Num(B)/s_p^2 (must be > 0).
"""
import numpy as np
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from keyhole_bounds_check import U_of, params


def analyse(k, m, n, z0, N=1 << 14, P=600):
    a, I, A, M, g = params(k, m, n)
    w = 1 - z0
    x = k * k / n
    beta = (m - k) / m
    phi = 2 * np.pi * np.arange(N) / N
    v = np.exp(1j * phi)
    Phi = np.log(U_of(k, m, n, z0 + w * v))
    e = np.fft.fft(Phi).real / N  # e[p] = [v^p] Phi (real coefficients)
    e = e[: P + 3]
    lam = g * w / (1 - g * z0)
    p_arr = np.arange(P + 3)
    s = np.array([np.sum(lam ** p) for p in p_arr])
    E = p_arr * e
    out = {}
    for j in range(3):
        c = e.copy()
        for _ in range(j):
            c = c - np.concatenate([[0], c[:-1]])
        pp = p_arr[1:P + 1]
        Lam = np.minimum(1 / beta if beta > 0 else np.inf, np.sqrt(pp))
        out["W%d" % j] = np.max(np.abs(c[1:P + 1]) * pp ** (j + 1) / (x * Lam ** (j + 1)))
    Sj = []
    for j in (1, 2):
        vals = [p ** j * np.sum(lam ** (p - 1) * (1 - lam) ** j) / s[p] for p in range(4, P + 1)]
        Sj.append(max(vals))
    out["S1"], out["S2"] = Sj
    rel = []; Zr = []; sg = []
    for p in range(2, P + 1):
        B = s + E
        numB = p * p * B[p - 1] * B[p + 1] - (p * p - 1) * B[p] ** 2
        nums = p * p * s[p - 1] * s[p + 1] - (p * p - 1) * s[p] ** 2
        r = abs(numB - nums) / s[p] ** 2
        Lam = min(1 / beta if beta > 0 else np.inf, np.sqrt(p))
        rel.append(r); Zr.append(r / (x * Lam ** 3 / s[p])); sg.append(numB / s[p] ** 2)
    rel = np.array(rel)
    out["Zr"] = max(Zr)
    out["Mk"] = rel.max() / (x * k)
    out["Mh"] = rel.max() / (x * np.sqrt(k)) if beta == 0 else np.nan
    out["Mb"] = rel.max() / (x / beta ** 2) if beta > 0 else np.nan
    out["sign"] = min(sg)
    out["pmax"] = 2 + int(np.argmax(rel))
    return out


def main():
    rows = []
    for k in [2, 4, 8, 16, 32]:
        n = 4000 * k * k
        for m in sorted(set([k, k + 1, 2 * k, 10 * k, n])):
            for z0 in [0.0, 0.5, 0.9, 0.99, 0.999]:
                o = analyse(k, m, n, z0)
                rows.append((k, m, z0, o))
                print(f"k={k:2d} m={m:8d} z0={z0:5.3f} W0={o['W0']:.3f} W1={o['W1']:.3f} W2={o['W2']:.3f} "
                      f"S1={o['S1']:.2f} S2={o['S2']:.2f} Zr={o['Zr']:.2f} Mk={o['Mk']:.3f} Mh={o['Mh']:.3f} "
                      f"Mb={o['Mb']:.3f} sign={o['sign']:.3f} p*={o['pmax']}", flush=True)
                assert o["sign"] > 0


if __name__ == "__main__":
    main()
