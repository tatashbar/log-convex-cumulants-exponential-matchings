"""Checks for the keyhole section: stay bounds, radii S_i, extra rates, gauge identity, |U-1| on the
boundary of the region G = {|z| <= r_G} u {|z| <= 9/8, Re z <= 1 + theta |Im z|}.

Notation: n = max, m = min, a = m-k, A_i = a+i, M_i = m n/(k A_i), g_i = i M_i/n, L_i = M_i z - 1,
R_i(c) = n(1-g_i z)/D_i(c), D_i(c) = n(1-g_i z) + c L_i, beta = a/m, theta = beta/16384, x = k^2/n,
r_G = 1 + 1/(32k).
Claims tested:
 (S) log|R_i(c)| <= c xi_i, xi_i = 1/(n-k) + (9/8) g_i/i + eps_i,
     eps_i = 25 theta (g_i/i)|y|/((1-g_i)+|y|)^2 at z = 1+delta+iy, 0<delta<=theta|y| (else 0);
 (E) sum_i eps_i <= 0.2 whenever |y| >= 1/(64k);
 (R) S_i/|L_i| <= 50 (k/n)(k/i)^(3/16), S_i = 2 exp(sum_{j>=i}(xi_j + 1/(16j))), on |z| >= 5/8;
 (U) |U-1| <= exp(187 x) - 1 on the boundary of G (x <= 1/3200), hence |log U| <= 210 x;
 (Gi) gauge identity U = (1+1/L_k)^k g_{k+1}(1/(1+L_k)).
"""
import numpy as np
import sys


def params(k, m, n):
    a = m - k
    i = np.arange(1, k + 1)
    A = a + i
    M = m * n / (k * A)
    g = i * M / n
    return a, i, A, M, g


def U_of(k, m, n, z):
    """U(z) for an array z by the forward transfer (complex double)."""
    a, I, A, M, g = params(k, m, n)
    z = np.asarray(z, dtype=complex)
    P = np.zeros((k + 2,) + z.shape, dtype=complex)
    P[0] = 1.0
    for idx in range(k):
        i = idx + 1
        B = n * (1 - g[idx] * z)
        L = M[idx] * z - 1
        Pn = np.zeros_like(P)
        Pn[0] = P[0]
        for d in range(1, i + 1):
            Pn[d] = (B * P[d] + (i - d + 1) * Pn[d - 1]) / (B + d * L)
        P = Pn
    return P.sum(axis=0)


def region_type(z, k, theta):
    rG = 1 + 1 / (32 * k)
    if z.real <= 1:
        return "left"
    if abs(z) <= rG + 1e-15:
        return "disk"
    return "out"


def xi(k, m, n, z, theta, beta):
    a, I, A, M, g = params(k, m, n)
    base = 1 / (n - k) + (9 / 8) * g / I
    eps = np.zeros(k)
    if z.real > 1 and region_type(z, k, theta) == "out":
        y = abs(z.imag)
        eps = 25 * theta * (g / I) * y / ((1 - g) + y) ** 2
    return base + eps, eps


def check_stay(k, m, n, zs, theta, beta):
    a, I, A, M, g = params(k, m, n)
    worst = -np.inf
    for z in zs:
        xs, _ = xi(k, m, n, z, theta, beta)
        for idx in range(k):
            i = idx + 1
            B = n * (1 - g[idx] * z)
            L = M[idx] * z - 1
            c = np.arange(1, i + 1)
            R = B / (B + c * L)
            ratio = np.log(np.abs(R)) / (c * xs[idx])
            worst = max(worst, ratio.max())
    return worst


def boundary_G(k, theta, N=400):
    rG = 1 + 1 / (32 * k)
    R = 9 / 8
    pts = []
    # outer circle with Re z <= 1 + theta |Im z|
    for ph in np.linspace(0, 2 * np.pi, 4 * N, endpoint=False):
        z = R * np.exp(1j * ph)
        if z.real <= 1 + theta * abs(z.imag):
            pts.append(z)
    # rays z = 1 + theta h +- i h from the exit of the disk |z| = rG to |z| = 9/8
    hs = np.concatenate([np.geomspace(1 / (64 * k), 0.6, N)])
    for h in hs:
        for s in (1, -1):
            z = 1 + theta * h + 1j * s * h
            if rG <= abs(z) <= R:
                pts.append(z)
    # arc |z| = rG with Re z - 1 > theta |Im z|
    for ph in np.linspace(-0.5, 0.5, 2 * N):
        z = rG * np.exp(1j * ph)
        if z.real - 1 > theta * abs(z.imag):
            pts.append(z)
    return np.array(pts)


def interior_G(k, theta, N=60):
    pts = []
    for rr in np.linspace(0.05, 9 / 8, N):
        for ph in np.linspace(0, 2 * np.pi, 2 * N, endpoint=False):
            z = rr * np.exp(1j * ph)
            if abs(z) <= 1 + 1 / (32 * k) or z.real <= 1 + theta * abs(z.imag):
                pts.append(z)
    return np.array(pts)


def check_radii(k, m, n, zs, theta, beta):
    a, I, A, M, g = params(k, m, n)
    worst = 0.0
    worst_eps = 0.0
    for z in zs:
        if abs(z) < 5 / 8:
            continue
        xs, eps = xi(k, m, n, z, theta, beta)
        worst_eps = max(worst_eps, eps.sum())
        tail = np.cumsum((xs + 1 / (16 * I))[::-1])[::-1]
        S = 2 * np.exp(tail)
        L = np.abs(M * z - 1)
        bound = 50 * (k / n) * (k / I) ** (3 / 16)
        worst = max(worst, (S / L / bound).max())
    return worst, worst_eps


def gauge_identity(k, m, n, z):
    """Compute U through the gauge g_{i+1} = diag(R_i) h_i (polynomials in v), compare."""
    a, I, A, M, g = params(k, m, n)
    P = np.polynomial.polynomial
    Ls = M * z - 1
    Bs = n * (1 - g * z)
    gcur = None
    for idx in range(k):
        i = idx + 1
        if i == 1:
            h = np.array([1.0, -1.0], dtype=complex)
        else:
            mu = Ls[idx] / Ls[idx - 1]
            # h_i(v) = (1-v)(1+(mu-1)v)^{i-1} g_i(mu v/(1+(mu-1)v))
            deg = len(gcur) - 1
            acc = np.zeros(1, dtype=complex)
            for c, coef in enumerate(gcur):
                term = coef * P.polymul(P.polypow([0, mu], c), P.polypow([1, mu - 1], i - 1 - c))
                acc = P.polyadd(acc, term)
            h = P.polymul([1, -1], acc)
        j = np.arange(len(h))
        R = Bs[idx] / (Bs[idx] + j * Ls[idx])
        gcur = h * R
    vstar = 1 / (1 + Ls[k - 1])
    return (1 + 1 / Ls[k - 1]) ** k * P.polyval(vstar, gcur)


def main():
    out = []
    for k in [1, 2, 3, 5, 8, 13, 21, 34]:
        for n_fac in [3200, 20000]:
            n_min = int(np.ceil(n_fac * k * k))
            for m in sorted(set([k, k + 1, 2 * k, 10 * k, n_min])):
                n = max(n_min, m)
                beta = (m - k) / m
                theta = beta / 16384
                x = k * k / n
                zb = boundary_G(k, theta, N=200 if k < 20 else 100)
                st = check_stay(k, m, n, zb[:: max(1, len(zb) // 300)], theta, beta)
                rad, eps = check_radii(k, m, n, zb, theta, beta)
                U = U_of(k, m, n, zb)
                ub = np.abs(U - 1).max() / (np.exp(187 * x) - 1)
                zi = interior_G(k, theta, N=40)
                Ui = U_of(k, m, n, zi)
                lb = np.abs(np.log(Ui)).max() / (210 * x)
                lbb = np.abs(np.log(U)).max() / (210 * x)
                out.append((k, m, n, st, rad, eps, ub, max(lb, lbb)))
                print(f"k={k:3d} m={m:9d} n={n:9d}  stay={st:.3f}  S/L={rad:.3f}  eps={eps:.4f}  |U-1|/bnd={ub:.4f}  |logU|/210x={max(lb, lbb):.4f}", flush=True)
                assert st <= 1 + 1e-9 and rad <= 1 and eps <= 0.2 and ub <= 1 and max(lb, lbb) <= 1
    # gauge identity
    for (k, m, n) in [(1, 1, 7), (2, 2, 50), (3, 4, 100), (4, 9, 300), (5, 5, 900), (6, 20, 2000)]:
        for z in [0.9 + 0.3j, -0.7 + 0.1j, 1.0 + 0.2j, 0.8, 1.03]:
            u1 = U_of(k, m, n, np.array([z]))[0]
            u2 = gauge_identity(k, m, n, z)
            assert abs(u1 - u2) < 1e-10 * max(1, abs(u1)), (k, m, n, z, u1, u2)
    print("gauge identity OK; all stated bounds hold at the sampled points")


if __name__ == "__main__":
    main()
