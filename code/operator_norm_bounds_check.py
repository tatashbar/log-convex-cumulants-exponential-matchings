"""Stress test of the perturbed-product proof (floating point, a check only).

Notation as in Section 8: m <= n, a = m-k, x = k^2/n, gamma_i = m i/(k(a+i)), u_i = gamma_i z,
Q_i(d) = 1-u_i+d(u_i/i-1/n), g recurrence
  Q_i(d) g_i(d) = (1-u_i) g_{i+1}(d) + (i-d) g_i(d+1)/n,  g_{k+1} = 1,  G = g_1(0).
delta_i = (u_i/i-1/n)/(1-u_i), c_i = 1/(n u_i/i - 1), R_i = diag 1/(1+d delta_i) (d<=i, 0 beyond),
h = k a/(4m), L = k+h+1, w_i(d) = L^d/(i+h)_d (falling), J_i = diag(1-d/(i+h+1)) (d<=i),
B_i(d,d+1) = L(i-d)/(i+h-d) (d<i), A_i = c_i B_i,
  v_i = e^{-A_i} R_i e^{A_i} J_i v_{i+1},  v_{k+1}(d) = 1/w_{k+1}(d),  G = v_1(0).
Checks, on |z| = rho for rho = 1 and rho = 1+1/(8k):
  the identity, |c_i| <= 2k/n, |c_i-c_{i+1}| <= 4k/(nm), ||R_i|| <= 3, ||R_i J_i|| <= 1 (i>=2),
  ||R_1 J_1|| <= theta(rho) = 1/(1-(rho-1)-2/n), ||A_i|| <= 7x/2,
  ||A_i J_i - J_i A_{i+1}|| <= L(|c_i-c_{i+1}|+|c_{i+1}|/(i+h+1)) and the sum of these <= 21 x,
  |G-1| <= theta (e^{S(x)}-1), S(x) = 4(e^{3.5x}-1) + 63 x e^{7x}.
"""
import numpy as np, math, random, sys

INF = np.inf


def nrm(M):
    return np.linalg.norm(M, ord=INF)


def G_direct(k, m, n, z):
    a = m - k
    gn = np.ones(k + 2, dtype=complex)  # g_{k+1}(d), d = 0..k+1
    for i in range(k, 0, -1):
        gam = m * i / (k * (a + i)); u = gam * z
        gi = np.zeros(i + 1, dtype=complex)
        for d in range(i, -1, -1):
            Q = 1 - u + d * (u / i - 1 / n)
            s = (1 - u) * gn[d]
            if d < i:
                s += (i - d) * gi[d + 1] / n
            gi[d] = s / Q
        gn = gi
    return gn[0]


def expm_nil(A):
    # A strictly upper triangular
    K = A.shape[0]
    E = np.eye(K, dtype=complex); T = np.eye(K, dtype=complex)
    for j in range(1, K + 1):
        T = T @ A / j
        E = E + T
    return E


def ops(k, m, n, z):
    a = m - k; K = k + 1
    h = k * a / (4 * m); L = k + h + 1
    out = {}
    for i in range(1, k + 1):
        gam = m * i / (k * (a + i)); u = gam * z
        dl = (u / i - 1 / n) / (1 - u)
        c = 1 / (n * u / i - 1)
        R = np.zeros((K, K), dtype=complex); J = np.zeros((K, K)); B = np.zeros((K, K))
        for d in range(0, i + 1):
            R[d, d] = 1 / (1 + d * dl)
            J[d, d] = 1 - d / (i + h + 1)
            if d < i:
                B[d, d + 1] = L * (i - d) / (i + h - d)
        out[i] = dict(R=R, J=J, B=B, c=c, A=c * B, gam=gam)
    w = np.array([1.0] * K)
    for d in range(1, K):
        w[d] = w[d - 1] * L / (k + 1 + h - (d - 1))
    v = 1 / w
    return out, h, L, v


def S_of(x):
    return 4 * (math.exp(3.5 * x) - 1) + 63 * x * math.exp(7 * x)


def check(k, m, n, z, rho, stats):
    x = k * k / n
    O, h, L, v = ops(k, m, n, z)
    vec = v.astype(complex)
    for i in range(k, 0, -1):
        o = O[i]
        vec = expm_nil(-o['A']) @ o['R'] @ expm_nil(o['A']) @ o['J'] @ vec
    Gop = vec[0]
    Gd = G_direct(k, m, n, z)
    stats['ident'] = max(stats['ident'], abs(Gop - Gd) / max(1, abs(Gd)))
    def upd(key, val):
        stats[key] = max(stats.get(key, -1e300), val)
    for i in range(1, k + 1):
        o = O[i]
        upd('c/(2k/n)', abs(o['c']) / (2 * k / n))
        upd('||R||/3', nrm(o['R']) / 3)
        RJ = nrm(o['R'] @ o['J'])
        if i >= 2:
            upd('||RJ|| i>=2', RJ)
        else:
            th = 1 / (1 - (rho - 1) - 2 / n)
            upd('||R1J1||/theta', RJ / th)
            if rho == 1.0:
                upd('||R1J1||-1 on |z|=1, units 3/n', (RJ - 1) * n / 3)
        upd('||A||/(3.5x)', nrm(o['A']) / (3.5 * x))
    tot = 0.0
    for i in range(1, k):
        o, p = O[i], O[i + 1]
        upd('|dc|/(4k/nm)', abs(o['c'] - p['c']) / (4 * k / (n * m)))
        D = o['A'] @ o['J'] - o['J'] @ p['A']
        bnd = L * (abs(o['c'] - p['c']) + abs(p['c']) / (i + h + 1))
        upd('interface/bound', nrm(D) / bnd)
        tot += bnd
        # entry formula of the defect
        E = o['B'] @ o['J'] - o['J'] @ p['B']
        Et = np.zeros_like(E)
        for d in range(0, i + 1):
            Et[d, d + 1] = -L / (i + h + 1)
        upd('defect entry err', np.abs(E - Et).max())
    upd('sum/(21x)', tot / (21 * x))
    th = 1 / (1 - (rho - 1) - 2 / n)
    bound = th * (math.exp(S_of(x)) - 1)
    upd('|G-1|/bound', abs(Gd - 1) / bound)
    upd('|G-1|', abs(Gd - 1))
    return Gd


def main():
    random.seed(7)
    stats = {'ident': 0.0}
    ks = [2, 3, 4, 5, 7, 10, 16, 25]
    count = 0
    for k in ks:
        for nf in [128, 200, 1000, 5000]:
            n = nf * k * k
            ms = sorted(set([k, k + 1, 2 * k, int(math.sqrt(n)), n // 3, n]))
            for m in ms:
                for rho in [1.0, 1 + 1 / (8 * k)]:
                    if rho > 1 and nf < 1000:
                        continue
                    angs = [1e-7, 1e-3, 0.05, 0.3, 1.0, 2.0, math.pi - 1e-6, math.pi] + [random.uniform(0, math.pi) for _ in range(6)]
                    for t in angs:
                        z = rho * complex(math.cos(t), math.sin(t))
                        check(k, m, n, z, rho, stats)
                        count += 1
    for key in sorted(stats):
        print(f"{key:28s} {stats[key]:.6g}")
    print("points", count)
    # every bound of the proof, as a ratio to its stated value, must be at most one
    eps = 1e-9
    for key in ["c/(2k/n)", "|dc|/(4k/nm)", "||R||/3", "||RJ|| i>=2", "||R1J1||/theta", "||A||/(3.5x)",
                "sum/(21x)", "interface/bound", "|G-1|/bound"]:
        assert stats[key] <= 1 + eps, (key, stats[key])
    for key in ["ident", "defect entry err"]:
        assert stats[key] <= 1e-9, (key, stats[key])
    print("all checks passed")


if __name__ == "__main__":
    main()
