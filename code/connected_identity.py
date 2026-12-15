#!/usr/bin/env python3
"""connected_identity.py

Purpose: exact rational check, for N = 1..7 and every step k = 1..N, of
  (1) the connected identity
        (r-1) q + z q_z = z - z K_z q - A (e^q - 1 - q) + T B e^q
      coefficientwise to order z^4 t^4, where r = N-k+1, x = t/k,
      G_k = sum_d F_{k,d} z^d / F_{k,0}, K = log G_k, q = K_k - K_{k-1}, h = [z]K_k,
      A = r-1 + z K_z, T = x/(1-x h), B = (r-1)(K_z-h) + z(K_z + K_zz + K_z(K_z-h));
  (2) F_{k-1,0}/F_{k,0} = 1 - x h_k   (to order t^4);
  (3) [z t^0] q = 1/r and [z^0] B = 0;
  (4) sum_k -log(1 - x h_k) = log F_{N,0}   (to order t^4).
F_{k,d} = F^{(d)}_{k,N,k}(t) is computed from Waestlund's ghost recurrence
(arXiv:2602.07563, Eq. (9) and the d = 0 identity), with all d = 0..k.

Run: python3 -I connected_identity.py      (a few seconds; standard library only)
"""
from fractions import Fraction as Fr

D, S = 4, 4          # check to order z^D t^S
DZ = D + 1           # K is needed to order z^(D+1) for K_z, K_zz
ZERO, ONE = Fr(0), Fr(1)


def ghost_steps(N, S):
    """Yield (k, F) with F[d][j] = [t^j] F_{k,d}, all d = 0..N (exact)."""
    old = [[ZERO] * (S + 1) for _ in range(N + 2)]
    old[0][0] = ONE
    yield 0, old
    for k in range(1, N + 1):
        r = N - k + 1
        new = [[ZERO] * (S + 1) for _ in range(N + 2)]
        for j in range(S + 1):
            for d in range(k, 0, -1):
                R = r + d - 1
                val = old[d - 1][j] + R * old[d][j]
                if j:
                    val += (d * new[d][j - 1] + R * (d + 1) * new[d + 1][j - 1]) / k
                new[d][j] = val / R
            new[0][j] = old[0][j] + (new[1][j - 1] / k if j else ZERO)
        old = new
        yield k, new


# bivariate truncated series a[d][s], d <= Dm, s <= S
def zeros(Dm):
    return [[ZERO] * (S + 1) for _ in range(Dm + 1)]


def dim(a):
    return len(a) - 1


def add(*xs):
    Dm = dim(xs[0])
    return [[sum((x[d][s] for x in xs), ZERO) for s in range(S + 1)] for d in range(Dm + 1)]


def scal(c, a):
    return [[c * v for v in row] for row in a]


def mul(a, b):
    Dm = dim(a)
    c = zeros(Dm)
    for d1 in range(Dm + 1):
        for s1 in range(S + 1):
            v = a[d1][s1]
            if v:
                for d2 in range(Dm + 1 - d1):
                    for s2 in range(S + 1 - s1):
                        c[d1 + d2][s1 + s2] += v * b[d2][s2]
    return c


def const(c, Dm):
    a = zeros(Dm); a[0][0] = c
    return a


def log1p(u):   # u without constant term
    res, p = zeros(dim(u)), [row[:] for row in u]
    for n in range(1, dim(u) + S + 1):
        res = add(res, scal(Fr((-1) ** (n + 1), n), p)); p = mul(p, u)
    return res


def expm1(u):   # e^u - 1, u without constant term
    res, p, f = zeros(dim(u)), const(ONE, dim(u)), 1
    for n in range(1, dim(u) + S + 1):
        p = mul(p, u); f *= n
        res = add(res, scal(Fr(1, f), p))
    return res


def dz(a):
    out = zeros(dim(a))
    for d in range(dim(a)):
        out[d] = [(d + 1) * v for v in a[d + 1]]
    return out


def zm(a):
    out = zeros(dim(a))
    for d in range(1, dim(a) + 1):
        out[d] = a[d - 1][:]
    return out


def cut(a, Dm):
    return [row[:] for row in a[:Dm + 1]]


def tmul(a, b):
    return [sum((a[i] * b[n - i] for i in range(n + 1)), ZERO) for n in range(S + 1)]


def tinv(f):
    g = [ZERO] * (S + 1); g[0] = ONE / f[0]
    for n in range(1, S + 1):
        g[n] = -sum((f[i] * g[n - i] for i in range(1, n + 1)), ZERO) / f[0]
    return g


def tlog1p(u):
    res, p = [ZERO] * (S + 1), [ONE] + [ZERO] * S
    for n in range(1, S + 1):
        p = tmul(p, u); res = [res[i] + Fr((-1) ** (n + 1), n) * p[i] for i in range(S + 1)]
    return res


def tser(f, Dm):
    a = zeros(Dm); a[0] = f[:]
    return a


def main():
    for N in range(1, 8):
        prevK, prevF0, logsum, F = zeros(DZ), None, [ZERO] * (S + 1), None
        for k, F in ghost_steps(N, S):
            if k == 0:
                prevF0 = F[0][:]; continue
            r = N - k + 1
            inv0 = tinv(F[0])
            G = zeros(DZ)
            for d in range(min(DZ, N) + 1):
                G[d] = tmul(F[d], inv0)
            u = [row[:] for row in G]; u[0][0] -= ONE
            K = log1p(u)
            q = add(K, scal(-ONE, prevK))
            h = K[1][:]
            x = [ZERO, Fr(1, k)] + [ZERO] * (S - 1)
            xh = tmul(x, h)
            one_m_xh = [(ONE if n == 0 else ZERO) - xh[n] for n in range(S + 1)]
            assert tmul(prevF0, inv0) == one_m_xh, ("ratio", N, k)               # (2)
            logsum = [logsum[i] - tlog1p([-v for v in xh])[i] for i in range(S + 1)]
            Kz, Kzz = cut(dz(K), D), cut(dz(dz(K)), D)
            qD, qz = cut(q, D), cut(dz(q), D)
            zKz = zm(Kz)
            A = add(const(Fr(r - 1), D), zKz)
            T = tser(tmul(x, tinv(one_m_xh)), D)
            Kz_h = add(Kz, scal(-ONE, tser(h, D)))
            B = add(scal(Fr(r - 1), Kz_h), zm(add(Kz, Kzz, mul(Kz, Kz_h))))
            assert all(v == 0 for v in B[0]), ("B has a z^0 term", N, k)        # (3)
            assert q[1][0] == Fr(1, r), ("q10", N, k)                            # (3)
            em1 = expm1(qD)
            LHS = add(scal(Fr(r - 1), qD), zm(qz))
            zz = zeros(D); zz[1][0] = ONE
            RHS = add(zz, scal(-ONE, mul(zKz, qD)),
                      scal(-ONE, mul(A, add(em1, scal(-ONE, qD)))),
                      mul(mul(T, B), add(const(ONE, D), em1)))
            assert LHS == RHS, ("connected identity", N, k)                      # (1)
            prevK, prevF0 = K, F[0][:]
        u = F[0][:]; u[0] -= ONE
        assert logsum == tlog1p(u), ("step sum", N)                              # (4)
        print("N = %d: identity to z^%d t^%d at every step, ratio identity, q_{1,0} = 1/r, "
              "[z^0]B = 0, step sum = log F_{N,0}: OK" % (N, D, S))
    print("DONE: connected_identity.py finished, all checks passed.")


if __name__ == "__main__":
    main()
