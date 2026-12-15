"""Checks for the low-order signs on large square assignments.

Usage:  python3 square_signs_check.py square_signs.out

1. Reads the boxes for beta_1..beta_6 (scale 10^80) and the determinant
   intervals (scale 10^160) printed by square_signs.js.
2. Closed forms: beta_1 = zeta(2), beta_2 = 2 zeta(2) - 2 zeta(3),
   beta_3 = K_3/6, beta_4 = K_4/24 (zeta values, 100 digits) must lie in the boxes.
3. A floating-point solution of the scaled limit equation
      dL/du = log[(u - t h)(b + z + zP) / ((u - tP)(b + zP) - t z P)],
      L(0) = 0, P = L_z, h = P(u,0,t), b = 1 - u,
   gives beta_p = int_0^1 [t^p]{-log(1 - t h/u)} du for p = 1..6; each value
   must be within TOL = 1e-7 of the box.  The method: Taylor series in u at 0
   (Picard iteration, no ordering of the coefficients assumed), summed on
   [0, 1/2]; then an ODE in s = -log(1-u) for M_{d,s} = (1-u)^{d-1} L_{d,s}.
4. The exact ghost recurrence for the N x N assignment (90-digit arithmetic)
   gives a_p(N) = kappa_p(C_N)/p!, p <= 6; the determinant
   a_{p-1} a_{p+1} - a_p^2 must be positive for p = 2..5 and N = 1..200.
"""
import json
import sys
import numpy as np
from scipy.integrate import solve_ivp
from mpmath import mp, mpf, zeta

TOL = 1e-7
SCALE = 10 ** 80

# ---------------------------------------------------------------- 1. boxes
out = json.load(open(sys.argv[1]))
boxes = [(int(a), int(b)) for a, b in out["boxes"]]
signs = out["signs"]

# ---------------------------------------------------------------- 2. closed forms
mp.dps = 100
z = zeta
closed = [
    z(2),
    2*z(2) - 2*z(3),
    (24*z(2) - 48*z(3) + 18*z(4) + 48*z(5) - 24*z(2)*z(3)) / 6,
    (8*z(2) - 24*z(3) + 17*z(4) + 92*z(5) - 48*z(2)*z(3) + 18*z(3)**2
     - mpf(169)/6*z(6) - 120*z(7) + 48*z(2)*z(5) + 30*z(3)*z(4)),
]
for p, c in enumerate(closed, 1):
    lo, hi = boxes[p-1]
    ok = lo <= c*SCALE <= hi
    print("closed form beta_%d = %s  in box: %s" % (p, mp.nstr(c, 25), ok))
    assert ok

# ---------------------------------------------------------------- 3. limit equation
DEG = 7
PMAX = 6


def badd(A, B):
    C = dict(A)
    for k, v in B.items():
        C[k] = C[k] + v if k in C else v
    return C


def bscale(A, c):
    return {k: v*c for k, v in A.items()}


def bmul(A, B, mul):
    C = {}
    for (d1, s1), x in A.items():
        for (d2, s2), y in B.items():
            if d1+d2+s1+s2 > DEG:
                continue
            k = (d1+d2, s1+s2)
            p = mul(x, y)
            C[k] = C[k] + p if k in C else p
    return C


def blog1p(X, mul):
    out, pw = {}, None
    for j in range(1, DEG+1):
        pw = X if pw is None else bmul(pw, X, mul)
        out = badd(out, bscale(pw, (1.0 if j % 2 else -1.0)/j))
    return out


def rhs(P, Pu, Pb, Pub, one, binv, mul):
    """log(1 - t h/u) + log(1 + z(1+P)/b) - log[(1 - tP/u)(1 + zP/b) - tzP/(ub)]."""
    hu = {k: v for k, v in Pu.items() if k[0] == 0}
    T1 = blog1p({(d, s+1): -v for (d, s), v in hu.items()}, mul)
    X2 = badd({(1, 0): binv}, {(d+1, s): v for (d, s), v in Pb.items() if d+s+1 <= DEG})
    T2 = blog1p(X2, mul)
    A = badd({(0, 0): one}, {(d, s+1): -v for (d, s), v in Pu.items()})
    Bz = badd({(0, 0): one}, {(d+1, s): v for (d, s), v in Pb.items()})
    X3 = bmul(A, Bz, mul)
    X3 = badd(X3, {(d+1, s+1): -v for (d, s), v in Pub.items() if d+s+2 <= DEG})
    X3[(0, 0)] = X3[(0, 0)] - one
    T3 = blog1p(X3, mul)
    return badd(badd(T1, T2), bscale(T3, -1.0)), hu


def taylor_stage(M):
    mul = lambda x, y: np.convolve(x, y)[:M]
    one = np.zeros(M); one[0] = 1.0
    geo = np.ones(M)                                  # 1/(1-u)

    def down(a):                                      # a/u, a(0) = 0
        assert a[0] == 0.0
        r = np.zeros(M); r[:-1] = a[1:]; return r

    def integ(a):
        r = np.zeros(M); r[1:] = a[:-1] / np.arange(1, M); return r
    L = {}
    for it in range(60):
        P = {(d-1, s): v*d for (d, s), v in L.items()}
        Pu = {k: down(v) for k, v in P.items()}
        Pb = {k: mul(v, geo) for k, v in P.items()}
        Pub = {k: mul(v, geo) for k, v in Pu.items()}
        R, hu = rhs(P, Pu, Pb, Pub, one, geo, mul)
        assert all(np.max(np.abs(v)) == 0.0 for k, v in R.items() if k[0] == 0)
        Lnew = {k: integ(v) for k, v in R.items() if k[0] >= 1}
        same = set(Lnew) == set(L) and all(np.array_equal(Lnew[k], L[k]) for k in L)
        L = Lnew
        if same:
            break
    else:
        raise AssertionError("Picard iteration did not settle")
    P = {(d-1, s): v*d for (d, s), v in L.items()}
    hu = {(0, s): down(v) for (d, s), v in P.items() if d == 0}
    G = bscale(blog1p({(d, s+1): -v for (d, s), v in hu.items()}, mul), -1.0)
    half = 0.5 ** np.arange(M)
    bhalf = [float(np.dot(integ(G[(0, p)]), half)) for p in range(1, PMAX+1)]
    Lhalf = {k: float(np.dot(v, half)) for k, v in L.items()}
    return Lhalf, bhalf


def scaled_field(u, Mv):
    mul = lambda x, y: x*y
    P = {(d-1, s): v*d for (d, s), v in Mv.items()}      # variable z' = z/(1-u)
    Pu = {k: v/u for k, v in P.items()}
    R, hu = rhs(P, Pu, P, Pu, 1.0, 1.0, mul)
    dM = {k: R.get(k, 0.0) - (k[0]-1)*Mv[k] for k in Mv}
    G = bscale(blog1p({(d, s+1): -v for (d, s), v in hu.items()}, mul), -1.0)
    return dM, [G.get((0, p), 0.0) for p in range(1, PMAX+1)]


Lhalf, bhalf = taylor_stage(60)
keys = sorted(Lhalf)
y0 = [Lhalf[k] * 0.5**(k[0]-1) for k in keys] + [0.0]*PMAX


def field(s, y):
    u = 1.0 - np.exp(-s)
    dM, G = scaled_field(u, dict(zip(keys, y[:len(keys)])))
    return [dM[k] for k in keys] + [np.exp(-s)*g for g in G]


sol = solve_ivp(field, (np.log(2.0), 38.0), y0, method="DOP853", rtol=1e-9, atol=1e-18)
assert sol.success
ode = [bhalf[p] + sol.y[len(keys)+p, -1] for p in range(PMAX)]
for p in range(1, PMAX+1):
    lo, hi = boxes[p-1]
    mid = float((lo + hi) / 2 / SCALE)
    ok = abs(ode[p-1] - mid) < TOL
    print("limit equation beta_%d = %.12f  box midpoint %.15f  |diff| = %.1e < %.0e: %s"
          % (p, ode[p-1], mid, abs(ode[p-1] - mid), TOL, ok))
    assert ok
D = [ode[p-2]*ode[p] - ode[p-1]**2 for p in range(2, 6)]
for (p, lo, hi), d in zip(signs, D):
    print("Delta_%d: program interval [%s, %s], limit equation %.10f"
          % (p, mp.nstr(mpf(int(lo))/SCALE**2, 14), mp.nstr(mpf(int(hi))/SCALE**2, 14), d))
    assert int(lo) > 0 and abs(d - float(mpf(int(lo))/SCALE**2)) < 1e-6

# ---------------------------------------------------------------- 4. finite N
mp.dps = 90


def raw(n, order):
    Z = mpf(0)
    old = [[Z]*(order+1) for _ in range(order+2)]
    old[0][0] = mpf(1)
    for k in range(1, n+1):
        new = [[Z]*(order+1) for _ in range(order+2)]
        for d in range(min(k, order), 0, -1):
            r = n - k + d
            for j in range(order - d + 1):
                v = old[d-1][j]/r + old[d][j]
                if j:
                    v += ((d+1)*new[d+1][j-1] + d*new[d][j-1]/r)/k
                new[d][j] = v
        new[0][0] = mpf(1)
        for j in range(1, order+1):
            new[0][j] = old[0][j] + new[1][j-1]/k
        old = new
    return old[0]


def logs(m):
    L = [mpf(0)]*len(m)
    for p in range(1, len(m)):
        L[p] = m[p] - sum(j*L[j]*m[p-j] for j in range(1, p))/p
    return L


a3 = logs(raw(3, 6))
assert abs(a3[2]*2 - mpf(73)/144) < mpf(10)**-80          # kappa_2(C_3) = 73/144
assert abs(a3[1] - (1 + mpf(1)/4 + mpf(1)/9)) < mpf(10)**-80
smallest = {p: None for p in range(2, 6)}
for n in range(1, 201):
    a = logs(raw(n, 6))
    for p in range(2, 6):
        dp = a[p-1]*a[p+1] - a[p]**2
        assert dp > 0, (n, p)
        s = n**(2*p-2)*dp
        if smallest[p] is None or s < smallest[p][1]:
            smallest[p] = (n, s)
    if n == 200:
        print("N = 200: N^(p-1) a_p =", " ".join(mp.nstr(n**(p-1)*a[p], 10) for p in range(1, 7)))
        print("N = 200: N^(2p-2) D_p =", " ".join(mp.nstr(n**(2*p-2)*(a[p-1]*a[p+1]-a[p]**2), 10)
                                             for p in range(2, 6)))
print("a_{p-1}a_{p+1} - a_p^2 > 0 for p = 2..5 and N = 1..200")
print("all checks passed")
