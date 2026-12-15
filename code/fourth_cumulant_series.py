#!/usr/bin/env python3
"""fourth_cumulant_series.py

Independent numerical evaluation of K_p, p = 1..4, for the square exponential assignment.
It solves the triangular limit equation
    d_u L = log[(u - t h)(b + z + zP) / ((u - tP)(b + zP) - t z P)],   L(0,z,t) = 0,
with b = 1 - u, P = L_z, h = P(u,0,t), for all coefficients [z^d t^s] L with d >= 1,
d + s <= 4, and then evaluates
    K_p = p! * integral_0^1 [t^p] { -log(1 - t h(u,t)/u) } du .
The equation is used in the equivalent form
    d_u L = log(1 - t h/u) + log(1 + z(1+P)/b) - log(1 + zP/b - tP/u - tz(P^2+P)/(ub)).
No iterated integrals or multiple zeta values are used.

Method. On [0,1/2] every coefficient is a power series in u (320 terms); on [1/2,1) it is a
series sum c_{n,q} b^n (log b)^q in b = 1 - u, with n >= -10. Both are computed in
fixed-point integer arithmetic with scale 2^240 (about 72 decimal digits). Each new
coefficient is one integration of an expression in earlier ones, in the order of
increasing d+s and, for equal d+s, increasing s. The constant of integration on the
b-side is fixed by matching at u = 1/2. The two representations are compared at
u = 0.3 and u = 0.45. The final integral is the sum of the u-side integral over [0,1/2]
and the exact term-wise integral of the b-series over b in (0,1/2]; a negative power of b
in the final integrand would be reported as a failure.
Requires Python 3 and mpmath. Run time about three minutes.
"""
from mpmath import mp, mpf, log, nstr, zeta
mp.dps = 75
DEG = 4

# Fixed-point (scale 2^PB) integer series arithmetic with Kronecker-substitution convolution.
PB = 240
ONE = 1 << PB
N = 320
NEG = 10
QMAX = 14
TOL = 1 << (PB - 130)   # "zero" threshold, about 1e-39

def conv(a, b, outlen, offset=0):
    """c[k] = sum_{i+j=k+offset} a[i] b[j] >> PB, for k in range(outlen)."""
    ma = max((abs(x) for x in a), default=0); mb = max((abs(x) for x in b), default=0)
    if ma == 0 or mb == 0: return [0]*outlen
    S = ma.bit_length() + mb.bit_length() + max(len(a), len(b)).bit_length() + 3
    A = 0
    for x in reversed(a): A = (A << S) + x
    B = 0
    for x in reversed(b): B = (B << S) + x
    C = A*B
    out = []; half = 1 << (S-1); mask = (1 << S) - 1
    need = outlen + offset
    for k in range(need):
        c = C & mask
        if c >= half: c -= (1 << S)
        C = (C - c) >> S
        if k >= offset: out.append(c >> PB)
    return out

def fx(c):  # mpf or rational -> fixed
    return int(mp.nint(mpf(c)*ONE))
def tof(x): return mpf(x)/ONE

# ---------------- u-side: plain power series, list of N+1 ints -----------------
def u_zero(): return [0]*(N+1)
def u_add(a, b): return [x+y for x, y in zip(a, b)]
def u_scale(a, c):
    if isinstance(c, int): return [x*c for x in a]
    # c = (p, q) rational
    p, q = c; return [(x*p)//q for x in a]
def u_mul(a, b): return conv(a, b, N+1)
def u_divu(a):
    assert abs(a[0]) < TOL, ('division by u of nonvanishing series', tof(a[0]))
    return a[1:]+[0]
def u_divb(a):
    r = [0]*(N+1); s = 0
    for i in range(N+1):
        s += a[i]; r[i] = s
    return r
def u_int(a): return [0]+[a[i]//(i+1) for i in range(N)]
def u_one():
    r = u_zero(); r[0] = ONE; return r
def u_eval(a, x):
    s = mpf(0); p = mpf(1)
    for c in a:
        s += c*p; p *= x
    return s/ONE

# ---------------- b-side: dict q -> list over n=-NEG..N -------------------------
L_ = N+NEG+1
def b_zero(): return {}
def b_add(a, c):
    r = {q: v[:] for q, v in a.items()}
    for q, v in c.items():
        if q not in r: r[q] = [0]*L_
        r[q] = [x+y for x, y in zip(r[q], v)]
    return r
def b_scale(a, c):
    if isinstance(c, int): return {q: [x*c for x in v] for q, v in a.items()}
    p, qq = c; return {q: [(x*p)//qq for x in v] for q, v in a.items()}
def b_mul(a, c):
    r = {}
    for q1, v1 in a.items():
        for q2, v2 in c.items():
            q = q1+q2; assert q <= QMAX
            # index i <-> n=i-NEG ; product index n1+n2 = (i+j) - 2 NEG ; want n from -NEG: i+j = n+2NEG
            # check discarded very negative part
            full = conv(v1, v2, L_+NEG, 0)
            low, keep = full[:NEG], full[NEG:NEG+L_]
            assert all(abs(x) < TOL for x in low), 'NEG too small'
            if q in r: r[q] = [x+y for x, y in zip(r[q], keep)]
            else: r[q] = keep
    return r
def b_const(c):
    v = [0]*L_; v[NEG] = c if isinstance(c, int) else fx(c); return {0: v}
def b_one(): return b_const(ONE)
def b_inv_u():
    v = [0]*L_
    for n in range(N+1): v[n+NEG] = ONE
    return {0: v}
def b_divb(a):
    assert all(abs(v[0]) < TOL for v in a.values()), "NEG too small"
    return {q: v[1:]+[0] for q, v in a.items()}
def b_divu(a):  # multiply by 1/(1-b): cumulative sum over n
    r = {}
    for q, v in a.items():
        out = [0]*L_; s = 0
        for i in range(L_):
            s += v[i]; out[i] = s
        r[q] = out
    return r
def b_antideriv(a):
    r = {}
    def put(q, n, c):
        if q not in r: r[q] = [0]*L_
        if n+NEG < L_: r[q][n+NEG] += c
    for q in sorted(a):
        for i, c in enumerate(a[q]):
            if c == 0: continue
            n = i-NEG
            if n == -1:
                put(q+1, 0, c//(q+1)); continue
            coef_num, coef_den = c, (n+1)   # value c/(n+1)
            qq = q
            put(qq, n+1, coef_num//coef_den)
            while qq > 0:
                coef_num = -coef_num*qq; coef_den = coef_den*(n+1); qq -= 1
                put(qq, n+1, coef_num//coef_den)
    return r
def b_eval(a, x):
    s = mpf(0); lx = log(x)
    for q, v in a.items():
        p = x**(-NEG); t = mpf(0)
        for c in v:
            t += c*p; p *= x
        s += t*lx**q
    return s/ONE
def b_lowest(a):
    m = None; mq = 0
    for q, v in a.items():
        for i, c in enumerate(v):
            if abs(c) > TOL:
                n = i-NEG
                if m is None or n < m: m = n
                mq = max(mq, q)
                break
    return m, max([q for q, v in a.items() if any(abs(c) > TOL for c in v)] or [0])
def b_int_0_half(a):
    x = mpf(1)/2; lx = log(x); tot = mpf(0); bad = []
    for q, v in a.items():
        for i, c in enumerate(v):
            n = i-NEG
            if c == 0: continue
            if n < 0:
                if abs(c) > TOL: bad.append((n, q, tof(c)))
                continue
            J = x**(n+1)/(n+1)
            for qq in range(1, q+1):
                J = x**(n+1)*lx**qq/(n+1) - mpf(qq)/(n+1)*J
            tot += c*J
    return tot/ONE, bad

# ---------------- bivariate truncated series in (z,t), coefficient objects --------------
class Alg:
    def __init__(s, kind): s.kind = kind
    def zero(s): return u_zero() if s.kind == 'u' else b_zero()
    def one(s): return u_one() if s.kind == 'u' else b_one()
    def add(s, a, b): return u_add(a, b) if s.kind == 'u' else b_add(a, b)
    def scale(s, a, c): return u_scale(a, c) if s.kind == 'u' else b_scale(a, c)
    def mul(s, a, b): return u_mul(a, b) if s.kind == 'u' else b_mul(a, b)
    def divu(s, a): return u_divu(a) if s.kind == 'u' else b_divu(a)
    def divb(s, a): return u_divb(a) if s.kind == 'u' else b_divb(a)

def ser_mul(A, S1, S2):
    r = {}
    for (d1, s1), x in S1.items():
        for (d2, s2), y in S2.items():
            if d1+d2+s1+s2 > DEG: continue
            k = (d1+d2, s1+s2)
            p = A.mul(x, y)
            r[k] = A.add(r[k], p) if k in r else p
    return r
def ser_add(A, *Ss):
    r = {}
    for S in Ss:
        for k, v in S.items():
            r[k] = A.add(r[k], v) if k in r else v
    return r
def ser_scale(A, S, c): return {k: A.scale(v, c) for k, v in S.items()}
def ser_map(S, f): return {k: f(v) for k, v in S.items()}
def ser_shift(S, dz, dt): return {(d+dz, s+dt): v for (d, s), v in S.items()}
def ser_log1p(A, S):
    # log(1+S), S has no constant term
    r = {}; pw = {(0, 0): A.one()}
    for j in range(1, DEG+1):
        pw = ser_mul(A, pw, S)
        r = ser_add(A, r, ser_scale(A, pw, ((-1)**(j+1), j)))
    return r

def rhs(A, L):
    P = {(d-1, s): A.scale(v, d) for (d, s), v in L.items()}
    h = {k: v for k, v in P.items() if k[0] == 0}
    A1 = ser_scale(A, ser_shift(ser_map(h, A.divu), 0, 1), -1)
    onePlusP = ser_add(A, {(0, 0): A.one()}, P)
    A2 = ser_shift(ser_map(onePlusP, A.divb), 1, 0)
    PP = ser_add(A, ser_mul(A, P, P), P)
    A3 = ser_add(A, ser_shift(ser_map(P, A.divb), 1, 0),
                 ser_scale(A, ser_shift(ser_map(P, A.divu), 0, 1), -1),
                 ser_scale(A, ser_shift(ser_map(ser_map(PP, A.divu), A.divb), 1, 1), -1))
    return ser_add(A, ser_log1p(A, A1), ser_log1p(A, A2), ser_scale(A, ser_log1p(A, A3), -1))

def final_integrand(A, L, p):
    P = {(d-1, s): A.scale(v, d) for (d, s), v in L.items()}
    h = {k: v for k, v in P.items() if k[0] == 0}
    A1 = ser_scale(A, ser_shift(ser_map(h, A.divu), 0, 1), -1)
    G = ser_scale(A, ser_log1p(A, A1), -1)
    return G.get((0, p), A.zero())


def main():
    from math import factorial
    order = [(n-s, s) for n in range(1, DEG+1) for s in range(n)]
    U = Alg('u'); B = Alg('b')
    Lu, Lb = {}, {}
    half = mpf(1)/2
    ok = True
    for (d, s) in order:
        Ru = rhs(U, Lu).get((d, s), U.zero())
        Lu[(d, s)] = u_int(Ru)
        Rb = rhs(B, Lb).get((d, s), B.zero())
        G = b_antideriv(Rb)            # d/du = -d/db, so L = C - G(b)
        C = u_eval(Lu[(d, s)], half) + b_eval(G, half)
        Lb[(d, s)] = b_add(b_const(C), b_scale(G, -1))
        worst, mq = b_lowest(Lb[(d, s)])
        xx = mpf('0.3')
        mism = u_eval(Lu[(d, s)], xx) - b_eval(Lb[(d, s)], 1-xx)
        print('L_{%d,%d}: L(1/2) = %s, lowest power of b at u=1: %s, highest power of log b: %s, '
              'mismatch at u=0.3: %s' % (d, s, nstr(u_eval(Lu[(d, s)], half), 25), worst, mq, nstr(mism, 3)),
              flush=True)
        if worst is not None and worst < 1-d: ok = False; print('  FAIL: power of b below 1-d')
        if abs(mism) > mpf(10)**(-45): ok = False; print('  FAIL: representations disagree')
    Z = zeta
    ref = {1: Z(2),
           2: 4*Z(2)-4*Z(3),
           3: 24*Z(2)-48*Z(3)+18*Z(4)+48*Z(5)-24*Z(2)*Z(3),
           4: 24*(8*Z(2)-24*Z(3)+17*Z(4)+92*Z(5)-48*Z(2)*Z(3)+18*Z(3)**2-mpf(169)/6*Z(6)
                  -120*Z(7)+48*Z(2)*Z(5)+30*Z(3)*Z(4))}
    for p in (1, 2, 3, 4):
        Iu = final_integrand(U, Lu, p); Ib = final_integrand(B, Lb, p)
        left = u_eval(u_int(Iu), half)
        right, bad = b_int_0_half(Ib)
        if bad: ok = False; print('  FAIL: non-integrable terms at u=1:', bad)
        x = mpf('0.45')
        cont = u_eval(Iu, x) - b_eval(Ib, 1-x)
        if abs(cont) > mpf(10)**(-45): ok = False; print('  FAIL: integrand representations disagree')
        val = factorial(p)*(left+right)
        diff = val-ref[p]
        print('K_%d = %s   closed form %s   difference %s' % (p, nstr(val, 62), nstr(ref[p], 62), nstr(diff, 3)))
        if abs(diff) > mpf(10)**(-60): ok = False; print('  FAIL: difference above 1e-60')
    print('all checks passed' if ok else 'SOME CHECK FAILED')

if __name__ == '__main__':
    main()
