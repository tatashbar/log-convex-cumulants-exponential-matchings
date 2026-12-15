"""Exact checks of the ordered-opening recurrence and of the stopped-clock law (Section 8).

Part A (exact rational arithmetic, fractions.Fraction):
  for each (k,m,n) in a range that includes m=k, n=k, m=n, m<n and m>n,
  and for several rational values of t (negative, zero, positive below the
  first pole) it compares
   (1) F from Waestlund's triangular recurrence [W26, Eq. (41)] (L_{k,k}),
   (2) F from the ghost recurrence [W26, Eq. (9), Theorem 8], Psi_0(0),
   (3) f_1(1) from the backward clock recurrence,
   (4) p_0 F_0 sum_d P_{k+1}(d) from the forward recurrence (n > k),
   (5) the table identity t^r Psi_i(r) = C(n-i+r, r) nabla^r f_i(r),
       for all 0 <= r <= i <= k (Lemma clk:table),
   (6) the ordered-gap transfer f_i(r) = sum_h W_i(r,h) f_{i+1}(h+1).
  It also compares the Taylor coefficients of (1) and (3) up to order 10.
Part B (sympy, optional, slow): the identity L_{k,k} = f_1(1) with m, n, t
  symbolic for k <= KSYM (default 5).
Usage: python clock_recurrence_check.py [KSYM]
"""
import sys
from fractions import Fraction as Q
from math import comb


# ---------- Part A -------------------------------------------------------
def wastlund41(k, m, n, t):
    """L_{k,k} from [W26, Eq. (41)], conventions of Section 3.1 of the paper."""
    L = {(0, 0): Q(1)}
    for i in range(1, k + 1):
        for j in range(0, i + 1):
            Ni, Aj = n - k + i, m - j
            if j < i:
                s = L.get((i - 1, j), 0) / Aj
                s += Q((i - j + 1)) * t / Ni * L.get((i, j - 1), 0)
                s += L.get((i - 1, j - 1), 0)
                L[(i, j)] = s / (1 - Q(i - j) * t / (Aj * Ni))
            else:  # diagonal: prefactor 1, last two terms
                L[(i, j)] = t / Ni * L.get((i, j - 1), 0) + L.get((i - 1, j - 1), 0)
    return L[(k, k)]


def ghost_psi(k, m, n, t):
    """Psi_i(r) = F^{(r)}_{k-i+r, m, n-i+r}(t) from [W26, Eq. (9), Thm 8]."""
    a = m - k
    P = {}
    for i in range(k, -1, -1):
        if i == k:
            P[(k, 0)] = Q(1)
        else:
            P[(i, 0)] = t / (n - i) * P[(i + 1, 1)] + P[(i + 1, 0)]
        for r in range(1, i + 1):
            s = P[(i, r - 1)] / (a + i)
            if i < k:
                s += Q(r + 1) * t / (n - i + r) * P.get((i + 1, r + 1), 0) + P[(i + 1, r)]
            P[(i, r)] = s / (1 - Q(r) * t / ((a + i) * (n - i + r)))
    return P


def clock_f(k, m, n, t):
    """Backward clock recurrence; f[(i,r)], 0 <= r <= i <= k+1."""
    a = m - k
    f = {(k + 1, r): Q(1) for r in range(0, k + 2)}
    for i in range(k, -1, -1):
        lam = n - i
        f[(i, 0)] = f[(i + 1, 1)]
        q = 1 - t / (a + i) if a + i > 0 else None  # a+i = 0 only when i = 0
        for r in range(1, i + 1):
            f[(i, r)] = (r * f[(i, r - 1)] + lam * f[(i + 1, r + 1)]) / (lam + r * q)
    return f


def forward(k, m, n, t):
    """p0 F0 * sum_d P_{k+1}(d), forward rows, n > k."""
    a = m - k
    P = {0: Q(1)}  # row i = 1: P_1(0) = 1
    pref = Q(1)
    for i in range(1, k + 1):
        tau = t / (a + i)
        new = {}
        for d in range(0, i + 1):
            D = (n - d) - (i - d) * tau
            new[d] = ((n - i * tau) * P.get(d, 0) + (i - d + 1) * new.get(d - 1, 0)) / D
        P = new
        pref *= Q(n - i, n) / (1 - i * tau / n)
    return pref * sum(P.values())


def nabla(f, i, r):
    return sum((-1) ** j * comb(r, j) * f[(i, r - j)] for j in range(r + 1))


def transfer_check(k, m, n, t, f):
    a = m - k
    for i in range(1, k + 1):
        lam = n - i
        if lam == 0:
            continue
        q = 1 - t / (a + i)
        for r in range(0, i + 1):
            s = 0
            for h in range(0, r + 1):
                den = Q(1)
                for d in range(h, r + 1):
                    den *= lam + d * q
                fact = Q(1)
                for u in range(h + 1, r + 1):
                    fact *= u
                s += fact * lam / den * f[(i + 1, h + 1)]
            if s != f[(i, r)]:
                return False
    return True


def series(k, m, n, J, which):
    """Taylor coefficients up to t^J by power series arithmetic."""
    def mul(x, y):
        return [sum(x[p] * y[s - p] for p in range(s + 1)) for s in range(J + 1)]

    def inv(x):
        y = [Q(0)] * (J + 1)
        y[0] = 1 / x[0]
        for s in range(1, J + 1):
            y[s] = -sum(x[p] * y[s - p] for p in range(1, s + 1)) / x[0]
        return y

    def const(c):
        return [Q(c)] + [Q(0)] * J

    T = [Q(0), Q(1)] + [Q(0)] * (J - 1)

    def lin(c0, c1):  # c0 + c1 t
        return [Q(c0), Q(c1)] + [Q(0)] * (J - 1)

    def add(*xs):
        return [sum(v) for v in zip(*xs)]

    zero = const(0)
    if which == 'L':
        L = {(0, 0): const(1)}
        for i in range(1, k + 1):
            for j in range(0, i + 1):
                Ni, Aj = n - k + i, m - j
                if j < i:
                    s = add([v / Aj for v in L.get((i - 1, j), zero)],
                            mul(lin(0, Q(i - j + 1, Ni)), L.get((i, j - 1), zero)),
                            L.get((i - 1, j - 1), zero))
                    L[(i, j)] = mul(s, inv(lin(1, -Q(i - j, Aj * Ni))))
                else:
                    L[(i, j)] = add(mul(lin(0, Q(1, Ni)), L.get((i, j - 1), zero)),
                                    L.get((i - 1, j - 1), zero))
        return L[(k, k)]
    a = m - k
    f = {(k + 1, r): const(1) for r in range(k + 2)}
    for i in range(k, -1, -1):
        lam = n - i
        f[(i, 0)] = f[(i + 1, 1)]
        for r in range(1, i + 1):
            num = add([v * r for v in f[(i, r - 1)]], [v * lam for v in f[(i + 1, r + 1)]])
            f[(i, r)] = mul(num, inv(lin(lam + r, -Q(r, a + i))))
    return f[(1, 1)]


def partA():
    cases = []
    for k in range(1, 7):
        for m in range(k, k + 5):
            for n in range(k, k + 5):
                cases.append((k, m, n))
    cases += [(2, 2, 40), (3, 3, 30), (4, 30, 4), (5, 5, 5), (6, 6, 6), (7, 7, 9), (7, 12, 7), (8, 8, 8)]
    ntests = 0
    for (k, m, n) in cases:
        R = Q(m * n, k)
        for t in [Q(-3), Q(-1, 2), Q(0), Q(1, 3), R * Q(1, 2), R * Q(9, 10), Q(-7, 3) * R]:
            Lw = wastlund41(k, m, n, t)
            P = ghost_psi(k, m, n, t)
            f = clock_f(k, m, n, t)
            assert Lw == P[(0, 0)], ('41 vs 9', k, m, n, t)
            assert Lw == f[(1, 1)] == f[(0, 0)], ('41 vs clock', k, m, n, t)
            if n > k:
                assert forward(k, m, n, t) == Lw, ('forward', k, m, n, t)
            if t != 0:
                for i in range(0, k + 1):
                    for r in range(0, i + 1):
                        assert t ** r * P[(i, r)] == comb(n - i + r, r) * nabla(f, i, r), ('table', k, m, n, t, i, r)
            assert transfer_check(k, m, n, t, f), ('transfer', k, m, n, t)
            ntests += 1
        if k <= 5:
            assert series(k, m, n, 10, 'L') == series(k, m, n, 10, 'f'), ('series', k, m, n)
    print('Part A: %d (k,m,n) cases, %d exact point tests passed (L41 = ghost = clock = forward, table identity, transfer); '
          'Taylor coefficients to order 10 agree for k <= 5.' % (len(cases), ntests))


# ---------- Part B -------------------------------------------------------
def partB(KSYM):
    from sympy import symbols, QQ
    from sympy.polys.fields import field
    K, t, m, n = field('t,m,n', QQ)
    for k in range(1, KSYM + 1):
        # Waestlund Eq. (41)
        L = {(0, 0): K(1)}
        for i in range(1, k + 1):
            for j in range(0, i + 1):
                Ni, Aj = n - k + i, m - j
                if j < i:
                    s = L.get((i - 1, j), K(0)) / Aj + (i - j + 1) * t / Ni * L.get((i, j - 1), K(0)) + L.get((i - 1, j - 1), K(0))
                    L[(i, j)] = s * Aj * Ni / (Aj * Ni - (i - j) * t)
                else:
                    L[(i, j)] = t / Ni * L.get((i, j - 1), K(0)) + L.get((i - 1, j - 1), K(0))
        # clock
        a = m - k
        f = {(k + 1, r): K(1) for r in range(k + 2)}
        for i in range(k, 0, -1):
            lam = n - i
            f[(i, 0)] = f[(i + 1, 1)]
            for r in range(1, i + 1):
                f[(i, r)] = (r * f[(i, r - 1)] + lam * f[(i + 1, r + 1)]) * (a + i) / ((lam + r) * (a + i) - r * t)
        ok = (L[(k, k)] - f[(1, 1)]) == 0
        print('Part B: k=%d, m,n,t symbolic: L_{k,k} = f_1(1): %s' % (k, ok))
        assert ok


if __name__ == '__main__':
    partA()
    partB(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
