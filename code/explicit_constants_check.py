"""Outward-rounded check of the numerical constants used in Section 8 (mpmath interval arithmetic),
exact checks of the elementary parameter inequalities, and a floating-point check of the coefficient bound.
"""
import sys, math
from fractions import Fraction as Fr
from mpmath import iv, mp
iv.dps = 40


def S(x):
    x = iv.mpf(x)
    return 4 * (iv.exp(iv.mpf('3.5') * x) - 1) + 63 * x * iv.exp(7 * x)


def ok(name, cond):
    print(("PASS " if cond else "FAIL ") + name)
    if not cond:
        sys.exit(1)


# 2. Circle |z| = 1+1/(8k), n >= 1000 k^2, k >= 2 (so n >= 4000): theta = 1/(1 - 1/16 - 2/4000)
x2 = iv.mpf(1) / 1000
th2 = 1 / (1 - iv.mpf(1) / 16 - iv.mpf(2) / 4000)
val2 = th2 * (iv.exp(S(x2)) - 1)
print("large circle, x = 1/1000: theta =", th2, " theta(e^S-1) =", val2)
ok("theta (e^{S(.001)} - 1) <= 0.086", val2.b <= 0.086)
lg = iv.mpf("0.086") / (1 - iv.mpf("0.086"))
print("0.086/(1-0.086) =", lg)
ok("-log(1-86x) <= 86x/(1-0.086) <= 100x for x <= .001", lg.b <= 0.1)

# 3. p^3 r^{-(p-1)} <= 1000 k^3 for k >= 2, r = 1+1/(8k): exact brute force for k <= 60 over the relevant p range
worst = 0
for k in range(2, 61):
    r = Fr(8 * k + 1, 8 * k)
    best = Fr(0)
    rp = Fr(1)  # r^{p-1}
    for p in range(2, 40 * k):
        if p > 2:
            rp *= r
        val = Fr(p ** 3) / rp
        if val > best:
            best = val
    worst = max(worst, float(best / k ** 3))
print("max over k<=60 of max_p p^3 r^{-(p-1)} / k^3 =", worst)
ok("p^3 r^{-(p-1)} <= 1000 k^3 (k <= 60, brute force; all k by the analytic proof)", worst <= 1000)
c = iv.mpf(17) / 16 * (iv.mpf(3) * 17 / (2 * iv.e)) ** 3
print("analytic bound (17/16)(51/(2e))^3 =", c)
ok("(17/16)(51 k/(2e))^3 <= 1000 k^3", c.b <= 1000)

# 4. Elementary parameter inequalities (exact, over a grid incl. extremes)
bad = 0
for k in range(2, 41):
    for m in sorted(set([k, k + 1, k + 2, 2 * k, 3 * k, 10 * k, 100 * k, 10 ** 6])):
        a = m - k
        h = Fr(k * a, 4 * m)
        for i in range(1, k + 1):
            gam = Fr(m * i, k * (a + i))
            if not (0 < gam <= 1): bad += 1
            if i >= 2 and (h + 1) * gam / i > Fr(3, 4): bad += 1
            if i == 1 and (h + 1) * gam > 1: bad += 1
            if Fr(a + i + 1, m) / (i + h + 1) > Fr(4, k): bad += 1
        if k + h + 1 > Fr(7 * k, 4): bad += 1
ok("gamma in (0,1], (h+1)gamma_i/i <= 3/4 (i>=2), (h+1)gamma_1 <= 1, (a+i+1)/(m(i+h+1)) <= 4/k, L <= 7k/4", bad == 0)
# pole location: (1-1/n)/(1-1/k) >= 1 + 1/(2k) > r for n >= 2k
bad = 0
for k in range(2, 200):
    for n in [2 * k, 128 * k * k]:
        if Fr(n - 1, n) / Fr(k - 1, k) <= Fr(8 * k + 1, 8 * k): bad += 1
ok("positive-deficit poles outside |z| <= 1+1/(8k)", bad == 0)
# rho-bound: (rho + k/n)/(1+rho) <= 2/3 for rho <= 17/16, n >= 128 k^2
ok("d rho_i <= 2/3", (Fr(17, 16) + Fr(1, 256)) / (1 + Fr(17, 16)) <= Fr(2, 3))
ok("(3/4)(17/16) + 7/1024 < 1 (contraction for i>=2 on the larger circle)", Fr(3, 4) * Fr(17, 16) + Fr(7, 1024) < 1)
# final arithmetic
ok("6*100*1000 k^5/n <= 0.6 at n = 10^6 k^5", Fr(6 * 100 * 1000, 10 ** 6) <= Fr(3, 5))
ok("800 k^3/n <= 0.8 at n = 1000 k^3", Fr(800, 1000) < 1)

# 5. Floating point: |[z^p] log G| r^p <= 100 x (Cauchy coefficients by FFT on |z| = r)
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__))
from operator_norm_bounds_check import G_direct
worst = 0
for k in [2, 3, 5, 8]:
    n = 1000 * k * k
    r = 1 + 1 / (8 * k)
    for m in [k, 2 * k, int(math.sqrt(n)), n]:
        N = 1024
        zs = r * np.exp(2j * np.pi * np.arange(N) / N)
        lg = np.log(np.array([G_direct(k, m, n, z) for z in zs]))
        coef = np.fft.fft(lg) / N  # coef[p] = [z^p] log G * r^p
        x = k * k / n
        worst = max(worst, np.abs(coef[1:N // 2]).max() / x)
print("max_p |[z^p]log G| r^p / x =", worst, "(bound 100)")
ok("coefficient bound holds numerically", worst <= 100)
print("all checks passed")
