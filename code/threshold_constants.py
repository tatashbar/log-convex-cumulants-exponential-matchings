"""Exact checks of the numerical constants in the proof of Theorem 3
(every size in elongated rectangles). Standard library only.

1. The rational bounds (17/16)(51J/16)^J used for p^3 r^-(p-1) and p^4 r^-(p-1).
2. The maxima of p^3 r^-(p-1) / k^3 and p^4 r^-(p-1) / k^4 over integers p >= 2,
   computed exactly for 2 <= k <= 60 (r = 1 + 1/(8k)); beyond the maximizing p
   the sequence decreases, which is checked exactly up to the stopping point.
3. The schedule constant: 2 * 6 * 324 = 3888 <= 6000 and 9 e^(17/32) < 18.
4. The margins in the three cases: 0.48, 0.48, 0.0096 and 0.864.
"""
from fractions import Fraction as F
import math

# 1. rational upper bounds
b3 = F(17, 16) * (F(51 * 3, 16)) ** 3
b4 = F(17, 16) * (F(51 * 4, 16)) ** 4
assert b3 < 930 <= 1000 and b4 < 28079 <= 30000
print(f"(17/16)(153/16)^3 = {float(b3):.4f} < 930 <= 1000;  (17/16)(51/4)^4 = {float(b4):.4f} < 28079 <= 30000")
# e >= 8/3 and log(1+u) >= u/(1+u) are used analytically; check e > 8/3 with an exact series lower bound
e_low = sum(F(1, math.factorial(n)) for n in range(12))
assert e_low > F(8, 3)

# 2. exact maxima over integer p
def max_ratio(k, J):
    r = 1 + F(1, 8 * k)
    best, bestp = F(0), None
    p = 2
    val = F(p) ** J / r ** (p - 1)
    while True:
        if val > best:
            best, bestp = val, p
        nxt = F(p + 1) ** J / r ** p
        # ratio nxt/val = ((p+1)/p)^J / r, decreasing in p; once < 1 it stays < 1
        if nxt < val and F(p + 1, p) ** J < r:
            break
        p += 1
        val = nxt
    return best / F(k) ** J, bestp

worst3 = worst4 = F(0)
for k in range(2, 61):
    m3, p3 = max_ratio(k, 3)
    m4, p4 = max_ratio(k, 4)
    assert m3 <= 1000 and m4 <= 30000
    worst3, worst4 = max(worst3, m3), max(worst4, m4)
    if k in (2, 3, 4, 10, 30, 60):
        print(f"k={k}: max_p p^3 r^-(p-1)/k^3 = {float(m3):.2f} (p={p3});  max_p p^4 r^-(p-1)/k^4 = {float(m4):.1f} (p={p4})")
print(f"largest over 2<=k<=60: {float(worst3):.2f} <= 1000 and {float(worst4):.1f} <= 30000")

# 3. schedule constant
assert 2 * 6 * 324 == 3888 <= 6000
# 9 e^(17/32) < 18 iff e^(17/32) < 2 iff 17/32 < log 2; check e^(17/32) < 1.72 by an exact series upper bound
x = F(17, 32)
partial = sum(x ** n / math.factorial(n) for n in range(10))
tail = x ** 10 / math.factorial(10) * 2  # geometric bound of the remainder, x < 1
assert partial + tail < F(172, 100) and 9 * F(172, 100) < 18
print("2*6*324 = 3888 <= 6000;  e^(17/32) < 1.72, so 9 e^(17/32) < 18")

# 4. margins: eta = 12000 k^3 / m
m_i = F(12000) * 12000 / (3 * 10 ** 8)          # 12000 eta k^3 with m = 3e8 k^6
m_iii = F(12000) * 12000 / (3 * 10 ** 8)        # 12000 eta k^2 with n = k, m = 3e8 k^5
eta_ii = F(12000, 6 * 10 ** 10)                 # eta (b+1) k^2 with m = 6e10 (b+1) k^5
m_ii_a = 48000 * eta_ii                          # bound for 48000 eta k^2 (b >= 0)
m_ii_b = 4320000 * eta_ii
assert 64 * F(9, 4) == 144 and 144 * 30000 == 4320000 and 12 * 1000 * 4 == 48000
assert m_i == F(12, 25) and m_iii == F(12, 25) and m_ii_a == F(12, 1250) and m_ii_b == F(108, 125)
assert max(m_i, m_iii, m_ii_a, m_ii_b) < 1
print(f"margins: case (i) {float(m_i)}, case (iii) {float(m_iii)}, case (ii) {float(m_ii_a)} and {float(m_ii_b)}")
print("all checks passed")
