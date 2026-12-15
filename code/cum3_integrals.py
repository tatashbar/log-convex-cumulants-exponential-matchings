#!/usr/bin/env python3
"""cum3_integrals.py -- the integrals of the third-cumulant limit, to 40 digits.

Notation: L(x) = -log(1-x), l(x) = -log(x); single integrals over (0,1).
Checks each integral, computed by tanh-sinh quadrature (mpmath, 40 digits, interval split
at 1/2), against its closed form; I_2 and B_0 are also computed as genuine double
integrals at 20 digits.  Checks zeta(3,1) = zeta(4)/4 and zeta(4,1) = 2 zeta(5) - zeta(2) zeta(3),
with zeta(s,t) = sum_{m>n>=1} m^-s n^-t computed from the representation
zeta(s,1) = (1/Gamma(s)) int_0^1 l^{s-1} L/(1-x) dx, and the total constant K.

Run time: about 10 seconds.
"""
from mpmath import mp, mpf, quad, log, zeta, polylog, gamma

mp.dps = 40
L = lambda x: -log(1 - x)
l = lambda x: -log(x)
Q = lambda f: quad(f, [0, mpf(1) / 2, 1])
z2, z3, z4, z5 = zeta(2), zeta(3), zeta(4), zeta(5)
z31 = Q(lambda x: l(x) ** 2 * L(x) / (1 - x)) / gamma(3)
z41 = Q(lambda x: l(x) ** 3 * L(x) / (1 - x)) / gamma(4)
A3c = -2 * z2 + 4 * z3
K = 24 * z2 - 48 * z3 + 18 * z4 + 48 * z5 - 24 * z2 * z3

I1 = Q(lambda x: L(x) ** 3 / x ** 3)
I2 = Q(lambda x: L(x) ** 2 / x ** 2 + l(x) * L(x) / (x * (1 - x)))
A3 = Q(lambda x: l(x) * L(x) ** 2 / x ** 2)
I3 = Q(lambda x: l(x) * L(x) ** 2 / (x ** 2 * (1 - x)))
I4 = Q(lambda x: l(x) ** 2 * L(x) ** 2 / (x ** 2 * (1 - x)))
B0 = Q(lambda z: l(z) * (polylog(2, z) + L(z) ** 2 / 2) / (z * (1 - z)))
Dl = Q(lambda x: l(x) ** 2 * (L(x) ** 2 + 2 * L(x)) / (x * (1 - x) ** 2))

rows = [
    ("I1 = int L^3/x^3 = 3(z2+z3)", I1, 3 * (z2 + z3)),
    ("I2 = 2(z2+z3)", I2, 2 * (z2 + z3)),
    ("int L^2/x^2 = 2 z2", Q(lambda x: L(x) ** 2 / x ** 2), 2 * z2),
    ("int lL/(x(1-x)) = 2 z3", Q(lambda x: l(x) * L(x) / (x * (1 - x))), 2 * z3),
    ("A3 = int lL^2/x^2 = -2z2+4z3", A3, A3c),
    ("P1 = int lL^2/x = 2 zeta(3,1)", Q(lambda x: l(x) * L(x) ** 2 / x), 2 * z31),
    ("P2 = int l^2L/x = 2 z4", Q(lambda x: l(x) ** 2 * L(x) / x), 2 * z4),
    ("P3 = int l^2L^2/x = 4 zeta(4,1)", Q(lambda x: l(x) ** 2 * L(x) ** 2 / x), 4 * z41),
    ("I3 = A3 + 5/2 z4", I3, A3c + mpf(5) / 2 * z4),
    ("int l^2L^2/x^2 = -2A3 + 5 z4", Q(lambda x: l(x) ** 2 * L(x) ** 2 / x ** 2), -2 * A3c + 5 * z4),
    ("I4 = -2A3 + 5z4 + 8 zeta(4,1)", I4, -2 * A3c + 5 * z4 + 8 * (2 * z5 - z2 * z3)),
    ("layer integral = I4 + 2 I3", Dl, I4 + 2 * I3),
    ("int l Li2/z = z4", Q(lambda z: l(z) * polylog(2, z) / z), z4),
    ("int l Li2/(1-z) = z2^2/2 - z4/2", Q(lambda z: l(z) * polylog(2, z) / (1 - z)), z2 ** 2 / 2 - z4 / 2),
    ("B0 = 3 z4", B0, 3 * z4),
    ("zeta(3,1) = z4/4", z31, z4 / 4),
    ("zeta(4,1) = 2z5 - z2 z3", z41, 2 * z5 - z2 * z3),
    ("z2^2 = 5/2 z4", z2 ** 2, mpf(5) / 2 * z4),
    ("4 I1 - 6 I2 = 0", 4 * I1 - 6 * I2, mpf(0)),
    ("3 I4 - 6 I3 + 6 B0 = K", 3 * I4 - 6 * I3 + 6 * B0, K),
]
ok = True
for name, v, c in rows:
    diff = abs(v - c)
    ok = ok and diff < mpf(10) ** -35
    print(f"{name:34s} {mp.nstr(v, 32):>38s}   |diff| = {mp.nstr(diff, 3)}")

mp.dps = 20
I2d = quad(lambda x: L(x) / x ** 2 * quad(lambda s: l(s) / (1 - s) ** 2, [0, x]), [0, 0.5, 1])
B0d = quad(lambda z: quad(lambda x: L(x) / (x * (1 - x)), [0, z]) * l(z) / (z * (1 - z)), [0, 0.5, 1])
for name, v, c in [("I2 as a double integral", I2d, 2 * (z2 + z3)), ("B0 as a double integral", B0d, 3 * z4)]:
    diff = abs(v - c)
    ok = ok and diff < mpf(10) ** -16
    print(f"{name:34s} {mp.nstr(v, 18):>38s}   |diff| = {mp.nstr(diff, 3)}")
mp.dps = 40
print("K =", mp.nstr(K, 30))
print("integrals and identities: " + ("all passed" if ok else "FAILED"))
