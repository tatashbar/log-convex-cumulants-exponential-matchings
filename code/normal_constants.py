"""normal_constants.py

Constants of the first Edgeworth term for the minimum cost C_N of a perfect
matching in K_{N,N} with independent Exp(1) costs.

  v   = 4 zeta(2) - 4 zeta(3)                      (limit of N Var C_N)
  K_3 = 24 z(2) - 48 z(3) + 18 z(4) + 48 z(5) - 24 z(2) z(3)
                                                    (limit of N^2 kappa_3(C_N))
  a   = K_3 / v^(3/2)                              (limit of sqrt(N) kappa_3(Z_N))
  a phi(0)/6, (2/3) a phi(1)                       (limits of sqrt(N) d_K, sqrt(N) W_1)

It also checks the two calculus facts used:
  sup_y |(1 - y^2) phi(y)| = phi(0)   and   int |1 - y^2| phi(y) dy = 4 phi(1).

Requires mpmath.  Usage: python3 normal_constants.py
"""
from mpmath import mp, zeta, sqrt, pi, exp, quad, inf, diff, mpf, findroot

mp.dps = 30
z = zeta
phi = lambda y: exp(-y * y / 2) / sqrt(2 * pi)

v = 4 * z(2) - 4 * z(3)
K3 = 24 * z(2) - 48 * z(3) + 18 * z(4) + 48 * z(5) - 24 * z(2) * z(3)
a = K3 / v ** mpf(1.5)
print("v   =", v)
print("K_3 =", K3)
print("a   =", a)
print("a*phi(0)/6     =", a * phi(0) / 6)
print("(2/3)*a*phi(1) =", 2 * a * phi(1) / 3)

f = lambda y: (1 - y * y) * phi(y)
crit = [findroot(lambda y: diff(f, y), x0) for x0 in (-1.7, 0.1, 1.7)]
print("critical points of (1-y^2)phi(y):", [mp.nstr(c, 15) for c in crit])
print("values there:", [mp.nstr(f(c), 15) for c in crit])
print("phi(0) =", phi(0), "  2*phi(sqrt 3) =", 2 * phi(sqrt(3)))
grid_max = max(abs(f(mpf(k) / 100)) for k in range(-1000, 1001))
print("max |(1-y^2)phi(y)| on the grid y = k/100, |y| <= 10:", grid_max)
I = quad(lambda y: abs(f(y)), [-inf, -1, 1, inf])
print("int |1-y^2| phi(y) dy =", I)
print("4*phi(1)              =", 4 * phi(1))
