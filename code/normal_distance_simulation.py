"""normal_distance_simulation.py

ILLUSTRATION ONLY (Monte Carlo; no part of any proof rests on it).

For N in (20, 50, 100) the program samples the minimum cost C_N of a perfect
matching in an N x N matrix of independent Exp(1) costs, standardizes it with
the exact mean  sum_{i<=N} 1/i^2  and the exact variance
5 S_4 - 2 S_2^2 - 4 S_3/(N+1),  S_r = sum_{i<=N} i^{-r},
and prints, multiplied by sqrt(N):
  - the sample third cumulant (k-statistic) with a batch standard error,
  - the empirical Kolmogorov distance d_K to the standard normal law,
  - the empirical Wasserstein distance W_1 (integral of |F_emp - Phi|),
  - the same two statistics for an equally large standard normal sample
    (the size of the pure sampling effect, "noise"),
  - the sup distance to the first Edgeworth approximation with the sample
    third cumulant.
Limits under the asymptotic theory: a = 1.51780, 0.10092, 0.24484.

Requires numpy and scipy.
Usage: python3 normal_distance_simulation.py [--samples S] [--seed SEED]
The default (200000 samples per N, seed 20261215) runs in a few minutes.
"""
import argparse
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.special import ndtr
from scipy.stats import kstat

p = argparse.ArgumentParser()
p.add_argument("--samples", type=int, default=200000)
p.add_argument("--seed", type=int, default=20261215)
args = p.parse_args()
rng = np.random.default_rng(args.seed)
n = args.samples

phi = lambda y: np.exp(-y * y / 2) / np.sqrt(2 * np.pi)
grid = np.linspace(-8, 8, 160001)
dy = grid[1] - grid[0]


def distances(Z, k3=0.0):
    Z = np.sort(Z)
    m = len(Z)
    G = ndtr(Z) + k3 * (1 - Z * Z) * phi(Z) / 6
    dK = max(np.abs(np.arange(1, m + 1) / m - G).max(),
             np.abs(np.arange(0, m) / m - G).max())
    Fg = np.searchsorted(Z, grid, side="right") / m
    Gg = ndtr(grid) + k3 * (1 - grid ** 2) * phi(grid) / 6
    W1 = np.abs(Fg - Gg).sum() * dy
    return dK, W1


print(f"samples per N = {n}, seed = {args.seed}")
print("   N  sqrtN*k3 (se)    sqrtN*dK  sqrtN*W1  noise(dK, W1)    sqrtN*sup|F-Edgeworth|")
for N in (20, 50, 100):
    i = np.arange(1, N + 1, dtype=float)
    S2, S3, S4 = (1 / i ** 2).sum(), (1 / i ** 3).sum(), (1 / i ** 4).sum()
    sig = np.sqrt(5 * S4 - 2 * S2 ** 2 - 4 * S3 / (N + 1))
    C = np.empty(n)
    for k in range(n):
        A = rng.exponential(size=(N, N))
        r, c = linear_sum_assignment(A)
        C[k] = A[r, c].sum()
    Z = (C - S2) / sig
    rN = np.sqrt(N)
    k3 = kstat(Z, 3)
    k3se = np.std([kstat(b, 3) for b in np.array_split(Z, 20)], ddof=1) / np.sqrt(20)
    dK, W1 = distances(Z)
    ndK, nW1 = distances(rng.standard_normal(n))
    edK, _ = distances(Z, k3)
    print(f"{N:4d}  {rN*k3:.3f} ({rN*k3se:.3f})  {rN*dK:.4f}    {rN*W1:.4f}    "
          f"{rN*ndK:.4f}, {rN*nW1:.4f}   {rN*edK:.4f}")
