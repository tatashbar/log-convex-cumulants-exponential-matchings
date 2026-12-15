# Strict Log-Convexity of Normalized Cumulants for Exponential Matchings: Sizes up to Three, Sizes Seven to Nine, Every Size in Elongated Rectangles, and Cumulants and Normal Approximation of the Square Assignment Cost

Tohid Atashbar. Version v2.0, 15 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25248767 (all versions). Version 2.0: https://doi.org/10.5281/zenodo.25253545 . Version 1.9: https://doi.org/10.5281/zenodo.25253060 . Version 1.8: https://doi.org/10.5281/zenodo.25252808 . Version 1.7: https://doi.org/10.5281/zenodo.25252424 . Version 1.6: https://doi.org/10.5281/zenodo.25252205 . Version 1.5: https://doi.org/10.5281/zenodo.25250928 . Version 1.3: https://doi.org/10.5281/zenodo.25250244 . Version 0.1: https://doi.org/10.5281/zenodo.25248768 .

## What this is

A paper (`paper/log_convex_cumulants.pdf`, with its LaTeX source) and the programs behind its
computer-assisted parts, with their saved outputs (`code/`, `outputs/`).

## Summary

Let C be the minimum weight of a k-edge matching in an m by n matrix of independent unit-rate exponential costs,
and let a_p be the coefficient of t^p in the logarithm of its moment generating function (the p-th cumulant
divided by p!). In Section 4.2 of arXiv:2602.07563, Wästlund suggests that the sequence a_p is log-concave. The
paper shows that the opposite strict inequality, a_p^2 < a_{p-1} a_{p+1}, holds at every order p >= 2

- for matching sizes k = 1, 2, 3 and k = 7, 8, 9, for every admissible m and n;
- for every matching size k >= 2, whenever max(m, n) >= 3*10^8 k^6, or max(m, n) >= 6*10^10 (min(m, n) - k + 1) k^5,
  or min(m, n) = k and max(m, n) >= 3*10^8 k^5.

Already the 2 x 2 perfect matching gives a_2^2 - a_1 a_3 = -97/3072.

For k = 1 and k = 2 the proof is analytic. For k = 3 it is computer-assisted: a rational form of the transform
is derived from the published recurrence, zeros and poles are separated to settle all high orders, and the
remaining orders are covered by exact integer computations and two separately written interval certificates
with directed rounding.

For k = 7 the same scheme is carried out with a numerator of degree 21 in the transform variable. A nested
expansion of the numerator against Janson's comparison numerator gives the separation of zeros and poles. The
1,711 rectangles with 7 <= m <= n <= 64 are settled by exact integer computations (a Schur-Cohn test for the
zero-free disk, then Newton sums for the orders below the tail start, the largest being 997). The rectangles
with n >= 64 are settled by one interval certificate with directed rounding (1,762 boxes). As a by-product, the
moment generating function for k = 7 has no zero in the closed disk of radius mn/7.

For k = 8 the numerator has degree 28 and the same steps go through with separate programs: 1,653
rectangles with 8 <= m <= n <= 64 (largest tail start 2,223), one interval certificate for n >= 64 (4,933
boxes), and as a by-product no zero in the closed disk of radius mn/8.

For k = 9 the numerator has degree 36, and for n >= 64 some of its zeros lie so close to the smallest pole
that the comparison used for the smaller sizes no longer settles the high orders. Exact sign certificates on
six circles (Bernstein coefficients) count the zeros inside them, which locates four real zeros when m = 9
and one when m >= 10; a bound in which these zeros are absorbed into the poles of modulus one then gives all
orders from 54 (m = 9) and from 116 (m >= 10). The lower orders are covered by two interval certificates
with directed rounding (628 and 1,550 cells), and the 1,596 rectangles with 9 <= m <= n <= 64 by exact
integer computations (largest tail start 2,241). As a by-product there is no zero in the closed disk of
radius mn/9.

The statement for every size is proved in the text without computer assistance: when one side of the
rectangle is very long, the transform is a small analytic perturbation of an explicit product of k pole factors, and a
Cauchy estimate carries the log-convexity of the unperturbed coefficients over to the true ones. The size of the
perturbation is bounded by expanding it in powers of 1/max(m, n), with coefficients written in a Newton basis
on the rows of the recurrence, and each perturbation is charged only to the rows above it; this gives thresholds
that are polynomial in k. As a consequence all cumulants are positive in every case covered (for the long
rectangles and for k = 3 this was stated earlier in public notes, referenced in the paper), and in the long
rectangles the moment generating function has no zero in the closed disk of radius (1 + 1/(8k)) mn/k.

Version 1.7 adds a result on a different question about the same cumulants. For the minimum cost C_n of a perfect
matching in an n by n matrix, n^2 kappa_3(C_n) converges to
24 zeta(2) - 48 zeta(3) + 18 zeta(4) + 48 zeta(5) - 24 zeta(2) zeta(3) = 3.5787..., with a remainder of order
n^(-13/6) (1 + log n)^4 in kappa_3(C_n) itself. Wästlund predicted this constant in Section 1.4 of arXiv:2602.07563
from a preliminary calculation; the paper gives a proof with a remainder. The proof is in the text; the programs check
its finite formula and its integrals and tabulate the remainder.

Version 1.8 adds all cumulants of the same square cost (Section 10). For every fixed order p, |kappa_p(C_n)| <= M_p n^(1-p);
the limit of n^(p-1) kappa_p(C_n) exists and is given by an integral over the solution of an explicit limit
equation; and a bound that holds for all orders at once, together with an independent Gamma component of the
cost, gives the first Edgeworth term of the standardized cost with error O(1/n). As a consequence, sqrt(n) times
the Kolmogorov distance and sqrt(n) times the Wasserstein distance to the normal law tend to
a phi(0)/6 = 0.10091904... and (2/3) a phi(1) = 0.24484196..., where a = K_3/v^(3/2) = 1.51779911...,
v = 4 zeta(2) - 4 zeta(3) and K_3 is the constant of Version 1.7. The normal limit itself was known: Mordant
(arXiv:2608.05123) proved it for uniform costs, and public research notes (references in the paper) state it for
exponential costs, together with cumulant bounds of every fixed order and a Kolmogorov bound of order 1/sqrt(n)
with an unspecified constant. The proofs are
in the text; the programs check the identity used, tabulate cumulants, solve the limit equation numerically,
evaluate the constants and simulate the two distances.

Version 1.9 adds two sections on the same square cost. Section 11 evaluates the fourth limit:
K_4/24 = 8 zeta(2) - 24 zeta(3) + 17 zeta(4) + 92 zeta(5) - 48 zeta(2) zeta(3) + 18 zeta(3)^2 - (169/6) zeta(6)
- 120 zeta(7) + 48 zeta(2) zeta(5) + 30 zeta(3) zeta(4), so that K_4 = 10.8278876771944 to thirteen
decimals. The evaluation is computer-assisted: programs solve the limit equation exactly in iterated integrals,
carry out one elimination among multiple zeta values of weight six in exact rational arithmetic, and
enclose the value with rounding in both directions; the other steps are by hand, and a further program, which
uses no iterated integrals, confirms the value to sixty digits.
Section 12 proves n^(p-1) kappa_p(C_n) = K_p + O(n^(-1) (1 + log n)^(A_p)) for every fixed p and, with it,
Edgeworth expansions of every fixed order r for the distribution function and the density of the
standardized cost, with error O(n^(-(r+1)/2)) and constants that are not explicit; at order two the expansion is
written with K_3 and K_4. These proofs are in the text; one program tabulates the remainders of the limits.

Version 2.0 lowers the thresholds for every size (Section 8, proof in the text, one program checks its constants)
and adds two sections on the square cost. Section 13 shows that a_p^2 < a_(p-1) a_(p+1) for the n by n perfect
matching for p = 2, 3, 4, 5 and all sufficiently large n, without an explicit size: n^(2p-2) (a_p^2 - a_(p-1) a_(p+1))
tends to beta_p^2 - beta_(p-1) beta_(p+1) with beta_p = K_p/p!, and certified enclosures of beta_1, ..., beta_6
give the signs. The enclosures are computer-assisted: one program reduces each beta_p exactly to multiple zeta
values and encloses them with directed rounding; a second program checks the values in floating point and the
signs for n <= 200. Section 14 shows, with Mordant's change of variables to shortest-path potentials, that the
k by k perfect matching cost is a positive mixture of Gamma distributions of shape 2k - 1 with rates at least k;
this gives a zero-free wedge for its moment generating function. The proof is in the text; programs check the
case k = 2 and an exact moment test, and a simulation illustrates k = 3.

Limits. All rectangles are covered only for k <= 3 and k = 7, 8, 9. For every other size the inequality is proved
only above the thresholds 3*10^8 k^6 (and 3*10^8 k^5 when the shorter side equals k), which are explicit and
polynomial in k but very large; below them nothing is asserted for k = 4, 5, 6 or k >= 10. The zero-free disks for
k = 7, 8, 9 were reported earlier by others (references in the paper). The result concerns an
unnumbered observation. The conjectures of that paper on positivity of the cumulants and on a zero-free disk
are settled only in the cases covered, and these are largely not new: earlier public notes state positivity in the
wider range max(m,n) >= 1024 k^4 and for k = 3 on every rectangle, and a zero-free open disk of radius mn/k when
max(m,n) >= 18 k^(5/2) (references in the paper). The
counterexample itself is already implicit in the coefficients printed there, and the transforms used are known;
no priority is claimed. The certificates are programs, not formal proofs, and for k = 7, 8 and 9 the
rectangles with n >= 64 are covered by a single interval certificate (two separate regions for k = 9), not by two
separately written ones. The exponent of the remainder for the third cumulant is not sharp, and that
theorem alone gives no rate of convergence in distribution. In Section 10 the constants M_p are not explicit, the constant
218 of the bound for all orders is not optimized, and the size beyond which the Edgeworth expansion is proved is not
explicit and very large, so the expansion and the two distance limits are asymptotic statements, given without a
rate; closed forms of the limits of n^(p-1) kappa_p(C_n) are proved only for p <= 4, and for p = 4 the evaluation is
computer-assisted. In Section 12 the exponents A_p and the constants are not explicit and not uniform in the order,
so the expansions of every order are asymptotic statements, and whether the power of log n in the rate is needed
is not proved. The signs on the square in Section 13 hold only for p = 2 to 5 and only for all sufficiently large n,
without an explicit size and not uniformly in p; nothing is asserted there for p >= 6 or for small n. The Gamma
mixture of Section 14 does not imply log-convexity or a zero-free disk of radius mn/k, and the exact moment test
excludes the shape 2k - 2 only for 2 <= k <= 7. Nothing in Sections 10 to 14 concerns rectangular boards;
the normal limit, cumulant bounds of order n^(1-p) and a Kolmogorov bound of order n^(-1/2)
were stated earlier by others (references in the paper).

## Versions

- v2.0 (15 December 2026): the thresholds for every size are now 3*10^8 k^6 in general and 3*10^8 k^5 when the
  shorter side equals k (Theorem 3, new proof in Section 8); positivity of all cumulants in every case covered and a
  zero-free disk for the long rectangles (Corollary 1); the signs for p = 2 to 5 on large squares (Theorem 9, new
  Section 13) and a Gamma mixture for the k by k cost (Proposition 10 and Corollary 2, new Section 14); five
  programs.
- v1.9 (15 December 2026): adds the fourth cumulant limit in zeta values, the rate of every fixed cumulant limit and
  Edgeworth expansions of every order for the square assignment cost (Theorems 7 and 8, Propositions 7 and 8, new
  Sections 11 and 12, six programs).
- v1.8 (15 December 2026): adds cumulants of every order and normal approximation of the square assignment cost
  (Theorems 5 and 6, new Section 10, six programs).
- v1.7 (15 December 2026): adds the third cumulant of the square assignment cost (Theorem 4, new Section 9, three
  programs).
- v1.6 (15 December 2026): adds matching size nine (Theorem 2 now for k = 7, 8 and 9, new Section 7, eight
  programs).
- v1.5 (15 December 2026): the threshold for every size is now polynomial, 10^9 k^8 in place of
  5000 k^4 144^k (Theorem 3, new proof in Section 7).
- v1.4 (15 December 2026): adds matching size eight (Theorem 2 now for k = 7 and k = 8, new Section 6, four
  programs).
- v1.3 (15 December 2026): adds matching size seven (Theorem 2, Section 5, three programs) and every size in
  elongated rectangles (Theorem 3, Section 6); names the AI systems used.
- v0.1 (15 December 2026): sizes one to three.

## How to run

Python 3 (the saved outputs were made with Python 3.11.0; `symbolic_identity.py` needs SymPy, here 1.14.0; mpmath 1.3.0,
NumPy 2.4.2 and SciPy 1.17.1 for the programs named in `code/README.md`) and
Node.js for the JavaScript programs (here the Node.js 24 runtime). `code/README.md` gives the command, the
run time and the statement supported by each program; the saved outputs are in `outputs/`. To rebuild the
paper: `pdflatex log_convex_cumulants.tex`, twice, in `paper/`.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI) and
Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance; see the section of that
name in the paper. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.
