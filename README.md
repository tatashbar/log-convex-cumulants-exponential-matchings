# Strict Log-Convexity of Normalized Cumulants for Exponential Matchings: Selected Sizes, Long Rectangles, and the Square Assignment Cost

Tohid Atashbar. Version v2.3, 16 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25248767 (all versions). Version 2.3: https://doi.org/10.5281/zenodo.25263375 . Version 2.2: https://doi.org/10.5281/zenodo.25259935 . Version 2.1: https://doi.org/10.5281/zenodo.25256442 . Version 2.0: https://doi.org/10.5281/zenodo.25253545 . Version 1.9: https://doi.org/10.5281/zenodo.25253060 . Version 1.8: https://doi.org/10.5281/zenodo.25252808 . Version 1.7: https://doi.org/10.5281/zenodo.25252424 . Version 1.6: https://doi.org/10.5281/zenodo.25252205 . Version 1.5: https://doi.org/10.5281/zenodo.25250928 . Version 1.3: https://doi.org/10.5281/zenodo.25250244 . Version 0.1: https://doi.org/10.5281/zenodo.25248768 .

## What this is

A paper (`paper/log_convex_cumulants.pdf`, with its LaTeX source) and the programs behind its
computer-assisted parts, with their saved outputs (`code/`, `outputs/`).

## Summary

Let C be the minimum weight of a k-edge matching in an m by n matrix of independent unit-rate exponential costs,
and let a_p be the coefficient of t^p in the logarithm of its moment generating function (the p-th cumulant
divided by p!). In Section 4.2 of arXiv:2602.07563, Wästlund suggests that the sequence a_p is log-concave. The
paper shows that the opposite strict inequality, a_p^2 < a_{p-1} a_{p+1}, holds at every order p >= 2

- for matching sizes k = 1, 2, 3 and k = 7, 8, 9, for every admissible m and n;
- for every matching size k >= 2, whenever max(m, n) >= 10^6 k^5, for every smaller side and also for the tilted
  laws at every tilt below the first pole; at a fixed order p it suffices that max(m, n) >= 600 p^3 k^2;
- with constants that are not given numerically, for every rectangle with max(m, n) >= C k log(k + 1), and
  with max(m, n) >= C(M) k when min(m, n) <= M k for a fixed M, including the square side min(m, n) = k
  (Theorem 4).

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

The statements for every size are proved in the text without computer assistance (Sections 8 to 15). All start
from an exact recurrence for the moment generating function, derived from Wästlund's recurrence, in which the
transform is an explicit product of k pole factors times a correction; this recurrence is in earlier public notes
(references in the paper). Section 8 bounds the logarithm of the correction on a disk slightly larger than the unit
disk by writing it as a product of nearly diagonal operators, and a Cauchy estimate carries the log-convexity of
the product part over to the true coefficients, at every tilt; this gives the explicit bounds 10^6 k^5 and
600 p^3 k^2. Section 9 bounds the correction on a larger keyhole-shaped region and its coefficients more finely,
with constants that are absolute but not given numerically. Section 10 refines both estimates when the shorter
side stays between (1 + eta) k and M k, which gives a width linear in k, with a constant that depends on eta and M
and is not given numerically. Section 11 shows that, when the shorter side is at least 2k, a width C k log(k + 1)
suffices, with an absolute constant that is not given numerically; whether the logarithm is needed is not known.
Section 12 bounds the logarithm of the correction at linear width on a fixed region away from the first pole, for
every shape. Section 13 expands it near the pole when the shorter side is close to k: an analytic part on a disk
of fixed radius plus a remainder that is small to third order. Section 14 carries out the determinant step from
these two estimates; with Sections 10 and 11 it gives width C(M) k whenever min(m, n) <= M k, the square side
included, and width C k log(k + 1) for every shape (Theorem 4), with constants that are not given numerically.
Section 15, which does not use Sections 12 to 14, lowers the width C k^3 of Section 9 to C k^(5/2) for every
shape, and to
C (1 + min(m, n) - k)^(1/2) k^(9/4), which is C k^(9/4) when min(m, n) = k, again with an absolute constant
that is not given numerically.
As a consequence all cumulants are positive in every
case covered, and when max(m, n) >= 1000 k^2 the moment generating function has no zero in the closed disk of
radius (1 + 1/(8k)) mn/k. Positivity was stated earlier in public notes for max(m, n) >= 1024 k^4, for
min(m, n) = k and max(m, n) >= 1024 k^3, and for k = 3; the same notes state a zero-free open disk of radius mn/k
when max(m, n) >= 10 k^2, when max(m, n) >= C k with an absolute constant C, and on every rectangle for
4 <= k <= 14 (references in the paper).

Version 1.7 adds a result on a different question about the same cumulants. For the minimum cost C_n of a perfect
matching in an n by n matrix, n^2 kappa_3(C_n) converges to
24 zeta(2) - 48 zeta(3) + 18 zeta(4) + 48 zeta(5) - 24 zeta(2) zeta(3) = 3.5787..., with a remainder of order
n^(-13/6) (1 + log n)^4 in kappa_3(C_n) itself. Wästlund predicted this constant in Section 1.4 of arXiv:2602.07563
from a preliminary calculation; the paper gives a proof with a remainder. The proof is in the text; the programs check
its finite formula and its integrals and tabulate the remainder.

Version 1.8 adds all cumulants of the same square cost (Section 17). For every fixed order p, |kappa_p(C_n)| <= M_p n^(1-p);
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

Version 1.9 adds two sections on the same square cost. Section 18 evaluates the fourth limit:
K_4/24 = 8 zeta(2) - 24 zeta(3) + 17 zeta(4) + 92 zeta(5) - 48 zeta(2) zeta(3) + 18 zeta(3)^2 - (169/6) zeta(6)
- 120 zeta(7) + 48 zeta(2) zeta(5) + 30 zeta(3) zeta(4), so that K_4 = 10.8278876771944 to thirteen
decimals. The evaluation is computer-assisted: programs solve the limit equation exactly in iterated integrals,
carry out one elimination among multiple zeta values of weight six in exact rational arithmetic, and
enclose the value with rounding in both directions; the other steps are by hand, and a further program, which
uses no iterated integrals, confirms the value to sixty digits.
Section 19 proves n^(p-1) kappa_p(C_n) = K_p + O(n^(-1) (1 + log n)^(A_p)) for every fixed p and, with it,
Edgeworth expansions of every fixed order r for the distribution function and the density of the
standardized cost, with error O(n^(-(r+1)/2)) and constants that are not explicit; at order two the expansion is
written with K_3 and K_4. These proofs are in the text; one program tabulates the remainders of the limits.

Version 2.0 adds two sections on the square cost. Section 20 shows that a_p^2 < a_(p-1) a_(p+1) for the n by n perfect
matching for p = 2, 3, 4, 5 and all sufficiently large n, without an explicit size: n^(2p-2) (a_p^2 - a_(p-1) a_(p+1))
tends to beta_p^2 - beta_(p-1) beta_(p+1) with beta_p = K_p/p!, and certified enclosures of beta_1, ..., beta_6
give the signs. The enclosures are computer-assisted: one program reduces each beta_p exactly to multiple zeta
values and encloses them with directed rounding; a second program checks the values in floating point and the
signs for n <= 200. Section 21 shows, with Mordant's change of variables to shortest-path potentials, that the
k by k perfect matching cost is a positive mixture of Gamma distributions of shape 2k - 1 with rates at least k;
the zero-free wedge that this gives for its moment generating function was stated earlier, for every rectangle,
in public notes (references in the paper). The proof is in the text; programs check the case k = 2 and an exact
moment test, and a simulation illustrates k = 3.

Version 2.1 replaces the three earlier thresholds for every size by the bound 10^6 k^5, for every smaller side and
every tilt, with 600 p^3 k^2 at a fixed order p (Section 8), and adds the bounds C k^3, C k^(5/2) and
C beta^(-2) k^2, whose constant is not numerical (Section 9). It also credits earlier public work more fully: the
exact recurrence used in Sections 8 and 9, the zero-free disks of radius mn/k for max(m, n) >= 10 k^2,
18000 k^(3/2) and C k and on every rectangle for 4 <= k <= 14, the coefficient criterion for Conjecture 11, and the
zero-free wedge of Section 21, which was stated there for every rectangle. Six programs check the new sections;
no step of the proofs rests on them. The program that checked the constants of the earlier proof is removed.

Version 2.2 adds three theorems (theorem and section numbers of version 2.3).
Theorem 6 (new Section 10): if (1 + eta) k <= min(m, n) <= M k with fixed
eta > 0 and M > 1 + eta, strict log-convexity holds at every order and every tilt when max(m, n) >= C(eta, M) k.
Theorem 7 (new Section 11): if min(m, n) >= 2k, the same holds when max(m, n) >= C k log(k + 1), with an
absolute C. Theorem 13 (new Section 15): for every shape, the same holds when max(m, n) >= C k^(5/2), and when
max(m, n) >= C (1 + min(m, n) - k)^(1/2) k^(9/4), with an absolute C. The constants are not given numerically;
all cumulants are positive in these ranges. It also credits a zero-free disk of a fixed radius about the origin
for every rectangle, stated in the same public notes; their zero-free disk at linear width is not used. No
program is added.

What is new in version 2.3. A new main theorem (Theorem 4): for every M >= 1 there is C(M) such that strict
log-convexity holds at every order and every tilt below the first pole whenever min(m, n) <= M k and
max(m, n) >= C(M) k, the square side min(m, n) = k included; with an absolute C it holds for every shape when
max(m, n) >= C k log(k + 1). The constants are not given numerically, and all cumulants are positive in this
range. The proof adds three sections: an estimate of the correction away from the first pole for every shape
(Section 12), an expansion of its logarithm near the pole when the shorter side is close to k (Section 13), and
the determinant step for shorter sides close to k (Theorem 11, Section 14), combined with Theorems 6 and 7. No
program is added. The AI systems named are now Astra 6.3 and Claude Fable 5.2.

Limits. All rectangles are covered only for k <= 3 and k = 7, 8, 9. For every other size the inequality is proved
only when max(m, n) >= 10^6 k^5, a bound that is explicit and polynomial in k but very large, and in the ranges of
Sections 9 to 15, whose constants are not numerical (in Section 10 they depend on eta and M, in Theorem 4 (i)
on M), so that they settle no explicit rectangle; whether the factor log(k + 1) for every shape is needed is not
known; below these
bounds nothing is asserted for k = 4, 5, 6 or k >= 10. The coefficient criterion for Conjecture 11 is not proved
for general k. The zero-free disks for
k = 7, 8, 9 were reported earlier by others (references in the paper). The result concerns an
unnumbered observation. The conjectures of that paper on positivity of the cumulants and on a zero-free disk
are settled only in the cases covered, and these are in part not new: earlier public notes state positivity when
max(m,n) >= 1024 k^4, when min(m,n) = k and max(m,n) >= 1024 k^3, and for k = 3 on every rectangle, and a zero-free
open disk of radius mn/k when max(m,n) >= 10 k^2, when max(m,n) >= C k, and on every rectangle for 4 <= k <= 14
(references in the paper). The
counterexample itself is already implicit in the coefficients printed there, and the transforms used are known;
no priority is claimed. The certificates are programs, not formal proofs, and for k = 7, 8 and 9 the
rectangles with n >= 64 are covered by a single interval certificate (two separate regions for k = 9), not by two
separately written ones. The exponent of the remainder for the third cumulant is not sharp, and that
theorem alone gives no rate of convergence in distribution. In Section 17 the constants M_p are not explicit, the constant
218 of the bound for all orders is not optimized, and the size beyond which the Edgeworth expansion is proved is not
explicit and very large, so the expansion and the two distance limits are asymptotic statements, given without a
rate; closed forms of the limits of n^(p-1) kappa_p(C_n) are proved only for p <= 4, and for p = 4 the evaluation is
computer-assisted. In Section 19 the exponents A_p and the constants are not explicit and not uniform in the order,
so the expansions of every order are asymptotic statements, and whether the power of log n in the rate is needed
is not proved. The signs on the square in Section 20 hold only for p = 2 to 5 and only for all sufficiently large n,
without an explicit size and not uniformly in p; nothing is asserted there for p >= 6 or for small n. The Gamma
mixture of Section 21 does not imply log-convexity or a zero-free disk of radius mn/k, its wedge was stated earlier
by others, and the exact moment test
excludes the shape 2k - 2 only for 2 <= k <= 7. Nothing in Sections 17 to 21 concerns rectangular boards;
the normal limit, cumulant bounds of order n^(1-p) and a Kolmogorov bound of order n^(-1/2)
were stated earlier by others (references in the paper).

## Versions

- v2.3 (16 December 2026): width C(M) k whenever min(m, n) <= M k, the square side included, and C k log(k + 1)
  for every shape, at every order and every tilt (Theorem 4, proved in Section 14 with new Sections 12 and 13);
  AI systems named: Astra 6.3 and Claude Fable 5.2.
- v2.2 (15 December 2026): width linear in k when the shorter side stays between (1 + eta) k and M k, at every order
  and every tilt (Theorem 5, new Section 10); width C k log(k + 1) when the shorter side is at least 2k
  (Theorem 6, new Section 11); width C k^(5/2) for every shape and C k^(9/4) when the shorter side equals k
  (Theorem 9, new Section 12); a further zero-free disk of the public notes credited (theorem and section
  numbers of version 2.2).
- v2.1 (15 December 2026): Theorem 3 now holds for max(m, n) >= 10^6 k^5, for every smaller side and every tilt,
  and at a fixed order p for max(m, n) >= 600 p^3 k^2 (new proof in Section 8, which also gives the exact
  recurrence and a stopped-clock form of the law); Corollary 1 restated (positivity for max(m, n) >= 1000 k^3);
  bounds C k^3, C k^(5/2) and C beta^(-2) k^2 with a constant that is not numerical (Theorem 4, new Section 9);
  earlier public work on the recurrence, on zero-free disks and on the wedge of Corollary 2 credited; six programs
  added, one removed.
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

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI) and
Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance; see the section of that
name in the paper. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Strict Log-Convexity of Normalized Cumulants for Exponential Matchings: Selected Sizes, Long Rectangles, and the Square Assignment Cost.* Version 2.3, 16 December 2026. https://doi.org/10.5281/zenodo.25248767 (all versions); https://github.com/tatashbar/log-convex-cumulants-exponential-matchings.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
