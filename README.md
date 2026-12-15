# Strict Log-Convexity of Normalized Cumulants for Exponential Matchings of Size at Most Three

Tohid Atashbar. Version v0.1, 15 December 2026. Work in progress. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25248767 (all versions). Version 0.1: https://doi.org/10.5281/zenodo.25248768 .

**Work in progress.** This is a preliminary version that has had only a first check. A revised version is
expected within a day or two. Please look here for the latest version before relying on any statement.

## What this is

A short paper (`paper/log_convex_cumulants.pdf`, with its LaTeX source) and the programs behind its
computer-assisted part, with their saved outputs (`code/`, `outputs/`).

## Summary

Let C be the minimum weight of a k-edge matching in an m by n matrix of independent unit-rate exponential costs,
and let a_p be the coefficient of t^p in the logarithm of its moment generating function (the p-th cumulant
divided by p!). In Section 4.2 of arXiv:2602.07563, Wästlund suggests that the sequence a_p is log-concave. The
paper shows that for matching sizes k = 1, 2, 3 the opposite strict inequality holds at every order p >= 2 and
for every admissible m and n: a_p^2 < a_{p-1} a_{p+1}. Already the 2 x 2 perfect matching gives
a_2^2 - a_1 a_3 = -97/3072.

For k = 1 and k = 2 the proof is analytic. For k = 3 it is computer-assisted: a rational form of the transform
is derived from the published recurrence, zeros and poles are separated to settle all high orders, and the
remaining orders are covered by exact integer computations and two separately written interval certificates
with directed rounding.

Limits. The result is for k <= 3 only; nothing is asserted for k >= 4. It concerns an unnumbered observation and
does not touch the numbered conjectures of that paper on positivity of the cumulants or on zero-free disks. The
counterexample itself is already implicit in the coefficients printed there, and the transforms used are known;
no priority is claimed. The certificates are programs, not formal proofs.

## How to run

Python 3 (the saved outputs were made with Python 3.11.0; `symbolic_identity.py` needs SymPy, here 1.14.0) and
Node.js for the two interval certificates (here the Node.js 24 runtime). `code/README.md` gives the command, the
run time and the statement supported by each program; the saved outputs are in `outputs/`. To rebuild the
paper: `pdflatex log_convex_cumulants.tex`, twice, in `paper/`.

## How this work was carried out

The work in this paper was carried out by the author with the use of AI systems, under the author's direction
and step-by-step guidance; see the section of that name in the paper. The author is responsible for the content
and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.
