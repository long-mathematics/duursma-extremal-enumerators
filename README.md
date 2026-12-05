# Duursma’s Riemann hypothesis for extremal weight enumerators

[Hexagon 2612.00495v1](https://hexagonmath.org/abs/2612.00495v1) · [Read the paper (PDF)](output/pdf/duursma-extremal.pdf) · [LaTeX source](duursma-extremal.tex) · [Submission audit](audit/submission.md)

**Theorem.** For every positive admissible length in each of the four classical Gleason rings, every zero of the extremal enumerator’s zeta polynomial has modulus $q^{-1/2}$. The proof applies to virtual enumerators, including those with negative coefficients. This is a research manuscript awaiting independent review.

## The binary proof

Section 4 proves Type I at lengths $8k$ and Type II at lengths $24k$, $24k+8$, and $24k+16$. A unit-circle factor argument extends Type I to the other even lengths. The initial lengths are evaluated explicitly.

A Cayley transformation takes the critical circle to the real projective line. In this coordinate, the coefficients of a beta integral factor into operators of the form $x(d/dx)+a$ acting on a rational function. A Rolle argument preserves real zeros provided the positive shift $a$ is at most the order of decay at infinity. For the two residual Type II classes, the remaining shifts are the roots of explicit quadratic and quartic multipliers after an affine change of variable. For Type II the integer factors leave exact decay order $6m+8\nu+3$, where $m=4k-1$ and $\nu$ is the residue index. Every residual shift lies more than $m+2$ below that order. Section 4.4 gives a three-point sign test for the quartic.

## The ternary and quaternary proofs

For Type III, one quadratic can leave two zeros unaccounted for by the circle count. A sign estimate excludes the possible negative reciprocal pair. Okuda’s differential identity gives the last residue class. The paper derives the coefficient transforms used in all four types directly from Duursma’s definition.

Duursma’s Theorem 6 gives a coefficient formula in every Type IV residue class. His explicit ultraspherical calculation uses length $6k$, while his conclusion states the Type IV result in general. Nocon and Okuda prove the $6k-2$ case. Nocon reports computations through length 500 in the $6k+2$ class. Joyner and Shaska state the all-length conclusion, and Chinen and Imamura still list $6k+2$ as open in 2021. The paper deduces all three classes by applying Grace–Szegő convolution to Duursma’s all-residue formula. [Duursma, Theorem 6 and §5.2](https://doi.org/10.1016/S0012-365X(02)00683-0) · [Nocon, §7](https://doi.org/10.2206/kyushujm.63.209) · [Okuda, Theorem 5.1](https://www.kurims.kyoto-u.ac.jp/~kenkyubu/bessatsu/open/B20/pdf/B20_005.pdf) · [Joyner and Shaska, Proposition 3](https://arxiv.org/pdf/1606.03159#page=18) · [Chinen and Imamura, p. 67](https://www.rs.tus.ac.jp/sutjmath/_userdata/57-1/04-chinen-imamura.pdf#page=13)

## Reproduce the checks

From the repository root, run

```sh
uv run --with python-flint==0.9.0 verify_binary.py
uv run --with python-flint==0.9.0 audit_binary.py
uv run --with python-flint==0.9.0 verify.py
uv run --with python-flint==0.9.0 verify_simple.py
```

[The binary verifier](verify_binary.py) checks both residual multiplier formulas and the discriminant symbolically. It compares 24 full transformed polynomials over the Gaussian rationals with an independent construction from the Gleason generators and Duursma’s defining identity. Across all four types, it also checks 78 coefficient transforms and six instances of Okuda’s ternary reduction with both sides normalized at zero.

[The independent audit](audit_binary.py) solves the weight equations directly and uses a rational Sturm sequence in the variable $2T+1/T$. It certifies 2,402 zeta zeros across all 35 even Type I lengths through 70 and all 26 Type II lengths through 208. It also exercises repeated roots, a degree drop at the boundary of the Euler lemma, and a shift outside its hypotheses that produces nonreal roots.

[The squarefreeness certificate](verify_simple.py) proves simplicity throughout the 777 candidate pairs by checking full degree and coprimality with the derivative modulo $2^{31}-1$. This list includes every nonnegative extremal enumerator and some signed enumerators.

[The circle verifier](verify.py) certifies 654,930 simple zeros across the 777 type-and-length pairs left by Zhang’s nonnegativity bounds. It uses rational arithmetic for the polynomial coefficients and Arb intervals for strict signs on the critical circle. The finite computation establishes simplicity for every nonnegative extremal enumerator, including those of realizable extremal codes. [Zhang’s bounds](https://doi.org/10.1016/S0166-218X(98)00131-0)

As a stress test beyond the nonnegativity bounds, the same interval verifier certified all 398 zeros at Type I length 800 and all 2,634, 2,642, and 2,650 zeros at Type II lengths 3,960, 3,968, and 3,976. The first negative weight coefficient occurs at weight 204 in the Type I example and at weight 668 in each Type II example. These counts can be reproduced by calling `verify.certify(kind, length)` for each pair.

Duursma posed the question as Open Problem 4.2. The related Weng project suggested the circle sign-counting approach used in the finite verification. OpenAI ChatGPT and Codex developed the arguments, manuscript, and software under Christopher D. Long’s direction. Anthropic Claude supplied additional review. No part of the contribution has been checked and understood by a human. [Duursma’s original problem](https://doi.org/10.1090/dimacs/056/09) · [Weng higher-rank zeta project](https://github.com/long-mathematics/weng-higher-rank-zeta)
