# Submission audit, December 4, 2026

## Scope and wording

Duursma’s author copy gives the wording reproduced in the introduction at Open Problem 4.2, immediately after the hypothetical binary length-72 example. His 2003 article gives the four Mallows–Sloane bounds and defines extremality by equality in §1.1. The submitted theorem uses this definition at every degree of the four classical rings, includes virtual enumerators and applies to a formally self-dual code whenever its weight enumerator has the prescribed divisibility and attains the corresponding bound. [Original chapter](https://doi.org/10.1090/dimacs/056/09) · [Archived author copy, p. 5](https://web.archive.org/web/20030512013241id_/http://www.math.uiuc.edu/~duursma/pub/dimacs.ps) · [2003 article](https://doi.org/10.1016/S0012-365X(02)00683-0) · [Archived author copy, §1.1](https://web.archive.org/web/20030830212728id_/http://www.math.uiuc.edu/~duursma/pub/zeta-extr.ps)

The source cites Gleason’s original work, the extension of MacWilliams, Mallows and Sloane, and Sloane’s four-ring table. The proof checks positivity of the first surviving coefficient by Lagrange inversion. Rains’s shadow bound uses a different Type I distance convention. Chinen gives extremal counterexamples in other polynomial classes. [Gleason’s theorem, four-ring table](https://arxiv.org/pdf/math/0612535#page=5) · [Rains](https://doi.org/10.1109/18.651000) · [Chinen](https://doi.org/10.1016/j.disc.2019.111601)

## Type IV

| Source | Statement checked |
| --- | --- |
| [Duursma, Theorem 6, §5.2 and Conclusion](https://doi.org/10.1016/S0012-365X(02)00683-0) | The coefficient identities include all residues. The displayed ultraspherical calculation assumes residue zero. The conclusion asserts the Type IV result generally. |
| [Duursma, Results on zeta functions for codes, Theorem 2](https://arxiv.org/pdf/math/0302172#page=4) | The ultraspherical statement assumes length $3m+3$ with $m$ odd, giving exactly the multiples of six. |
| [Nocon, Theorem 7.3, Corollary 7.3.1 and §7.1](https://doi.org/10.2206/kyushujm.63.209) | The same invariant ring occurs for the rings of order four considered there. The paper proves the $6k$ and $6k-2$ cases and reports finite computations in the $6k+2$ residue through length 500. |
| [Okuda, Theorem 5.1](https://www.kurims.kyoto-u.ac.jp/~kenkyubu/bessatsu/open/B20/pdf/B20_005.pdf) | A differential reduction transfers the result to $6k-2$. Section 6 supplies the separate Type III reduction used in the paper. |
| [Joyner and Shaska, Proposition 3](https://arxiv.org/pdf/1606.03159#page=18) | The statement covers Type IV without a length restriction and cites Duursma. |
| [Chinen and Imamura, p. 67](https://www.rs.tus.ac.jp/sutjmath/_userdata/57-1/04-chinen-imamura.pdf#page=13) | Their 2021 account explicitly lists $6k+2$ as open. |

The mathematical reconciliation uses Duursma’s all-residue coefficient formula. The input $(1+z)^m(1+z+z^2)^\nu$ has all zeros on the unit circle. The diagonal multiplier’s binomial symbol is a transformed Gegenbauer polynomial with the same property, so Grace–Szegő composition gives the circle result for each residue. Section 2 also proves the required preservation directly. The paper presents Type IV as this uniform deduction. [Grace–Szegő criterion](https://arxiv.org/pdf/1405.3682#page=2)

## Proof and computation

The audit checked the covariants and coefficient extraction, every initial length, the Cayley change of variables including its projective exceptional points, the endpoint cases and multiplicities in the Euler lemma, both residual shift bounds, the ternary beta-integral inequalities, and the normalization of Okuda’s ternary reduction. The all-length circle theorem is analytic.

| Program rerun | Outcome |
| --- | --- |
| [verify_binary.py](../verify_binary.py) | 78 coefficient transforms, six normalized Okuda identities, both symbolic residual multipliers, their sign checks, and 24 full binary transforms passed. |
| [audit_binary.py](../audit_binary.py) | Rational Sturm counts certified 614 zeros at 35 Type I lengths and 1,788 zeros at 26 Type II lengths, independently of the Euler transform. The repeated-root and boundary tests passed. |
| [verify_simple.py](../verify_simple.py) | All 777 candidate polynomials retained full degree and were coprime to their derivatives modulo $2^{31}-1$. This proves squarefreeness over the rationals. |
| [verify.py](../verify.py) | Interval sign changes accounted for all 654,930 zeros across the same 777 pairs. |

Zhang’s cutoffs give a candidate list containing all nonnegative extremal enumerators. The candidate list also includes signed examples. The modular and interval certificates cover the full list. The programs were run with python-flint 0.9.0. [Zhang’s negativity theorem](https://doi.org/10.1016/S0166-218X(98)00131-0) · [Arb arithmetic](https://doi.org/10.1109/TC.2017.2690633)

The audit was carried out with AI tools. The submitting contributor reported that no part of the contribution had been checked and understood by a human.
