# Duursma's Riemann hypothesis for extremal weight enumerators

[Research note (PDF)](output/pdf/duursma-extremal.pdf) · [LaTeX source](duursma-extremal.tex) · [Verification program](verify.py)

Duursma's hypothesis asks whether every zero of the zeta polynomial of an extremal weight enumerator over a field of order q has modulus 1/√q. This project studies the classical Type I–IV Gleason rings, including their virtual enumerators of arbitrarily large length.

## Results in the note

- An analytic argument establishes the circle property at every Type III and Type IV length. It counts zeros after adjoining a linear factor and handles the exceptional ternary quadratic by a beta integral.
- A computer-assisted proof covers every classical extremal enumerator with nonnegative coefficients, including every realizable Mallows–Sloane extremal code. Zhang's nonexistence bounds leave 777 type-and-length pairs. The verifier certifies 654,930 simple zeros by sign changes on the critical circle.
- The binary virtual problem reduces to Type I at lengths 8k and Type II at lengths 24k+8 and 24k+16. The note excludes real zeros for all lengths. Proving the full circle property for these three families, or finding a counterexample, remains the research question.

## Reproduce the finite proof

From the repository root, run

```sh
uv run --with python-flint==0.9.0 verify.py
```

The program constructs the extremal enumerators over the integers, obtains their zeta polynomials over the rationals and uses Arb interval arithmetic for the sign tests. A successful run prints a count for each type and a total of 777 pairs.

The note cites [Duursma's coefficient formulas](https://doi.org/10.1016/S0012-365X(02)00683-0), [Zhang's bounds](https://doi.org/10.1016/S0166-218X(98)00131-0) and the related [Weng zeta project](https://github.com/long-mathematics/weng-higher-rank-zeta). The proofs and software in this working note were developed with AI assistance.
