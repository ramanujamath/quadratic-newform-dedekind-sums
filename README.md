# Quadratic newform Dedekind sums: the image is 2ℤ

Manuscript, audit and verification code for

> **The image of quadratic newform Dedekind sums**
> Anonymous

Let χ₁, χ₂ be nontrivial primitive quadratic characters with χ₁(−1) = χ₂(−1). The paper proves that the newform Dedekind sum `S_{χ₁,χ₂}` has image exactly 2ℤ on Γ₁(q₁q₂). This is the "Two Conjecture" of De Leon and McCormick, and the proof places no condition on the conductors.

The proof has two steps:
1. **Evenness.** A product of Siegel functions is shown to be a modular unit whose logarithm changes by the Dedekind sum; its invariance forces the values to be even.
2. **Exactness.** The integrality of coefficients of modular forms on congruence subgroups rules out any larger image.

## Layout

```
manuscript/      main.tex, sections/, references.tex, main.pdf; original/ = audited draft
verification/
  qlib.py          characters, exact newform Dedekind sums, Gamma_1(N) elements, f and U
  check_image.py   Section 2 facts and Theorem 1.1 for all same-parity pairs with |D| <= 40
  check_unit.py    Sections 3-4: the unit U, Siegel product, multiplier formulas, coefficient argument
  run_all.py       runs everything; logs in logs/
AUDIT.md           audit report
```

## Running the checks

```
cd verification && python3 run_all.py
```

This needs Python 3.9 or later and numpy. All 22 checks pass.
