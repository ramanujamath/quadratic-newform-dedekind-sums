# Audit: *The image of quadratic newform Dedekind sums*

Draft audited: `manuscript/original/quadratic_newform_dedekind_sums.pdf` (7 pp.).
Rewrite: `manuscript/main.tex` → `manuscript/main.pdf` (7 pp.).

## 1. Summary

**No mathematical errors were found.** The main theorem, `S₁₂(Γ₁(q₁q₂)) = 2ℤ`, and every intermediate identity were checked numerically:

- **The main theorem.** For all 340 pairs of fundamental discriminants of the same sign with `|D| ≤ 40`, every computed value is an even integer and the gcd of the values is exactly 2 (12 444 matrices). The pairs include equal characters, conductors with common factors, and two even conductors.
- **Normalizations.** The period normalization (2.3) agrees with the finite formula (2.4) of Stucker–Vennos–Young to 10⁻¹⁴.
- **Finite Siegel product.** The product (3.7) and the closed forms (3.10)–(3.12) for the multiplier were confirmed in exact arithmetic.
- **The final step.** The coefficient argument of §4 was confirmed for every relevant conductor pair.

The prose was rewritten to be self-contained:
- the background is collected in §2;
- the cited inputs are stated as Facts F1–F5;
- jargon is reduced;
- three symbol clashes are removed (see §4).

## 2. Verification

Run `python3 verification/run_all.py` (standard library and numpy; about 10 s).

| Script | Checks | What is verified |
|---|---:|---|
| `check_image.py` | 7 | The classification of quadratic conductors (607 discriminants). The Gauss-sum identities (2.2). Period normalization (2.3) vs the finite sum (2.4) on 48 matrices. Additivity of `S₁₂`. Fricke reciprocity (2.5). **Theorem 1.1** for all 340 same-parity pairs with `|D| ≤ 40`. |
| `check_unit.py` | 15 | The product (3.1) equals `exp(−τ₁f)` through `Q³⁹`, and `U = 1 − τ₁Q + …`. The auxiliary sums `M₀ = 0`, `M₂ = q₂M₁`, etc. `U` equals a root of unity times the finite Siegel product (3.7), for 14 pairs. Over 490 matrices: the shifts (3.8), the determinant identity, the closed forms (3.10), (3.11), (3.12), and that `P + F` is even. Direct numerical invariance `U(γz) = U(z)`, with a control matrix outside `Γ₁(N)` where it fails. The coefficient formulas (4.2) and their non-integrality for all 884 even-conductor pairs with `|D| ≤ 200`. `m² ∣ q₁ ⇒ m ∈ {1,2}`. |

**Total: 22 checks, 0 failures.**

## 3. Mathematical review

1. **The argument is correct**, with these remarks:
   - The evenness step (Prop 3.2) is a finite computation. Its closed forms were verified exactly for many matrices.
   - The parity case analysis (q₁ even, q₂ even, or both odd) is complete.
2. **Use of Majure's theorem.** It is needed only to know that the image is a *nonzero* cyclic subgroup of ℚ. Then `⊆ 2ℤ` gives `2mℤ`. The rewrite states it as Fact F3 in exactly that form.
3. **Lemma 4.1.**
   - The step "V has coefficients in K by the formal binomial expansion" uses that `W ≡ 1` has coefficients in `𝒪_K`. The binomial coefficients `C(1/m, k)` are rational, so `V` has coefficients in `K` as claimed.
   - The bounded-denominator input is the classical one for congruence cusp forms; it is cited as Fact F5.
4. **Observation, not used in the paper.** The control computation suggests that `U` is invariant under a larger group than `Γ₁(N)`. For the matrix `[[33,1],[65,2]] ∈ Γ₀(65)`, where `χ₁χ₂(2) = 1`, the ratio `U(γz)/U(z)` is 1. For a matrix with `χ₁χ₂(d) = −1` it is not. The author may wish to remark on this.

### Points for the author
- **Not re-derived here:**
  - the Siegel-function transformation laws (Streng, Lemma 2.13 / §2);
  - the bounded-denominators theorem;
  - the precise theorem numbers in Stucker–Vennos–Young, KMSY, Majure and Kurth–Long.

  The SVY finite formula and Fricke reciprocity *were* confirmed numerically.
- **Reference [2]** (KMS REU slides) has no URL; consider adding one, or dropping it.

## 4. Presentation changes

- **New §2 "Notation and background."** It covers:
  - characters, parity, the conductor classification (F1) and Gauss sums;
  - the upper half-plane, `𝖰 = e^{2πiz}` and the series rings;
  - the definition of `S₁₂` (both forms), Fricke reciprocity (F2) and Majure (F3);
  - congruence subgroups, cusps, widths and modular units;
  - the Siegel functions with their transformation laws (F4), and bounded denominators (F5).
- **Readable intuition.** The introduction gives an outline of the proof in words, and §3 says up front that "`U` is invariant iff `S₁₂(γ)` is even".
- **Symbol clashes removed:**

| Draft | Rewrite | Clash |
|---|---|---|
| `H = Σ_{t∈T} χ₁(t)` | `σ₀` | the upper half-plane `H` |
| `J = Σ t χ₁(t)` | `σ₁` | — |
| `w_{s,t}` (weights) | `e_{s,t}` | the cusp width `w` |
| `ϵ(M)` (Siegel multiplier) | `κ(M)` | the parity `ε` |
| `t` (local parameter at a cusp) | `e^{2πiz/w}` written out | the index `t` |

- **Layout.** No overfull lines; the data-availability statement links the verification repository.

## 5. Draft → rewrite map

| Draft | Rewrite |
|---|---|
| §1, Thm 1.1 | §1, Thm 1.1 (plus a proof outline) |
| §2 (periods, normalization, Fricke) | §2 (notation, background, Facts F1–F5) |
| §3 (U, Siegel product, Lemma 3.1, Prop 3.2) | §3 (same; Lemma 3.1, Prop 3.2) |
| §4 (Lemma 4.1, proof of Thm 1.1) | §4 (Lemma 4.1, proof of Thm 1.1) |
