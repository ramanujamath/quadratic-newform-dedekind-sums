"""Theorem 1.1 and the facts of Section 2, numerically.

  * the primitive quadratic characters used are exactly the Kronecker symbols
    of fundamental discriminants; odd conductors are squarefree and even
    conductors are 4 d0 or 8 d0 with d0 odd squarefree (all |D| < 1000);
  * the Gauss sum identities (2.2): sum chi(t) zeta^{kt} = tau chi(k), tau^2 = eps q;
  * the period normalization (2.3) agrees with the finite formula (2.4):
    (tau1/(pi i)) (f(gamma z) - f(z)) is computed from the q-series of f and
    compared with the exact rational value;
  * S12 is additive on products (homomorphism) and Fricke reciprocity (2.5);
  * Theorem 1.1: for every pair of fundamental discriminants of the same sign
    with |D1|, |D2| <= 24 (including equal characters, common factors and two
    even conductors), all computed values S12(gamma) are even integers and
    their gcd is exactly 2.
"""
import cmath
import itertools
import math
import random
import sys
from fractions import Fraction
from functools import reduce

import qlib as Q

R = Q.Report("check_image")
random.seed(1)

R.section("Primitive quadratic characters")
fund = [D for D in range(-999, 1000) if Q.is_fundamental(D)]
ok = True
for D in fund:
    q = abs(D)
    if q % 2:
        ok &= all(q % (p * p) for p in range(2, int(q ** 0.5) + 2))
    else:
        d0 = q // 4 if q % 8 else q // 8
        ok &= (q == 4 * d0 or q == 8 * d0) and d0 % 2 == 1 and all(d0 % (p * p) for p in range(2, int(d0 ** 0.5) + 2))
R.check(ok, f"odd conductors are squarefree; even conductors are 4d0 or 8d0, d0 odd squarefree ({len(fund)} discriminants)")
ok = True
for D in [D for D in fund if abs(D) < 200]:
    chi = Q.QuadChar(D)
    ok &= all(chi(a * b) == chi(a) * chi(b) for a in range(chi.q) for b in range(chi.q))
    ok &= chi(-1) == chi.parity
R.check(ok, "Kronecker symbols (D/.) are real characters mod |D| with chi(-1) = sign(D)")
ok = True
for D in [D for D in fund if abs(D) < 120]:
    chi = Q.QuadChar(D)
    tau = Q.gauss_sum(chi)
    ok &= abs(tau * tau - chi.parity * chi.q) < 1e-9
    for k in range(-5, 3 * chi.q):
        s = sum(chi(t) * cmath.exp(2j * math.pi * k * t / chi.q) for t in range(chi.q))
        ok &= abs(s - tau * chi(k)) < 1e-9
R.check(ok, "(2.2): sum_t chi(t) zeta^(kt) = tau chi(k) for all k, and tau^2 = eps q (|D| < 120)")

R.section("Normalization (2.3) vs the finite formula (2.4)")
worst = 0
cnt = 0
for D1, D2 in [(5, 13), (-3, -4), (-4, -3), (8, 12), (-4, -8), (5, 5), (-3, -15), (-8, -4)]:
    c1, c2 = Q.QuadChar(D1), Q.QuadChar(D2)
    N = c1.q * c2.q
    tau1 = Q.gauss_sum(c1)
    gs = Q.gamma1_elements(N, 3)
    gs = [g for g in gs if g[2] <= 3 * N][:6]
    Lmax = 1 + int(40 * max(g[2] for g in gs) / (2 * math.pi)) + 10
    A = [float(x) for x in Q.A_coeffs(c1, c2, Lmax)]
    for g in gs:
        a, b, c, d = g
        z = complex(-d / c, 1 / c)          # then gamma z = a/c + i/c
        gz = Q.mobius_act(g, z)
        val = tau1 / (math.pi * 1j) * (Q.f_eval(A, gz) - Q.f_eval(A, z))
        exact = Q.S_finite(c1, c2, g)
        worst = max(worst, abs(val - float(exact)))
        cnt += 1
R.check(worst < 1e-8, f"(tau1/(pi i)) (f(gamma z) - f(z)) equals the finite sum (2.4) for {cnt} matrices (max dev {worst:.1e})")

R.section("Homomorphism and Fricke reciprocity")
ok_hom = ok_fr = True
for D1, D2 in [(5, 13), (-3, -4), (-4, -8), (8, 12), (-3, -15)]:
    c1, c2 = Q.QuadChar(D1), Q.QuadChar(D2)
    N = c1.q * c2.q
    eps = c1.parity
    gs = Q.gamma1_elements(N, 4)
    for g in gs[:8]:
        for h in gs[:8]:
            a, b, c, d = g
            e, f_, gg, hh = h
            prod = (a * e + b * gg, a * f_ + b * hh, c * e + d * gg, c * f_ + d * hh)
            if prod[2] > 0:
                ok_hom &= Q.S_fast(c1, c2, prod) == Q.S_fast(c1, c2, g) + Q.S_fast(c1, c2, h)
        a, b, c, d = g
        gstar = (d, -c // N, -b * N, a)
        if gstar[2] > 0:
            ok_fr &= Q.S_fast(c1, c2, g) == eps * Q.S_fast(c2, c1, gstar)
        else:
            # use S(-M) = S(M) for the equivalent matrix with positive lower-left entry
            neg = tuple(-x for x in gstar)
            if neg[2] > 0:
                ok_fr &= Q.S_fast(c1, c2, g) == eps * Q.S_fast(c2, c1, neg)
R.check(ok_hom, "S12(gamma delta) = S12(gamma) + S12(delta) on products with positive lower-left entry")
R.check(ok_fr, "Fricke reciprocity (2.5): S12(gamma) = eps S21(gamma*), gamma* = [[d, -c/N], [-bN, a]]")

R.section("Theorem 1.1: the image is 2Z")
pairs = [(D1, D2) for D1 in fund for D2 in fund if abs(D1) <= 40 and abs(D2) <= 40 and (D1 > 0) == (D2 > 0)]
bad = []
total = 0
maxr = 0
for D1, D2 in pairs:
    c1, c2 = Q.QuadChar(D1), Q.QuadChar(D2)
    N = c1.q * c2.q
    g = 0
    integral_even = True
    for r in range(1, 61):
        c = N * r
        for k in range(r):
            d = 1 + N * k
            if math.gcd(d, c) != 1:
                continue
            a = pow(d, -1, c)
            v = Q.S_fast(c1, c2, (a, (a * d - 1) // c, c, d))
            total += 1
            integral_even &= v.denominator == 1 and v.numerator % 2 == 0
            g = math.gcd(g, v.numerator)
        if g == 2 and r >= 8:
            break
    maxr = max(maxr, r)
    if not (integral_even and g == 2):
        bad.append((D1, D2, g))
R.check(not bad, f"all {len(pairs)} same-parity pairs with |D| <= 40: every value is an even integer and the gcd is 2 ({total} matrices, c = N r with r <= {maxr})")
if bad:
    R.info(f"exceptions: {bad[:10]}")
R.info("pairs include equal characters, common conductor factors (e.g. -3,-15) and two even conductors (e.g. 8,12; -4,-8)")

sys.exit(0 if R.done() else 1)
