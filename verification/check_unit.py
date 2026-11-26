"""Sections 3-4: the modular unit U, its finite Siegel product, the multiplier
computation and the final coefficient argument.

  * log U = -tau1 f as power series (coefficients of the product (3.1) versus
    exp(-tau1 f)), and U = 1 - tau1 Q + O(Q^2);
  * the auxiliary sums: M0 = 0; for even characters H = M1 = 0; for odd
    characters M2 = q2 M1; H * sum chi2(s) B2(s/q2) = 0;
  * U equals a constant root of unity times the finite Siegel product (3.7),
    numerically at several points;
  * U(gamma z) = U(z) for random gamma in Gamma_1(N);
  * for many gamma: the shifts (3.8), the determinant identity
    alpha + delta + N alpha delta = b r, the closed forms (3.10), (3.11),
    (3.12) for P and F (exact rational arithmetic), and that P + F is an even
    integer -- for odd/even, coprime/non-coprime and two-even conductor pairs;
  * Section 4: the coefficients [Q^2] V = tau1^2/8 and
    [Q^4] V = tau1^2 A(3)/4 + tau1^4/384 for V = exp(-tau1 f/2), and the
    non-integrality claims for every pair of even conductors q1 = 4 d0 or
    8 d0 up to 200 (with q2 even);
  * m^2 | q1 forces m = 1 for odd q1 and m in {1, 2} for even q1.
"""
import cmath
import math
import random
import sys
from fractions import Fraction

import qlib as Q

R = Q.Report("check_unit")
random.seed(5)
PAIRS = [(5, 13), (-3, -4), (-4, -3), (8, 12), (-4, -8), (-8, -4), (5, 5), (-3, -15), (12, 8), (-24, -8), (-20, -4), (8, 5), (-7, -4), (13, 8)]


def B2(x):
    x = Fraction(x)
    return x * x - x + Fraction(1, 6)


R.section("log U = -tau1 f")
ok = True
for D1, D2 in PAIRS[:6]:
    c1, c2 = Q.QuadChar(D1), Q.QuadChar(D2)
    q1 = c1.q
    L = 40
    zeta = cmath.exp(2j * math.pi / q1)
    U = [0j] * L
    U[0] = 1
    for b in range(1, L):
        x2 = c2(b)
        if not x2:
            continue
        for t in range(1, q1):
            e = c1(t) * x2
            if not e:
                continue
            # multiply by (1 - zeta^t Q^b)^e
            w = zeta ** t
            if e == 1:
                for n in range(L - 1, b - 1, -1):
                    U[n] -= w * U[n - b]
            else:
                for n in range(b, L):
                    U[n] += w * U[n - b]
    tau1 = Q.gauss_sum(c1)
    A = Q.A_coeffs(c1, c2, L)
    g = [-tau1 * float(A[n]) for n in range(L)]
    E = [0j] * L
    E[0] = 1
    for n in range(1, L):  # exp of series: n E_n = sum k g_k E_{n-k}
        E[n] = sum(k * g[k] * E[n - k] for k in range(1, n + 1)) / n
    ok &= max(abs(U[n] - E[n]) for n in range(L)) < 1e-6 * max(1, max(abs(x) for x in E))
    ok &= abs(U[1] + tau1) < 1e-9
R.check(ok, "the product (3.1) equals exp(-tau1 f) through Q^39, and U = 1 - tau1 Q + O(Q^2)")

R.section("Auxiliary sums H, J, M_j")
ok = True
for D1, D2 in PAIRS:
    c1, c2 = Q.QuadChar(D1), Q.QuadChar(D2)
    q1, q2 = c1.q, c2.q
    T = [t for t in range(1, q1) if 2 * t < q1]
    H = sum(c1(t) for t in T)
    M = [sum(s ** j * c2(s) for s in range(1, q2)) for j in range(3)]
    ok &= M[0] == 0
    if c1.parity == 1:
        ok &= H == 0 and M[1] == 0
    else:
        ok &= M[2] == q2 * M[1]
    ok &= H * sum(c2(s) * B2(Fraction(s, q2)) for s in range(1, q2)) == 0
    if q1 % 2 == 0:
        ok &= c1(q1 // 2) == 0
R.check(ok, "M0 = 0; even case H = M1 = 0; odd case M2 = q2 M1; H * sum chi2(s) B2(s/q2) = 0; chi1(q1/2) = 0")


def siegel_h(v1, v2, w, terms=200):
    """h_v(w) with the product normalization (3.4), 0 <= v1 < 1."""
    X = lambda a: cmath.exp(2j * math.pi * a * w)
    val = 1j * cmath.exp(1j * math.pi * v2 * (v1 - 1)) * X(float(B2(v1)) / 2) * (1 - cmath.exp(2j * math.pi * v2) * X(v1))
    for n in range(1, terms):
        val *= (1 - cmath.exp(2j * math.pi * v2) * X(n + v1)) * (1 - cmath.exp(-2j * math.pi * v2) * X(n - v1))
    return val


def U_product(c1, c2, z, L=None):
    q1 = c1.q
    Qz = cmath.exp(2j * math.pi * z)
    if L is None:
        L = int(40 / (2 * math.pi * z.imag)) + 5
    zeta = cmath.exp(2j * math.pi / q1)
    logU = 0j
    for b in range(1, L):
        x2 = c2(b)
        if not x2:
            continue
        Qb = Qz ** b
        for t in range(1, q1):
            e = c1(t) * x2
            if e:
                logU += e * cmath.log(1 - zeta ** t * Qb)
    return cmath.exp(logU)


R.section("The finite Siegel product (3.7)")
ok = True
for D1, D2 in PAIRS:
    c1, c2 = Q.QuadChar(D1), Q.QuadChar(D2)
    q1, q2 = c1.q, c2.q
    T = [t for t in range(1, q1) if 2 * t < q1]
    consts = []
    for z in (0.1 + 0.9j, -0.37 + 0.6j, 0.25 + 1.3j):
        prod = 1
        for t in T:
            for s in range(1, q2):
                w_ = c1(t) * c2(s)
                if w_:
                    prod *= siegel_h(Fraction(s, q2), t / q1, q2 * z) ** w_
        consts.append(U_product(c1, c2, z) / prod)
    C = consts[0]
    ok &= all(abs(c - C) < 1e-8 for c in consts) and abs(abs(C) - 1) < 1e-9
    k = next((k for k in range(1, 2000) if abs(C ** k - 1) < 1e-7), None)
    ok &= k is not None
R.check(ok, f"U / prod h_(v_(s,t))(q2 z)^(w_(s,t)) is the same root of unity at three points, for {len(PAIRS)} pairs")

R.section("Invariance and the multiplier")
n_inv = 0
ok_inv = ok_shift = ok_det = ok_P = ok_F = ok_PF = ok_even = True
cnt = 0
for D1, D2 in PAIRS:
    c1, c2 = Q.QuadChar(D1), Q.QuadChar(D2)
    q1, q2 = c1.q, c2.q
    N = q1 * q2
    T = [t for t in range(1, q1) if 2 * t < q1]
    H = sum(c1(t) for t in T)
    J = sum(t * c1(t) for t in T)
    M = [sum(s ** j * c2(s) for s in range(1, q2)) for j in range(3)]
    gs = Q.gamma1_elements(N, 6)
    # also random elements with a != 1: multiply two elements
    more = []
    for _ in range(15):
        g, h = random.sample(gs, 2)
        a, b, c, d = g
        e, f_, gg, hh = h
        more.append((a * e + b * gg, a * f_ + b * hh, c * e + d * gg, c * f_ + d * hh))
    for (a, b, c, d) in gs[:20] + more:
        cnt += 1
        alpha, delta, r = (a - 1) // N, (d - 1) // N, c // N
        ok_det &= alpha + delta + N * alpha * delta == b * r
        P = Fraction(0)
        F = Fraction(0)
        for s in range(1, q2):
            for t in T:
                w_ = c1(t) * c2(s)
                if not w_:
                    continue
                v1, v2 = Fraction(s, q2), Fraction(t, q1)
                # v M - v with M = [[a, q2 b], [c/q2, d]]
                nv1 = v1 * a + v2 * Fraction(c, q2)
                nv2 = v1 * q2 * b + v2 * d
                u1, u2 = nv1 - v1, nv2 - v2
                ok_shift &= u1 == q1 * alpha * s + r * t and u2 == b * s + q2 * delta * t
                P += w_ * (u1 * u2 + u1 + u2)
                F += w_ * (-u1 * Fraction(t, q1) + u2 * Fraction(s, q2))
        ok_P &= P == q1 * alpha * b * H * M[2] + (N * alpha * delta + r * b) * J * M[1] + (q1 * alpha + b) * H * M[1]
        ok_F &= F == (delta - alpha) * J * M[1] + Fraction(b, q2) * H * M[2]
        if c1.parity == -1:
            ok_PF &= P + F == M[1] * (alpha * q1 * (q2 * b + 1) * H + 2 * b * H + 2 * (r * b - alpha) * J)
        else:
            ok_PF &= P == 0 and F == 0
        ok_even &= (P + F).denominator == 1 and (P + F).numerator % 2 == 0
        if 0 < c <= 150 and n_inv < 40:
            z = complex(-d / c, 1 / c)          # gamma z = a/c + i/c
            gz = Q.mobius_act((a, b, c, d), z)
            Lt = int(36 * c / (2 * math.pi)) + 20
            ok_inv &= abs(U_product(c1, c2, gz, Lt) / U_product(c1, c2, z, Lt) - 1) < 1e-8
            n_inv += 1
R.check(ok_det, f"alpha + delta + N alpha delta = b r ({cnt} matrices)")
R.check(ok_shift, "the shifts v M - v are (q1 alpha s + r t, b s + q2 delta t)  (3.8)")
R.check(ok_P, "closed form (3.10) for P")
R.check(ok_F, "closed form (3.11) for F")
R.check(ok_PF, "(3.12) in the odd case, and P = F = 0 in the even case")
R.check(ok_even, "P + F is an even integer for every tested matrix")
R.check(ok_inv and n_inv > 20, f"U(gamma z) = U(z) numerically for {n_inv} matrices (product evaluation at Im z = 1/c)")

c1, c2 = Q.QuadChar(5), Q.QuadChar(13)
g = (22, 1, 65, 3)  # in Gamma_0(65), not Gamma_1(65), chi1 chi2(3) = -1
z = complex(-3 / 65, 1 / 65)
ratio = U_product(c1, c2, Q.mobius_act(g, z), 400) / U_product(c1, c2, z, 400)
R.check(abs(ratio - 1) > 1e-3, f"control: for a matrix of Gamma_0(65) outside Gamma_1(65) the ratio is {ratio:.4f}, not 1")

R.section("Section 4: the coefficient argument")
# exp(-tau f/2) with f = Q + A3 Q^3: coefficients as polynomials in tau (exact)
from itertools import product as iprod


def exp_series_poly(m, A3, L=5):
    """coefficients of exp(-tau f / m), f = Q + A3 Q^3, as dicts {power of tau: rational}."""
    g = [dict() for _ in range(L)]
    g[1] = {1: Fraction(-1, m)}
    g[3] = {1: Fraction(-A3, m)}
    E = [dict() for _ in range(L)]
    E[0] = {0: Fraction(1)}
    for n in range(1, L):
        acc = {}
        for k in range(1, n + 1):
            for pg, cg in g[k].items():
                for pe, ce in E[n - k].items():
                    acc[pg + pe] = acc.get(pg + pe, 0) + k * cg * ce
        E[n] = {p_: c_ / n for p_, c_ in acc.items() if c_}
    return E


E = exp_series_poly(2, Fraction(7, 3))
R.check(E[2] == {2: Fraction(1, 8)}, "[Q^2] V = tau^2/8")
A3 = Fraction(7, 3)
R.check(E[4] == {2: A3 / 4, 4: Fraction(1, 384)}, "[Q^4] V = tau^2 A(3)/4 + tau^4/384")
ok = True
cases = 0
evens = [D for D in range(-200, 201) if Q.is_fundamental(D) and D % 2 == 0]
for D1 in evens:
    for D2 in evens:
        if (D1 > 0) != (D2 > 0):
            continue
        c1, c2 = Q.QuadChar(D1), Q.QuadChar(D2)
        q1, eps = c1.q, c1.parity
        A3 = c2(3) + Fraction(c1(3), 3)
        Q2 = Fraction(eps * q1, 8)
        Q4 = eps * q1 * A3 / 4 + Fraction(q1 * q1, 384)
        if q1 % 8:  # q1 = 4 d0
            ok &= Q2.denominator != 1
        else:       # q1 = 8 d0
            ok &= Q2.denominator == 1 and Q4.denominator != 1
            d0 = q1 // 8
            k = 3 * A3
            ok &= k.denominator == 1 and Q4 == Fraction(d0 * (4 * eps * int(k) + d0), 6)
        ok &= all(c1(n) == 0 and c2(n) == 0 for n in (2, 4))
        cases += 1
R.check(ok, f"for all {cases} pairs of even conductors (|D| <= 200): [Q^2]V is not an integer when q1 = 4d0, and [Q^4]V = d0(4 eps k + d0)/6 is not an integer when q1 = 8d0")
ok = True
for D in [D for D in range(-2000, 2001) if Q.is_fundamental(D)]:
    q = abs(D)
    ms = [m for m in range(1, 50) if q % (m * m) == 0]
    ok &= ms == ([1] if q % 2 else [1, 2])
R.check(ok, "m^2 | q1 forces m = 1 for odd q1 and m in {1, 2} for even q1 (all |D| <= 2000)")

sys.exit(0 if R.done() else 1)
