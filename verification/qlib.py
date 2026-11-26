"""Shared helpers: quadratic characters, newform Dedekind sums, elements of
Gamma_1(N), the period function f and the modular unit U (standard library
and numpy only)."""
import cmath
import math
import random
from fractions import Fraction


class Report:
    def __init__(self, name):
        self.name, self.npass, self.nfail = name, 0, 0

    def check(self, cond, msg):
        if cond:
            self.npass += 1
            print(f"  [ok]   {msg}", flush=True)
        else:
            self.nfail += 1
            print(f"  [FAIL] {msg}", flush=True)
        return bool(cond)

    def info(self, msg):
        print(f"  [info] {msg}", flush=True)

    def section(self, msg):
        print(f"\n== {msg}", flush=True)

    def done(self):
        print(f"\n-- {self.name}: {self.npass} passed, {self.nfail} failed")
        return self.nfail == 0


def kronecker(D, n):
    """Kronecker symbol (D/n), n >= 1."""
    if n == 0:
        return 1 if abs(D) == 1 else 0
    res = 1
    while n % 2 == 0:
        n //= 2
        if D % 2 == 0:
            return 0
        res *= 1 if D % 8 in (1, 7) else -1
    a, m = D % n, n
    while a:
        while a % 2 == 0:
            a //= 2
            if m % 8 in (3, 5):
                res = -res
        a, m = m, a
        if a % 4 == 3 and m % 4 == 3:
            res = -res
        a %= m
    return res if m == 1 else 0


def is_fundamental(D):
    def sqfree(n):
        n = abs(n)
        d = 2
        while d * d <= n:
            if n % (d * d) == 0:
                return False
            d += 1
        return True
    if D in (0, 1):
        return False
    if D % 4 == 1:
        return sqfree(D)
    if D % 4 == 0:
        m = D // 4
        return m % 4 in (2, 3) and sqfree(m)
    return False


class QuadChar:
    """the primitive quadratic character chi_D = (D/.) of conductor |D|."""

    def __init__(self, D):
        assert is_fundamental(D)
        self.D = D
        self.q = abs(D)
        self.table = [kronecker(D, n) if math.gcd(n, self.q) == 1 else 0 for n in range(self.q)]
        self.parity = 1 if D > 0 else -1

    def __call__(self, n):
        return self.table[n % self.q]


def B1(x):
    x = Fraction(x)
    if x.denominator == 1:
        return Fraction(0)
    return x - math.floor(x) - Fraction(1, 2)


def S_finite(chi1, chi2, gamma):
    """Stucker-Vennos-Young finite formula (c > 0):
    S(gamma) = sum_{j mod c} sum_{n mod q1} chi2(j) chi1(n) B1(j/c) B1(a j/c + n/q1)."""
    a, b, c, d = gamma
    assert c > 0
    q1 = chi1.q
    tot = Fraction(0)
    for j in range(c):
        x2 = chi2(j)
        if not x2:
            continue
        bj = B1(Fraction(j, c))
        if bj == 0:
            continue
        for n in range(q1):
            x1 = chi1(n)
            if x1:
                tot += x2 * x1 * bj * B1(Fraction(a * j, c) + Fraction(n, q1))
    return tot


def gamma1_elements(N, rmax, per_c=None, rng=None):
    """elements (a,b,c,d) of Gamma_1(N) with c = N r, 1 <= r <= rmax."""
    out = []
    for r in range(1, rmax + 1):
        c = N * r
        ds = [d for d in range(1, c * N + 1, N) if math.gcd(d, c) == 1]
        if per_c and len(ds) > per_c:
            ds = (rng or random).sample(ds, per_c)
        for d in ds:
            a = pow(d, -1, c)
            # a must be = 1 mod N; a = d^{-1} mod c and d = 1 mod N give that
            assert a % N == 1 % N
            b = (a * d - 1) // c
            out.append((a, b, c, d))
    return out


def gauss_sum(chi):
    q = chi.q
    return sum(chi(t) * cmath.exp(2j * math.pi * t / q) for t in range(q))


def A_coeffs(chi1, chi2, L):
    A = [Fraction(0)] * L
    for u in range(1, L):
        x1 = chi1(u)
        if not x1:
            continue
        for v in range(1, (L - 1) // u + 1):
            x2 = chi2(v)
            if x2:
                A[u * v] += Fraction(x1 * x2, u)
    return A


def f_eval(Af, z):
    Q = cmath.exp(2j * math.pi * z)
    s = 0j
    Qn = 1
    for n in range(1, len(Af)):
        Qn *= Q
        if Af[n]:
            s += Af[n] * Qn
    return s


def mobius_act(g, z):
    a, b, c, d = g
    return (a * z + b) / (c * z + d)


def S_fast(chi1, chi2, gamma):
    """same as S_finite, vectorized with exact integer arithmetic (numpy)."""
    import numpy as np
    a, b, c, d = gamma
    q1 = chi1.q
    M = c * q1
    j = np.arange(1, c, dtype=np.int64)
    x2 = np.array([chi2(int(t)) for t in j], dtype=np.int64)
    mask = x2 != 0
    j, x2 = j[mask], x2[mask]
    n = np.arange(q1, dtype=np.int64)
    x1 = np.array(chi1.table, dtype=np.int64)
    nm = x1 != 0
    n, x1 = n[nm], x1[nm]
    X = (a % M * q1 % M * j[:, None] % M + n[None, :] * c) % M   # a j q1 + n c mod M
    B2n = np.where(X == 0, 0, 2 * X - M)                           # 2M * B1(...)
    B1j = 2 * j - c                                                # 2c * B1(j/c)
    tot = int(((x2 * B1j)[:, None] * x1[None, :] * B2n).sum())
    return Fraction(tot, 4 * c * M)
