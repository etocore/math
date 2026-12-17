"""Finite algebra for WittPaths.md and rational constants for Crossing.md.

The extension test uses (Z/3^n)[i], i^2 = -1. All arithmetic checks are
exact. The normal tail values printed at the end are illustrations only.
"""
from fractions import Fraction
from itertools import product
from math import asin, pi


def quadratic_test(n):
    modulus = 3**n
    zero, one = (0, 0), (1, 0)
    values = list(product(range(modulus), repeat=2))

    def add(x, y):
        return ((x[0] + y[0]) % modulus, (x[1] + y[1]) % modulus)

    def neg(x):
        return (-x[0] % modulus, -x[1] % modulus)

    def mul(x, y):
        a, b = x
        c, d = y
        return ((a*c - b*d) % modulus, (a*d + b*c) % modulus)

    def power(x, k):
        z = one
        for _ in range(k):
            z = mul(z, x)
        return z

    def lift(x):
        for _ in range(n - 1):
            x = power(x, 9)
        return x

    digits = {lift(x) for x in product(range(3), repeat=2)}
    assert len(digits) == 9 and all(power(t, 9) == t for t in digits)
    assert all(mul(t, u) in digits for t, u in product(digits, repeat=2))
    # Teichmüller expansions generate the whole quotient.
    span = {zero}
    for _ in range(n):
        span = {add(t, mul((3, 0), x)) for x in span for t in digits}
    assert span == set(values)

    def order(x):
        return max(k for k in range(n + 1) if all(a % 3**k == 0 for a in x))

    def inverse(u):
        a, b = u
        d = pow(a*a + b*b, -1, modulus)
        return (a*d % modulus, -b*d % modulus)

    for x in values:
        if x == zero:
            continue
        r = order(x)
        u = tuple(a // 3**r for a in x)
        v = inverse(u)
        assert mul(u, v) == one
        # The single multiplier in WittKernel.reach needs only the first digit.
        leading = lift(tuple(a % 3 for a in v))
        assert mul((3**(n - 1 - r), 0), mul(leading, x)) == (3**(n - 1), 0)
        a, b = x, zero
        b = add(b, mul(v, a))
        a = add(a, neg(mul(u, b)))
        a = add(a, b)
        b = add(b, neg(a))
        assert (a, b) == ((3**r, 0), zero)

    # Test every two-slot difference, including a zero or nonunit first slot.
    for x, y in product(values, repeat=2):
        r = min(order(x), order(y))
        if order(y) < order(x):
            x, y = neg(y), x
        if r < n:
            v = inverse(tuple(a // 3**r for a in x))
            c = mul(v, tuple(a // 3**r for a in y))
            assert add(y, neg(mul(c, x))) == zero
        assert order(x) == r
    return len(values)**2


def carries():
    for n in range(1, 8):
        m = 5**n
        teich = pow(2, 5**(n - 1), m)
        assert teich % 5 == 2 and pow(teich, 5, m) == teich
        if n == 2:
            assert teich == 7 and (2 - teich) % m == 20
        for j in range(n + 2):
            d = pow(2 - teich, j, m)
            intersection = sum(1 for a in range(m) if (a*d) % m == 0)
            assert intersection == 5**min(n, j)


def packed_triples():
    # The first coordinate forces equal scalar parameters on both lines.
    # Count intersections without factoring the midpoint error.
    ranks = {}
    counts = {1: 0, 5: 0, 25: 0}
    for x, y, z in product(range(25), repeat=3):
        v = (1, x, y, z, 0)
        gv = (*v[:4], (v[4] + v[1] - 2*v[2] + v[3]) % 25)
        size = sum(all(k*(a-b) % 25 == 0 for a, b in zip(v, gv)) for k in range(25))
        assert (size == 25) == ((x+z) % 25 == 2*y % 25)
        assert (size >= 5) == ((x+z) % 5 == 2*y % 5)
        counts[size] += 1
        if (x, y, z) in ((0, 5, 10), (0, 10, 5)):
            ranks[x, y, z] = size
    assert counts == {1: 12500, 5: 2500, 25: 625}
    assert ranks == {(0, 5, 10): 25, (0, 10, 5): 5}
    return sum(counts.values())


def constants():
    assert Fraction(1414, 1000)**2 < 2 < Fraction(3, 2)**2
    # A tighter bound uses log2(5N+1) <= 15+(N-4096)/2048.
    # The derivative of log2(5N+1) is < 2/N, since ln 2 > 1/2.
    assert 5*4096 + 1 < 2**15
    a, b = Fraction(3, 2), Fraction(4, 3)
    margin = Fraction(1414, 1000) - Fraction(2, 5)
    assert a*(15 + 7) + b*(15 + Fraction(5, 2)) < margin*4096
    assert (a+b)/2048 < margin
    # First four positive terms of the series for -ln(1 - 1/2).
    assert sum(Fraction(1, k*2**k) for k in range(1, 5)) > Fraction(2, 3)


if __name__ == "__main__":
    carries()
    triples = packed_triples()
    constants()
    count = sum(quadratic_test(n) for n in (1, 2))
    print(f"Checked {count:,} two-slot differences over the unramified quadratic rings,"
          f" {triples:,} packed triples, 7 carry depths and the four-cycle constants.")
    print("Zero-threshold limiting ranks at depth 2:",
          [round(1/4 + asin(r/2)/(2*pi), 10) for r in range(3)])
