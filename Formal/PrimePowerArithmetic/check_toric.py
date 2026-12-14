"""Exact tests of the two-monomial family. Python 3 standard library."""
from itertools import product


def triangular_targets(A, D):
    """Exponent numerators on the grid with denominator 6D."""
    a, b, c, d = A
    n = 6 * D
    return {(i, j) for i, j in product(range(n), repeat=2)
            if ((a*i+b*j) % n, (c*i+d*j) % n) in {(D, n-D), (n-D, D)}}


def primes(n):
    for p in range(2, n+1):
        if all(p % j for j in range(2, p)):
            yield p


def v(p, x):
    assert x
    n = 0
    while x % p == 0:
        x //= p
        n += 1
    return n


def loss(A, p, t):
    a, b, c, d = A
    cols = [(1, 0, 0), (0, 1, 0), (a, c, t), (b, d, t)]
    best = 0
    for i, (x, y, w) in enumerate(cols):
        for u, z, k in cols[:i]:
            det = x*z - y*u
            if det:
                best = max(best, w + k - v(p, det))
    return 2*t - best


def main(B=3):
    matrices = 0
    total = 0
    for A in product(range(-B, B+1), repeat=4):
        a, b, c, d = A
        D = abs(a*d-b*c)
        if not D:
            continue
        recovered = 1
        for p in primes(2*B*B):
            recovered *= p**loss(A, p, (2*B*B).bit_length())
        pairs = triangular_targets(A, D)
        assert D == recovered and len(pairs) == 2*D
        assert 1+len(pairs) <= 1+4*B*B
        matrices += 1
        total += len(pairs)
    print(f"PASS: {matrices} nonsingular matrices, {total} torsion points counted across curves")


if __name__ == "__main__":
    main()
