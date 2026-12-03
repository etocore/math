"""Small exact-arithmetic operations; no third-party dependencies or floats."""
from fractions import Fraction as Q
from math import isqrt

Matrix = list[list[Q]]


def transpose(a: Matrix) -> Matrix:
    return [list(row) for row in zip(*a)]


def mul(a: Matrix, b: Matrix) -> Matrix:
    if not a or not b or any(len(row) != len(b) for row in a):
        raise ValueError("incompatible matrix product")
    if any(len(row) != len(b[0]) for row in b):
        raise ValueError("ragged matrix")
    return [[sum((x * y for x, y in zip(row, col)), Q(0))
             for col in zip(*b)] for row in a]


def sub_scaled(a: Matrix, scale: Q, b: Matrix) -> Matrix:
    if len(a) != len(b) or any(len(x) != len(y) for x, y in zip(a, b)):
        raise ValueError("incompatible matrix difference")
    return [[x - scale * y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def det2(a: Matrix) -> Q:
    if len(a) != 2 or any(len(row) != 2 for row in a):
        raise ValueError("expected a 2-by-2 matrix")
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def spd2(a: Matrix) -> bool:
    return (len(a) == 2 and all(len(row) == 2 for row in a)
            and a == transpose(a) and a[0][0] > 0 and det2(a) > 0)


def hankels(c: list[Matrix]) -> tuple[Matrix, Matrix]:
    def block(a: Matrix, b: Matrix, d: Matrix) -> Matrix:
        return [x + y for x, y in zip(a, b)] + [x + y for x, y in zip(b, d)]
    return block(c[0], c[1], c[2]), block(c[1], c[2], c[3])


def compress(a: Matrix, p: Matrix) -> Matrix:
    return mul(mul(transpose(p), a), p)


def pencil_polynomial(a: Matrix, b: Matrix) -> tuple[Q, Q, Q]:
    if a != transpose(a) or b != transpose(b):
        raise ValueError("expected symmetric pencil")
    return (det2(b), -(a[0][0] * b[1][1] + a[1][1] * b[0][0]
                      - 2 * a[0][1] * b[0][1]), det2(a))


def sqrt_bounds(value: Q, bits: int = 120) -> tuple[Q, Q]:
    """Untrusted proposal; root_intervals checks the resulting inequalities."""
    if value < 0 or type(bits) is not int or not 0 <= bits <= 4096:
        raise ValueError("invalid square-root proposal")
    k = isqrt((value.numerator << (2 * bits)) // value.denominator)
    lo = Q(k, 1 << bits)
    return lo, lo if lo * lo == value else Q(k + 1, 1 << bits)


def root_intervals(a: Q, b: Q, c: Q, lo: Q, hi: Q) -> list[list[Q]]:
    """Exact acceptance predicates match QuadraticWitness.Valid in Lean."""
    disc = b * b - 4 * a * c
    if not (a > 0 and 0 <= lo <= hi and lo * lo <= disc <= hi * hi):
        raise ValueError("invalid discriminant square-root witness")
    return [[(-b - hi) / (2 * a), (-b - lo) / (2 * a)],
            [(-b + lo) / (2 * a), (-b + hi) / (2 * a)]]
