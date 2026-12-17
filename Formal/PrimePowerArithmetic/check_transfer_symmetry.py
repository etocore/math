"""Finite checks of the labelled rows and the arithmetic of the extra queries.

The small boxes test the input to the lattice proof. They do not simulate the
Gaussian lattice, select primes for the source theorem, or enumerate its grid.
"""
from fractions import Fraction
from itertools import product
from math import prod


def score(g, B):
    return sum((i + 1) * (x - 1) * (x - B + 1) for i, x in enumerate(g[2:]))


def reflect(g, mask, B):
    return g[:2] + tuple(B - x if bit else x for bit, x in zip(mask, g[2:], strict=True))


def active(g, stage, eq):
    # Only supported coordinates. The two place columns in each stage
    # read H and U. Each stage adds exactly one active copy of the variables.
    return (g, eq, g[:2] * 2, (g,) * (stage + 1), 0)


def move(row, mask, B):
    g, eq, places, copies, unit = row
    return (reflect(g, mask, B), eq, places,
            tuple(reflect(copy, mask, B) for copy in copies), unit)


def rows(B, d, p):
    assert p > 2 * B and B >= 6
    seed = (0,) * d
    # H, U are held fixed. Their sample residues need not belong to the grid.
    start = (p - 1, 1) + (1,) * (d - 2)
    masks = list(product((False, True), repeat=d - 2))
    box = list(product(range(B + 1), repeat=d))
    for stage in range(2):
        cells = [active(g, stage, score(g, B)) for g in [seed, *box]]
        grid = set(cells)
        assert len(grid) == (B + 1) ** d
        for mask in masks:
            target = reflect(start, mask, B)
            assert score(target, B) == 0
            assert move(active(start, stage, 0), mask, B) == active(target, stage, 0)
            transported = {move(row, mask, B) for row in cells}
            assert transported == grid
            if any(mask):
                assert move(cells[0], mask, B) != cells[0]
                # Deleting the zero point (including its duplicate) breaks symmetry.
                assert {move(row, mask, B) for row in cells[2:]} != grid - {cells[0]}
            for j, bit in enumerate(mask, 2):
                x = target[j]
                assert len({0, x % p, 2}) == 3
                assert (2 * x - 2) % p != 0 if bit else (2 * x - 2) % (p ** 65) == 0
                assert [g for g in range(B + 1) if (x - g) % (p ** 65) == 0] == [x]
                assert (x != 1) == bit
    return 2 * len(masks) * len(box)


def cutoffs():
    total = 0
    for p, depth in ((2, 5), (3, 4), (5, 3)):
        modulus = p ** depth
        for delta in range(1, modulus):
            j = next(i for i in range(depth) if delta % (p ** (i + 1)))
            assert delta % (p ** j) == 0 and (delta // (p ** j)) % p
            weight = Fraction(p ** (j + 1), modulus)
            for eps, N in ((Fraction(1, 32), 2), (Fraction(1, 300), Fraction(737, 3))):
                for c in (9 * eps, Fraction(1, 3)):
                    assert 7 * eps + 2 * eps <= c and c + 3 * eps + 1 / Fraction(N) <= 1
                    power = (c * N) // weight + 1
                    assert c * N < power * weight <= c * N + 1
                    assert power * weight + 3 * eps * N <= N
                    assert pow(delta // (p ** j), power, p)
                    total += 1
    return total


def budgets():
    # Values at the low end of the abstract inequalities, independent of J.
    count = 0
    for d, B, F in product((1, 2, 4, 16), (6, 7, 31), (4, 8, 32)):
        R = (B + 1) ** d
        m = (R + 1) * F * F
        entries = d * (B + 1)
        assert entries <= R
        assert 21 * m * m * R + 14 * m * m * entries <= 35 * m ** 3
        error = Fraction(21 * F, 1200 * m ** 4)
        assert Fraction(1, R) + error < Fraction(1, 2) < 1 - error
        count += 1
    return count


if __name__ == "__main__":
    for B, p in ((6, 13), (7, 17)):
        assert all(prod(x - t for t in range(B + 1)) % p == 0 for x in range(B + 1))
        assert prod(B + 1 - t for t in range(B + 1)) % p != 0
    points = rows(6, 4, 13) + rows(7, 4, 17)
    print(f"Transfer symmetry passed for {points:,} grid transports, "
          f"{cutoffs()} digit cutoffs and {budgets()} size/error checks.")
