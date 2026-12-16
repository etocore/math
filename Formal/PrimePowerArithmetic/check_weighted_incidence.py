"""Offline tests for WeightedIncidence.md, using only the standard library.

The reflected boxes and the three-row matrix experiment are separate finite
models. They do not instantiate the elliptic curve or the Gaussian lattice.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd

from check_transfer_symmetry import reflect, score

if not __debug__:
    raise RuntimeError("Enable assertions")


def joint(v, w, m):
    """Directly enumerate the output pairs on a common input."""
    return len({((v[0]*t + v[1]*s) % m, (w[0]*t + w[1]*s) % m)
                for t, s in product(range(m), repeat=2)})


def box(B, p, d=3):
    """Compare every invariant diagonal weighting on a small incidence grid.

    Hold the two place variables fixed. Use each reflection orbit indicator
    as a basis weight. The incidence columns record individual matches.
    """
    assert B >= 6 and p > 2*B
    base = (0, 1) + (1,)*d
    grid = [base[:2] + g for g in product(range(B+1), repeat=d)]
    pairs = tuple(combinations(range(d), 2))
    m = p*p
    sizes = {(x, y): joint((x, 2), (y, 2), m)
             for x, y in product((1, B-1), repeat=2)}
    for (x, y), size in sizes.items():
        assert size == (m if x == y else m*m)
    transcripts, targets, marked = set(), Counter(), set()
    for mask in product((False, True), repeat=d):
        stage = reflect(base, mask, B)
        assert score(stage, B) == 0
        grams = defaultdict(Counter)
        for g in grid:
            moved = reflect(g, mask, B)
            assert score(moved, B) == score(g, B)
            orbit = tuple(min(x, B-x) for x in g[2:])
            assert orbit == tuple(min(x, B-x) for x in moved[2:])
            incidence = tuple(int(x == y) for x, y in zip(g[2:], stage[2:], strict=True))
            assert incidence == tuple(int(x == 1) for x in moved[2:])
            # The full row histogram determines all Gram entries for this orbit.
            grams[orbit][incidence] += 1
        assert len(grams) == (B//2 + 1)**d
        transcripts.add(tuple(sorted((k, tuple(sorted(v.items()))) for k, v in grams.items())))
        targets[tuple(sizes[stage[i+2], stage[j+2]] for i, j in pairs)] += 1
        # Explicitly forbidden control: weight just the row of ones.
        marked.add(tuple(int(x == 1) for x in stage[2:]))
    assert len(transcripts) == 1
    assert len(targets) == 2**(d-1) and set(targets.values()) == {2}
    assert len(marked) == 2**d
    print(f"B={B}, m={m}: {len(grams)} orbit weights, {len(transcripts)} transcript, "
          f"{len(targets)} joint-rank arrays, {len(marked)} marked controls.")


def weight_search(B, m):
    """Solve the lifted orthogonality equations, then test Gram symmetry.

    Psi = (1,1,1). M1 and M2 have column j equal to x_j U and 2 U
    respectively, with U = (1,1+m,1+2m). Use x = (1,B-1).
    """
    N = m*m
    assert gcd(2*(B-2), m) == 1
    u = (1, 1+m, 1+2*m)
    counts = Counter()
    # Eliminate w0 using U^T W Psi = 0, since u[0] is 1.
    for b, c in product(range(N), repeat=2):
        w = ((-b*u[1]-c*u[2]) % N, b, c)
        norm = sum(w) % N
        gram = sum(t*z*z for t, z in zip(w, u, strict=True)) % N
        assert (gram + norm) % N == 0
        # Both hidden choices are columns of the same system.
        symmetric = (2*gram - 2*(B-1)*gram) % N == 0
        usable = gcd(norm, N) == m
        if symmetric:
            assert norm == 0
            counts["both"] += 1
            counts["both_usable"] += usable
        # On one column the cross-Gram is a scalar, automatically symmetric.
        counts["single_usable"] += usable
        counts["single_invertible"] += usable and all(gcd(t, m) == 1 for t in w)
    assert counts["both"] == N*m and counts["both_usable"] == 0
    assert counts["single_invertible"] > 0
    assert counts["single_usable"] == N*(m*m-m)  # m prime in these two tests
    print(f"m={m}: {N*N:,} orthogonal weights, {counts['both']:,} symmetric, "
          f"{counts['both_usable']} usable on both, {counts['single_usable']:,} on one.")


def common_scale(m):
    """Check the joint-rank and lifted determinant tests against explicit units.

    Cache the kernels. Each joint image size equals m^2 / |ker v intersect ker w|.
    """
    rows = list(product(range(m), repeat=2))
    units = [a for a in range(m) if gcd(a, m) == 1]
    kernels = {v: sum(1 << i for i, (t, s) in enumerate(rows)
                      if (v[0]*t + v[1]*s) % m == 0) for v in rows}
    missed = 0
    for v in rows:
        orbit = {(a*v[0] % m, a*v[1] % m) for a in units}
        g = gcd(*v, m)
        for w in rows:
            det = v[0]*w[1] - v[1]*w[0]
            same = gcd(*w, m) == g
            answer = w in orbit
            assert answer == (same and det % (m*g) == 0)
            joint_size = m*m // (kernels[v] & kernels[w]).bit_count()
            assert answer == (joint_size == m*m // kernels[v].bit_count()
                              == m*m // kernels[w].bit_count())
            missed += same and det % m == 0 and not answer
    print(f"m={m}: {m**4:,} pairs passed, {missed:,} false positives with ordinary minor.")
    return missed


if __name__ == "__main__":
    for bound, prime in ((6, 13), (7, 17)):
        box(bound, prime)
        weight_search(bound, prime)
    assert joint((5, 10), (5, 10), 25) == 5
    assert joint((5, 10), (10, 5), 25) == 25
    assert [common_scale(m) for m in (25, 27, 32)] == [480, 912, 2238]
