"""Standalone regression tests for the one-bit decoder. Python 3.10+."""
from itertools import combinations, permutations
from random import Random

from unit_path import _path, decode, recover_path, walk_distinct


def check_failure(action):
    try:
        action()
    except ValueError:
        return
    raise AssertionError("Expected the invalid input to be rejected")


def check_all_matchings(length):
    # Every undirected error set of maximum degree one is a matching.
    # At t=1 the minimum permitted multiplicity is three.
    n = 3 * length
    groups = [7 << (3 * i) for i in range(length)]
    rows = [sum(1 << j for j in range(n) if abs(i // 3 - j // 3) <= 1)
            for i in range(n)]

    def visit(mask):
        if not mask:
            order = _path(rows, 1)
            assert order == groups or order[::-1] == groups
            return 1
        a = mask & -mask
        i = a.bit_length() - 1
        mask ^= a
        total = visit(mask)
        choices = mask
        while choices:
            b = choices & -choices
            choices ^= b
            j = b.bit_length() - 1
            rows[i] ^= b
            rows[j] ^= a
            total += visit(mask ^ b)
            rows[i] ^= b
            rows[j] ^= a
        return total

    count = visit((1 << n) - 1)
    assert count == {9: 2620, 12: 140152}[n]
    print(count, "matchings checked on", n, "identifiers")


def check_windows():
    rng = Random(122026)
    peak = 0
    for trial in range(100):
        t = trial % 6
        length = 3 + trial % 28
        lo = rng.randrange(2 - length, 1)
        values = [x for x in range(lo, lo + length)
                  for _ in range(2 * t + 1 + rng.randrange(5))]
        rng.shuffle(values)
        n = len(values)
        peak = max(n, peak)
        ids = [rng.randbytes(12) for _ in values]
        truth = dict(zip(ids, values))
        marks = {x: i for i, x in truth.items()}

        # In the generator only, compute the OR of prime-layer witnesses.
        primes = [p for p in range(2, length) if all(p % d for d in range(2, p))]
        far_bit = [d > 0 and any(d % p == 0 for p in primes) for d in range(length)]
        assert far_bit == [d > 1 for d in range(length)]
        errors = set()
        for _ in range(t):
            rng.shuffle(ids)
            errors.update(frozenset(pair) for pair in zip(ids[::2], ids[1::2]))
        rng.shuffle(ids)
        seen = set()

        def oracle(x, y):
            pair = frozenset((x, y))
            assert x != y and pair not in seen
            seen.add(pair)
            return far_bit[abs(truth[x] - truth[y])] ^ (pair in errors)

        recovered = decode(ids, oracle, marks[0], marks[1], errors=t)
        assert recovered == truth
        assert len(seen) == n * (n - 1) // 2
        aliases = {x: {i for i in ids if recovered[i] == x} for x in set(values)}
        for x, y in combinations(list(ids)[:10], 2):
            for op in (int.__add__, int.__mul__):
                result = aliases.get(op(recovered[x], recovered[y]), set())
                assert result == {i for i in ids if truth[i] == op(truth[x], truth[y])}
    print("100 scrambled windows checked, up to", peak, "identifiers and 5 errors per row")


def check_radius():
    # Move one alias of zero to one, changing just m unordered pairs.
    for m in range(1, 13):
        n = 3 * m + 1
        truth = [0] * (m + 1) + [1] * m + [2] * m
        other = truth.copy()
        other[m] = 1
        pairs = list(combinations(range(n), 2))
        words = [{(x, y) for x, y in pairs if abs(z[x] - z[y]) > 1}
                 for z in (truth, other)]
        diff = sorted(words[0] ^ words[1])
        assert len(diff) == m and all(m in p for p in diff)
        received = words[0] ^ set(diff[:m // 2])
        for word in words:
            delta = received ^ word
            assert max(sum(i in p for p in delta) for i in range(n)) <= (m + 1) // 2
        assert truth[0] == other[0] == 0 and truth[-m - 1] == other[-m - 1] == 1
    print("Sharpness witnesses checked for multiplicities 1 through 12")


def check_walk():
    count = 0
    for n in range(3, 10):
        worst = 0
        for order in permutations(range(2, n)):
            path = (0, 1) + order
            position = {x: i for i, x in enumerate(path)}
            queries = []

            def far(x, y):
                queries.append((x, y))
                return abs(position[x] - position[y]) > 1

            assert walk_distinct(range(n), far, 0, 1) == path
            worst = max(worst, len(queries))
            count += 1
        assert worst == (n - 2) * (n - 3) // 2
        assert (n - 2) ** 2 // 4 <= worst
    print(count, "anchored permutations checked, including the worst query counts")


def check_boundaries():
    far = lambda x, y: abs(x - y) > 1
    # A noisy table that forces the endpoint-splitting branch at both ends.
    def merged(x, y):
        return (abs(x // 3 - y // 3) > 1) ^ ((x, y) in {(0, 6), (5, 11)})
    assert decode(range(12), merged, 3, 6, errors=1) == {i: i // 3 - 1 for i in range(12)}
    assert decode([2, 1, 0], far, 1, 0) == {2: -1, 1: 0, 0: 1}
    check_failure(lambda: recover_path(range(2), far))
    check_failure(lambda: recover_path(range(8), lambda x, y: False))
    check_failure(lambda: recover_path(range(5), lambda x, y: True))
    check_failure(lambda: recover_path(range(5), lambda x, y: 2))
    check_failure(lambda: recover_path(range(5), far, errors=-1))
    check_failure(lambda: recover_path([0, 1, 1, 2], far))
    check_failure(lambda: decode(range(5), far, 0, 3))
    check_failure(lambda: decode(range(5), far, 0, 6))
    check_failure(lambda: decode(range(5), far, 0, 1, errors=1))
    print("Boundary cases and forced endpoint merges passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_boundaries()
    check_radius()
    check_walk()
    check_windows()
    for size in (3, 4):
        check_all_matchings(size)
    print("PASS")
