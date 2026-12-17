"""Offline checks on hidden sector names. No device, timing or optical assumptions."""
from itertools import product
from math import gcd, prod
from random import Random


def factors(m):
    """Yield (prime, maximal prime power)."""
    p = 2
    while m > 1:
        q = 1
        while m % p == 0:
            m //= p
            q *= p
        if q > 1:
            yield p, q
        p += 1


def period(m, a, b):
    return m // gcd(m, a - b)


def minimum(m):
    return max([2] + [q - q // p for p, q in factors(m)])


def profile(m, x, k):
    return tuple(period(m, x, y) for y in range(k))


def passive(m):
    k = minimum(m)
    names = list(range(m))
    Random(1000 + m).shuffle(names)  # sector -> opaque ID
    data = {names[x]: profile(m, x, k) for x in range(m)}
    lookup = {profile(m, x, k): x for x in range(m)}
    assert len(lookup) == m
    decoded = {i: lookup[row] for i, row in data.items()}
    assert all(decoded[i] == x for x, i in enumerate(names))
    assert (len({row[:2] for row in data.values()}) == m) == (12 % m == 0)
    if k > 2:
        assert len({row[:-1] for row in data.values()}) < m
    for x, y in product(range(m), repeat=2):
        t = period(m, x, y)
        for _, q in factors(m):
            assert gcd(q, t) == period(q, x, y)


def obstruction():
    # A CRT relabeling that even fixes the consecutive marks 0,...,4.
    for m, q, r, s, k in [(105, 7, 5, 6, 5), (72, 9, 5, 8, 5),
                          (105, 5, 2, 4, 2)]:
        def swap(x):
            new = {r: s, s: r}.get(x % q, x % q)
            other = m // q
            return (x + other * pow(other, -1, q) * (new - x)) % m

        perm = [swap(x) for x in range(m)]
        assert perm[:k] == list(range(k)) and sorted(perm) == list(range(m))
        assert all(period(m, a, b) == period(m, perm[a], perm[b])
                   for a, b in product(range(m), repeat=2))
        assert any(perm[(x + 1) % m] != (perm[x] + 1) % m for x in range(m))
        if q == 5:
            assert perm[2] == 44 and perm[4] == 67
            assert (perm[1] + perm[1]) % m == 2 != perm[2]
            assert perm[2] ** 2 % m == 46 != perm[4]


def check_all_mark_sets():
    """For small rings compare the coverage test with actual separation."""
    count = 0
    for m in range(2, 17):
        rows = [profile(m, x, m) for x in range(m)]
        channels = list(factors(m))
        best = m
        for mask in range(3, 1 << m, 4):
            marks = [i for i in range(m) if mask >> i & 1]
            separated = len({tuple(row[i] for i in marks) for row in rows}) == m
            covered = True
            for p, q in channels:
                unseen = set(range(q)).difference(x % q for x in marks)
                covered &= len({x % (q // p) for x in unseen}) == len(unseen)
            assert covered == separated
            if separated:
                best = min(best, len(marks))
            count += 1
        assert best == minimum(m)
    assert count == 32767


def count_105():
    """Enumerate every labeling preserving the periods and both anchors."""
    from itertools import permutations
    primes = (3, 5, 7)
    choices = [[(0, 1) + perm for perm in permutations(range(2, p))]
               for p in primes]
    # Coordinates are used by the verification oracle alone.
    join = {tuple(x % p for p in primes): x for x in range(105)}
    signatures = set()
    products = set()
    successors = set()
    for a, b, c in product(*choices):
        image = [join[a[x % 3], b[x % 5], c[x % 7]] for x in range(105)]
        inverse = [0] * 105
        for x, y in enumerate(image):
            inverse[y] = x
        successors.add(bytes(inverse[(x+1) % 105] for x in image))
        products.add(bytes(inverse[x*y % 105] for x in image for y in image))
        signatures.add(tuple(image))
    assert (len(signatures), len(successors), len(products)) == (720, 720, 180)
    assert [len({profile(105, x, k) for x in range(105)}) for k in range(2, 7)] == [
        27, 48, 75, 90, 105]


def instrument(q, names):
    """Simulate two clocks by stepping. A mask groups all IDs at a target sector.

    Batch all trigger and target comparisons for a launch. Each key is a mask of
    trigger IDs. Each value is the mask of target IDs with a simultaneous hit.
    """
    masks = [0] * q
    for x, i in enumerate(names):
        masks[x % q] |= 1 << i
    at = {i: masks[x % q] for x, i in enumerate(names)}
    # The detector may use hidden phases, the decoder only sees ID masks.
    phases = {mask: x for x, mask in enumerate(masks)}

    def launch(start, stride):
        pos, step = phases[at[start]], phases[at[stride]]
        ref = 0
        hits = {}
        for _ in range(q):
            hits[masks[ref]] = masks[pos]
            ref = (ref + 1) % q
            pos = (pos + step) % q
        assert ref == 0 and pos == phases[at[start]] and len(hits) == q
        return {b: hits[key] for b, key in at.items()}

    return launch


def collect(instruments, start, stride):
    rows = [launch(start, stride) for launch in instruments]
    for trigger in rows[0]:
        mask = rows[0][trigger]
        for row in rows[1:]:
            mask &= row[trigger]
        assert mask.bit_count() == 1
        yield trigger, mask.bit_length() - 1


def active(m, bound=None):
    names = list(range(m))
    Random(2000 + m).shuffle(names)
    zero, one = names[:2]
    moduli = [q for _, q in factors(m)]
    assert prod(moduli) == m
    devices = [instrument(q, names) for q in moduli]
    # Even the restricted launch (start=one, stride=one) gives a successor.
    successor = dict(collect(devices, one, one))
    path = [zero]
    for _ in range(m - 1):
        path.append(successor[path[-1]])
    assert path == names and successor[path[-1]] == zero

    # Compare each recovered ID with an independent arithmetic oracle.
    values = range(m) if bound is None else range(-bound, bound + 1)
    if bound is not None:
        assert m > 2 * max(2 * bound, bound**2)
    for a in values:
        x = names[a % m]
        plus = dict(collect(devices, x, one))
        times = dict(collect(devices, zero, x))
        for b in values:
            y = names[b % m]
            assert plus[y] == names[(a + b) % m]
            assert times[y] == names[a * b % m]
            if bound is not None:
                for out, expected in ((plus[y], a + b), (times[y], a*b)):
                    z = path.index(out)
                    assert (z if 2*z < m else z-m) == expected
    return len(values)**2


if __name__ == "__main__":
    for m in range(2, 161):
        passive(m)
    assert (minimum(12), minimum(105), minimum(2**20)) == (2, 6, 524288)
    obstruction()
    count_105()
    check_all_mark_sets()
    assert len({(3*t) % 105 for t in range(105)}) == 35
    total = sum(active(m) for m in (12, 60, 72, 105, 315))
    signed = active(1155, 23)
    print(f"TrajectoryRing passed. 159 passive rings, 3 swaps, 720 labelings at 105, "
          f"{total} modular and {signed} signed pairs, both operations.")
