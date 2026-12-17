"""Exact small certificates for MidpointTensor.md, Python 3.10+ and Std lib."""
from collections import Counter
from itertools import product
from math import gcd

if not __debug__:
    raise RuntimeError("Enable assertions")


def support(p, n, r):
    q = p**n
    return [(x, y, z) for x, y in product(range(q), repeat=2)
            for z in range((x+y) % p**r, q, p**r)]


def images():
    count = 0
    for p, n in [(2, 3), (3, 2), (5, 1)]:
        q = p**n
        words = list(product(range(q), repeat=3))
        codes = {p**r: set(support(p, n, r)) for r in range(n+1)}
        for a, b, c in words:
            fibers = Counter(((x+a*z) % q, (y+c*z) % q, (x+y+2*b*z) % q)
                             for x, y, z in words)
            divisor = gcd(q, 2*b-a-c)
            assert fibers.keys() == codes[divisor]
            assert set(fibers.values()) == {divisor}
            assert len(fibers)*divisor == q**3
            count += 1
    return count


def exponent(n, r, s, k, ell):
    return max(0, ell*(3*n-s)-k*(3*n-r), 2*n*(ell-k))


def digits(v, p, n):
    return [(v//p**i) % p for i in range(n)]


def pack(ds, p):
    return sum(a*p**i for i, a in enumerate(ds))


def solve(cols, j, leaf, p):
    """Complete digit j with all lower digits known."""
    sign = (1, 1, -1)
    cols[leaf][j] = 0
    diff = sum(t*pack(d[:j+1], p) for t, d in zip(sign, cols))
    assert diff % p**j == 0
    cols[leaf][j] = (-sign[leaf]*(diff//p**j)) % p


def digit_preimage(p, n, r, s, k, target):
    """Return the direct summand and the unique selected source anchor."""
    ell = len(target)
    m = min(k, ell)
    src = [[digits(a, p, n) for a in block] for block in target[:m]]
    src.extend([[0]*n for _ in range(3)] for _ in range(k-m))
    # Each spare block supplies both low x,y strings and all high digits.
    supply = iter((i, j, leaf) for i in range(m, k) for j in range(n)
                  for leaf in range(2 if j < r else 3))
    names = list(target[m:])  # Whole target blocks supplied by the summand.
    for i in range(m):
        for j in range(s, r):
            slot = next(supply, None)
            if slot is None:
                leaf = 2
                names.append(src[i][leaf][j])
            else:
                spare, offset, leaf = slot
                src[spare][leaf][offset] = src[i][leaf][j]
            solve(src[i], j, leaf, p)
    for i in range(m, k):
        for j in range(r):
            solve(src[i], j, 2, p)
    return tuple(names), tuple(tuple(pack(ds, p) for ds in block) for block in src)


def coset_preimage(p, n, r, s, k, target):
    """k < ell and r < s. Work inside H = (Z/p^s)^ell."""
    ell = len(target)
    b, d = k*(n-r), ell*(n-s)
    # L has coordinate lengths r+extra[i] for i<k, then zero.
    extra = digits_to_assign = max(0, b-d)
    lengths = []
    for _ in range(k):
        take = min(extra, s-r)
        lengths.append(r+take)
        extra -= take
    assert extra == 0
    step = [p**(s-u) for u in lengths+[0]*(ell-k)]
    low = [[v % p**s for v in leaf] for leaf in zip(*target)]
    base = [[v % m for v, m in zip(row, step)] for row in low[:2]]
    # The third representative must be the sum, including its carries.
    base.append([a+b for a, b in zip(*base)])
    names = [tuple(base[0]), tuple(base[1])]
    src = []
    for leaf, row, origin in zip(zip(*target), low, base):
        offset = [(v-u) % p**s for v, u in zip(row, origin)]
        assert all(v % m == 0 for v, m in zip(offset, step))
        scaled = [v//m for v, m in zip(offset[:k], step)]
        high = [a for v in leaf for a in digits(v//p**s, p, n-s)]
        high += [a for v, t in zip(scaled, lengths) for a in digits(v//p**r, p, t-r)]
        assert len(high) == d+digits_to_assign
        names.append(tuple(high[b:]))
        src.append([v % p**r + p**r * pack(high[i*(n-r):(i+1)*(n-r)], p)
                    for i, v in enumerate(scaled)])
    return tuple(names), tuple(zip(*src))


def check_maps(p, n, r, s, k, ell):
    """Infer the four partial basis maps from the proposed preimages.

    The anchor sends unselected basis elements to zero. Each leaf receives
    only its own k input symbols and the name of the direct summand.
    """
    encode = coset_preimage if k < ell and r < s else digit_preimage
    cells = Counter()
    anchors = set()
    local = [{}, {}, {}]
    for out in product(support(p, n, s), repeat=ell):
        name, src = encode(p, n, r, s, k, out)
        assert len(src) == k and all(len(row) == 3 for row in src)
        assert all(0 <= v < p**n for row in src for v in row)
        assert all((x+y-z) % p**r == 0 for x, y, z in src)
        assert (name, src) not in anchors
        anchors.add((name, src))
        cells[name] += 1
        for table, a, b in zip(local, zip(*src), zip(*out)):
            assert table.setdefault((name, a), b) == b
    expected = p**exponent(n, r, s, k, ell)
    assert len(cells) == expected
    assert set(cells.values()) == {p**(ell*(3*n-s)) // expected}
    return len(anchors)


def conversions():
    tests = set()
    for p, n in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (5, 1)]:
        for r, s in product(range(n+1), repeat=2):
            for k, ell in product(range(1, 4), repeat=2):
                if p**(ell*(3*n-s)) <= 5000:
                    tests.add((p, n, r, s, k, ell))
    # Strict intermediate subgroup, with and without free high symbols.
    tests.update([(2, 2, 0, 1, 2, 3), (2, 3, 1, 3, 1, 2),
                  (2, 3, 2, 1, 3, 2), (3, 2, 2, 2, 1, 2)])
    checked = sum(check_maps(*args) for args in sorted(tests))
    assert exponent(65, 65, 64, 130, 129) == 0
    assert exponent(65, 65, 64, 130, 130) == 130
    assert exponent(65, 65, 64, 131, 130) == 0
    assert exponent(65, 65, 64, 1, 1) == 1
    assert exponent(65, 64, 65, 1, 1) == 0
    return len(tests), checked


if __name__ == "__main__":
    print("Midpoint image tables:", images())
    maps, terms = conversions()
    print(f"Verified {maps} four-party restrictions on {terms} target terms.")
