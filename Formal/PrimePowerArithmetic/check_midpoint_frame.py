"""Finite controls for the rank observations in MidpointFrame.md."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import factorial, isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")


def check_words():
    # A subspace is a bit set of vectors in the binary four-space.
    def extend(a, x):
        return a | sum(1 << (i ^ x) for i in range(16) if (a >> i) & 1)

    spaces = {1}
    for _ in range(4):
        spaces |= {extend(a, x) for a in spaces for x in range(16)}
    assert len(spaces) == 67
    rank = {a: a.bit_count().bit_length()-1 for a in spaces}
    join = {}
    for a, b in product(spaces, repeat=2):
        v = a
        for i in range(16):
            if b >> i & 1 and not (v >> i & 1):
                v = extend(v, i)
        join[a, b] = v

    count = nonzero = terms = 0
    for a, b, c in combinations_with_replacement(sorted(spaces), 3):
        if not (rank[a] == rank[b] == rank[c] and rank[a&b] == rank[b&c] == rank[a&c]):
            continue
        count += 1
        lo = join[join[a&b, b&c], a&c]
        hi = join[a, b] & join[b, c] & join[a, c]
        nonzero += lo != hi
        # Simultaneously evaluate the same word under two generating swaps.
        states = [(a, b, a), (b, a, c), (c, c, b)]
        seen = set(states)
        i = 0
        while i < len(states):
            x = states[i]
            assert rank[x[0]] == rank[x[1]] == rank[x[2]]
            terms += 1
            for y in states[:i]:
                for z in (tuple(u&v for u, v in zip(x, y)),
                          tuple(join[u, v] for u, v in zip(x, y))):
                    if z not in seen:
                        seen.add(z)
                        states.append(z)
            i += 1
    assert nonzero > 0
    print(f"Equal-rank triples up to order: {count}, nontrivial diamonds: {nonzero}, "
          f"simultaneous word states: {terms}")


def atan_bounds(q):
    # Alternating series with an even number of terms.
    lo = sum(Q((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(20))
    return lo, lo+Q(1, 41*q**41)


def root_bounds(q):
    scale = 10**30
    v = isqrt(q.numerator*scale**2 // q.denominator)
    return Q(v, scale), Q(v+1, scale)


def tail(r, pi_lo, pi_hi):
    t = Q(325, 195+2*r)
    # 1/2 - sqrt(t/(2*pi)) times the integral of exp(-t*x^2/2) on [0,1].
    lo = sum((-t/2)**k / (factorial(k)*(2*k+1)) for k in range(24))
    hi = lo + (t/2)**24 / (factorial(24)*49)
    return (Q(1, 2) - root_bounds(t/(2*pi_lo))[1]*hi,
            Q(1, 2) - root_bounds(t/(2*pi_hi))[0]*lo)


def check_tails():
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    values = [tail(r, 16*a-4*d, 16*b-4*c) for r in range(66)]
    assert all(0 < lo < hi < 1 and hi-lo < Q(1, 10**22) for lo, hi in values)
    gaps = [(c-b, d-a) for (a, b), (c, d) in zip(values, values[1:])]
    assert all(b > c for (b, _), (_, c) in zip(gaps, gaps[1:]))
    lo, hi = gaps[-1]
    assert Q("0.00074682322015") < lo < hi < Q("0.00074682322016")
    print("All 66 ambient Gaussian ranks separated. Smallest gap > 0.00074682322015.")


if __name__ == "__main__":
    check_words()
    check_tails()
