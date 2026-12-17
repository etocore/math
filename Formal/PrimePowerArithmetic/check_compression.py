"""Exact checks on local exponents and reconstructed factors. Python 3.10+."""

from math import gcd, prod


def assignment(v, r):
    m, t = divmod(v, r)
    k, q = (r, m) if t <= m else (v // (m+1), m+1)
    assert 1 <= k <= r and 1 <= q and k*q <= v
    assert (r-1)*(v-1) <= (r+1)*(k-1)*q
    return k, q


def baseline(v, r):
    q = (v+r-1)//r
    return v//q, q


def score(pair):
    k, q = pair
    return (k-1)*q


def best(v, r):
    return max((assignment(v, r), baseline(v, r)), key=score)


def factors(n):
    p = 2
    while p*p <= n:
        v = 0
        while n % p == 0:
            v += 1
            n //= p
        if v:
            yield p,v
        p += 1
    if n > 1:
        yield n,1


def compress(n, r):
    buckets = [1]*r
    rad = w = 1
    for p,v in factors(n):
        k,q = best(v,r)
        buckets[k-1] *= p**q
        w *= p**(v-k*q)
        rad *= p
    assert w*prod(u**k for k,u in enumerate(buckets,1)) == n
    assert all(gcd(u,z)==1 for i,u in enumerate(buckets) for z in buckets[:i])
    captured = prod(u**i for i,u in enumerate(buckets))
    assert (n//rad)**(r-1) <= captured**(r+1)
    return captured


if __name__ == "__main__":
    gain = total = 0
    for r in range(1,65):
        for v in range(1,4097):
            gain += score(best(v,r)) > score(baseline(v,r))
            total += 1
        if r >= 3 and r % 2:
            v = r+2
            assert max((k-1)*(v//k) for k in range(1,r+1)) == r-1
    print(total, "local comparisons,", gain, "strict improvements")
    for r in range(1,10):
        for n in range(1,2001):
            compress(n,r)
    print("18000 reconstructed factorizations and radical inequalities checked")
    r,v = 1200,1201
    print("r =",r,"v =",v,"baseline and improved scores",score(baseline(v,r)),score(best(v,r)))
    assert score(baseline(v,r))==1198 and score(best(v,r))==1199
    print("PASS")
