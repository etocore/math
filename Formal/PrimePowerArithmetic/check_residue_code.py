"""Finite controls for ResidueCode.md. Python 3.10+, no packages."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, floor, factorial, prod, sqrt, erfc, exp, pi
from random import Random
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Enable assertions")


def determinant(cols):
    if not cols:
        return 1
    return sum((-1)**i * c[0] * determinant([v[1:] for v in cols[:i]+cols[i+1:]])
               for i, c in enumerate(cols))


def val(x, p):
    assert x
    k = 0
    while x % p == 0:
        x //= p
        k += 1
    return k


def bases(V, p):
    r = len(V[0])
    return {I: val(D, p) for I in combinations(range(len(V)), r)
            if (D := determinant([V[i] for i in I]))}


def opt(B, y):
    return max(sum(y[i] for i in I) - k for I, k in B.items())


@lru_cache(maxsize=8192)
def image(V, p, m):
    # Directly count distinct output tuples, without using matrix rank.
    r = len(V[0])
    mods = [p**s for s in m]
    words = {tuple(sum(a*b for a,b in zip(x,v)) % n for v,n in zip(V,mods))
             for x in product(range(max(mods)), repeat=r)}
    e = val(len(words), p)
    assert len(words) == p**e
    return e


def cuts(V, p, y, C, N, check=None):
    """Exact integral from actual sites. Each cut retains the deepest prefix."""
    sites = [[max(0, min(1, a+C+1-s)) for s in range(1,N+1)] for a in y]
    breaks = sorted({0, 1, *(u for row in sites for u in row)})
    score = 0
    for l,h in zip(breaks, breaks[1:]):
        t = (l+h)*Q(1,2)
        m = tuple(sum(u>t for u in row) for row in sites)
        assert m == tuple(floor(a+C+1-t) for a in y)
        height = image(V, p, m)
        if check is not None:
            assert height == opt(check, m)
            best = [I for I,k in check.items() if sum(y[i] for i in I)-k==opt(check,y)]
            assert all(sum(m[i] for i in I)-check[I]==height for I in best)
        score += (h-l)*height
    return score - C*len(V[0])


def walls(V,p,b,a):
    r = len(V[0])
    bound = factorial(r)*max(abs(z) for v in V for z in v)**r
    K = 0
    while p**(K+1) <= bound:
        K += 1
    return sorted({Q(q-b[i]+b[j],a[i]-a[j]) for i,j in combinations(range(len(V)),2)
                   if a[i]!=a[j] for q in range(-K,K+1)})


def finite():
    rng = Random(127)
    total = segments = 0
    for p,r,N in [(2,1,4),(3,1,3),(2,2,3),(3,2,2),(2,3,2)]:
        for _ in range(60):
            I = tuple(tuple(int(i==j) for i in range(r)) for j in range(r))
            V = I + tuple(tuple(rng.randrange(-4,5) for i in range(r)) for j in range(3))
            B = bases(V,p)
            y = [Q(rng.randrange(N*4+1),4)-1 for v in V]
            assert cuts(V,p,y,1,N,B) == opt(B,y)
            a = [Q(rng.randrange(4),3) for v in V]
            z = walls(V,p,y,a)
            # Test affine dependence on each piece, including beyond outer walls.
            z = [min(z+[0])-8]+z+[max(z+[0])+8]
            def value(t):
                return opt(B,[u+t*v for u,v in zip(y,a)])
            for l,h in zip(z,z[1:]):
                assert value(l)+value(h)==2*value((l+h)/2)
                segments += 1
            total += 1
    print(f"Exact checks: {total} rational placements and {segments} affine intervals")


def example():
    V = ((1,0),(0,1),(1,2))
    B = bases(V,2)
    phi = exp(-.5)/sqrt(2*pi)
    q = erfc(1/sqrt(2))/2
    # The only active wall is 1. Use both conditional normal means.
    expected = 2+phi-q
    result = 0
    for prob, t in ((1-q,-phi/(1-q)),(q,phi/q)):
        price = cuts(V,2,[2,0,t],1,3)
        assert abs(price-opt(B,[2,0,t])) < 1e-12
        result += prob*price
    assert abs(result-expected) < 1e-12
    print(f"Gaussian example, floating point: {result:.12f}")
    # Control. Equal offsets sharing one rounding variable stay equal.
    # Two independent coins give a strictly larger expected maximum.
    assert sum(max(x,y) for x,y in product(range(2), repeat=2)) == 3
    assert cuts(((1,),(1,)),2,[Q(1,2)]*2,0,1)==Q(1,2)


if __name__=="__main__":
    finite()
    example()
