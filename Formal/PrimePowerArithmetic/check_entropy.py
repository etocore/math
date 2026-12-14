"""Exact checks of the two-row entropy bound after exponentiation."""
from fractions import Fraction as Q
from itertools import combinations, product
from check_rigidity import flags


def factors(n):
    p = 2
    while p*p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        yield n


def check(cols, offsets):
    bases = []
    for i,j in combinations(range(len(cols)),2):
        a,c = cols[i]
        b,d = cols[j]
        delta = abs(a*d-b*c)
        if delta:
            bases.append((offsets[i]+offsets[j],i,j,delta,abs(a*d),abs(b*c)))
    global_score,i,j,D,u,v = max(bases)
    # The sum of losses is supported on the prime divisors of the chosen minor.
    loss = 1
    for p in factors(D):
        gap = global_score - flags(cols, list(map(Q,offsets)), p)
        assert gap >= 0 and gap.denominator == 1
        loss *= p**int(gap)
    # Raise exp(size + H/2) to u+v to remove the rational exponents.
    n = u+v
    rhs = Q(1)
    for h in (u,v):
        if h:
            rhs *= Q(h,1)**h * Q(n,h)**h
    assert rhs == n**n
    assert D % loss == 0 and loss**n <= rhs
    return (global_score, i, j, D, loss, n)


def main():
    eye = [(1,0),(0,1)]
    assert check(eye+[(1,1),(1,-1)],[0,0,2,2]) == (4,2,3,2,2,2)
    tests = tight = 0
    for a,b,c,d in product(range(-3,4), repeat=4):
        for offsets in ([0,0,2,2],[1,0,4,3],[-1,2,1,3]):
            J,i,j,D,l,rhs = check(eye+[(a,c),(b,d)],offsets)
            tests += 1
            tight += l == rhs and l > 1
    print(tests, "two-row entropy comparisons,",tight,"nonzero losses attaining equality")


if __name__ == "__main__":
    main()
