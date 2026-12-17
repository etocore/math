"""Exact enclosures for the integrated obstruction, finite rank and parity checks.
Only the optional display of the bounds uses floats. No quadrature is needed.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt
from collections import Counter


def alternating(term, n=24):
    """For the specific alternating series here, magnitudes decrease to zero."""
    s = sum((-1)**k * term(k) for k in range(n))
    t = s + (-1)**n * term(n)
    return min(s,t), max(s,t)


def mul(I, J):
    assert 0 <= I[0] <= I[1] and 0 <= J[0] <= J[1]
    return I[0]*J[0], I[1]*J[1]


def root(x):
    scale = 10**28
    n = isqrt(int(x*scale*scale))
    assert F(n*n,scale**2) <= x < F((n+1)**2,scale**2)
    return F(n,scale), F(n+1,scale)


def enclosure():
    # pi = 16 atan(1/5) - 4 atan(1/239), by the tangent addition law.
    def atan(n):
        return alternating(lambda k:F(1,(2*k+1)*n**(2*k+1)))
    a,b = atan(5),atan(239)
    pi = (16*a[0]-4*b[1],16*a[1]-4*b[0])
    c = root(1/pi[1])[0],root(1/pi[0])[1]  # 1/sqrt(pi)
    h = root(F(1,2))
    u = alternating(lambda k:F(1,2**k*factorial(k)))  # exp(-1/2)
    # integral from 0 to 1 of exp(-t^2/n) dt
    def erfpart(n):
        return alternating(lambda k:F(1,n**k*factorial(k)*(2*k+1)))
    def tail(I):
        return F(1,2)-I[1], F(1,2)-I[0]
    q = tail(mul(mul(c,h),erfpart(2)))    # Q(1)
    z = tail(mul(c,erfpart(1)))           # Q(sqrt(2))
    phi = mul(mul(u,c),h)                 # standard density at 1
    # I = (3c-1)z + c*u^2/2 + 3q^2 - 6q*phi
    assert 3*c[0] >= 1
    def value(i):
        j = 1-i
        return ((3*c[i]-1)*z[i] + c[i]*u[i]**2/2
                + 3*q[i]**2 - 6*q[j]*phi[j])
    lo,hi = value(0),value(1)
    assert F(1,300) < F(342204035,10**11) < lo <= hi < F(342204036,10**11)
    # log 2 = 2 atanh(1/3) > 2/3 > (4/5)^2
    assert F(2,3)>F(4,5)**2
    assert F(4,5)*lo>F(1,375)
    assert 1500*F(4,5)*lo>4
    print(f"Certified 0.00342204035 < I < 0.00342204036. Width of enclosure {float(hi-lo):.2g}")


def binary_pairs():
    # These are the *input* partitions, separate from the filtration ranks.
    cube = list(product((0,1), repeat=3))
    a,b,c = zip(*cube)
    xor = tuple(x^y for x,y in zip(a,b))
    laws = [(a,b,c), (a,b,xor)]
    for law in laws:
        for i,j in ((0,1),(1,2),(2,0)):
            assert Counter(zip(law[i],law[j])) == Counter({xy:2 for xy in product((0,1),repeat=2)})
    assert [len(set(zip(*law))) for law in laws] == [8,4]
    print("Both binary triples have uniform pairs, with 8 versus 4 possible joint outcomes.")


def finite_ranks():
    # An independent finite model of the rank identity over F_2^3.
    # Encode vectors by bit strings, addition by xor, and subspaces by sets.
    def plus(A,B):
        return frozenset(x^y for x in A for y in B)
    def d(A):
        return len(A).bit_length()-1
    spaces = {frozenset({0})}
    for x in range(1,8):
        spaces |= {plus(A,{0,x}) for A in spaces}
    assert len(spaces) == 16
    strict = 0
    for A,B,C in product(spaces,repeat=3):
        r1 = d(plus(plus(A,B),C))
        # Direct image of (a,b,c) -> (a+c,b+c), no dimension formula.
        r2 = d({(a^c,b^c) for a,b,c in product(A,B,C)})
        pairs = d(plus(A,B))+d(plus(A,C))+d(plus(B,C))
        gap = pairs-r1-r2
        assert gap == d(plus(A,B)&C)-d(plus(A&C,B&C)) >= 0
        strict += gap>0
    assert strict
    print(f"4096 subspace triples checked. {strict} have a positive distributivity defect.")


if __name__ == "__main__":
    binary_pairs()
    finite_ranks()
    enclosure()
