"""Check common-shear compatibility and the closed form for a block of M."""
from itertools import product
from fractions import Fraction
from math import factorial
from math import erfc, exp, pi, sqrt


def select(requests, moduli):
    chosen = [None]*len(moduli)
    for s,t,z in requests:
        for b,m in enumerate(moduli):
            if s[b] > t[b]:
                r = z[b] % m
                if chosen[b] not in (None,r):
                    return None
                chosen[b] = r
    return tuple(value or 0 for value in chosen)


def legal(u, atoms, moduli):
    return all(s[b] <= t[b] or (z[b]-u[b]) % m == 0
               for s,t,z in atoms for b,m in enumerate(moduli))


def check():
    mods = (2,4)
    residues = list(product(*map(range,mods)))
    levels = list(product(range(2),repeat=2))
    atoms = list(product(levels,levels,residues))
    accepted = 0
    for pair in product(atoms,repeat=2):
        u = select(pair,mods)
        assert (u is not None) == any(legal(v,pair,mods) for v in residues)
        if u is not None:
            assert legal(u,pair,mods)
            accepted += 1
    # Same integer on every block of the first test, another on every
    # block of the second. Only the active residues are constrained.
    a = ((1,1),(0,1),(1,1))
    b = ((1,1),(1,0),(2,2))
    assert select([a,b],mods) == (1,2)
    assert select([a,b,((1,1),(0,0),(3,6))],mods) == (1,2)
    assert select([a,b,((1,1),(0,0),(3,5))],mods) is None
    print(len(atoms)**2,"pairs tested against exhaustive search,",accepted,"compatible")


def cdf(x):
    return erfc(-x/sqrt(2))/2


def quadrature(A,h,n=4096):
    # Integrate over Y in the original coordinates, independently
    # of the orthogonal change used to obtain the closed form.
    def f(y):
        return exp(-y*y/2)/sqrt(2*pi)*cdf(y-A/sqrt(h+1))
    step = 10/n
    return step/3*sum((1 if i in (0,n) else 4 if i%2 else 2)*f(i*step)
                      for i in range(n+1))


def dimensions(j):
    n = 2**(4*j-j//11-2)+1
    r = 600*j
    d,f = 3*r+5,3*r+2
    D = 3*(d+1+8*f)+(3+4*f)+2*f+1
    assert D == 99*r+82
    return D,D+(n-1)*(D-2*f)


def check_orbits():
    # Compare affine orbits to truncated valuations, including collisions.
    count = 0
    for p,n in ((2,4),(3,3),(5,2),(7,2)):
        m = p**n
        units = [u for u in range(m) if u%p]
        def depth(x):
            return sum(x % (p**k)==0 for k in range(1,n+1))
        for x in range(m):
            orbit = {(u*x)%m for u in units}
            assert orbit == {y for y in range(m) if depth(y)==depth(x)}
            for y in range(m):
                if depth(x)<depth(y):
                    assert (y-x)%m in orbit
                u = next(u for u in units if (u*(y-x))%m == (p**depth(y-x))%m)
                c = (-u*x)%m
                assert (c+u*x)%m==0 and (c+u*y)%m==(p**depth(y-x))%m
                count += 1
    print(count,"ordered residue pairs normalized by affine maps.")


def check_sectors():
    # A pair of shears is a new frame precisely for a unit difference.
    count = 0
    for p,n in product((2,3,5),(1,2)):
        m = p**n
        for a,b in product(range(m),repeat=2):
            vals = {((x+a*y)%m,(x+b*y)%m) for x,y in product(range(m),repeat=2)}
            assert (len(vals)==m*m) == ((b-a)%p!=0)
            count += 1
    # Conservative Mills bounds. The positive exponential series through
    # degree seven suffices at 2. Use the quadratic term at 12 and 97.
    assert sum(Fraction(4**i,factorial(i)) for i in range(8)) > 50
    root = Fraction(173,100)
    assert root**2 < 3
    for t,bound in ((2,98),(12,16),(97,2)):
        exp_lower = max(Fraction(t**4,2),50)
        ratio = 3*(1+2*t*t)/(2*root*t**3) + 1/(2*t*root*exp_lower)
        assert 100*ratio < bound
    # Direct tail evaluation at moderate thresholds only. Avoid underflow
    # at the abc scale, which is covered by the rational inequalities above.
    for t in (2,3,4,8,12):
        q,u = erfc(t/sqrt(2))/2,erfc(t)/2
        lower = (u-3*q*q-u*u)/(2*u-u*u)
        upper = (u-q*q-u*u)/(2*u-u*u)
        assert 0.01 < lower < upper < 0.5
        if t == 2:
            assert 0.167 < lower < 0.168
    print(count,"frame changes checked, three rational bounds and five Gaussian samples passed.")


def check_covers():
    # F_2^4. Sets contain vector identifiers, and + is XOR on identifiers.
    def join(U,V):
        return frozenset(x^y for x in U for y in V)
    def rank(U):
        return len(U).bit_length()-1
    spaces = {frozenset({0})}
    for v in range(1,16):
        spaces |= {join(U,{0,v}) for U in spaces}
    assert len(spaces)==67
    top = frozenset(range(16))
    counts = [0,0,0]
    for U,B in product(spaces,repeat=2):
        if join(U,B) != top:
            continue
        for V in spaces:
            if rank(U)!=rank(V) or join(V,B)!=top:
                continue
            gap = rank(V)-rank(join(U&V,B&V))
            half_dist = rank(V)-rank(U&V)
            loss = rank(B&V)
            assert 0 <= half_dist-gap <= loss
            assert gap <= rank(V)-loss
            counts[0] += 1
            counts[1] += gap>0 and loss==0
            counts[2] += half_dist>gap
    assert min(counts)>0
    print(counts[0],"ordered subspace covers,",counts[1],"positive with zero overlap,",
          counts[2],"strict upper bounds.")


if __name__ == '__main__':
    check_sectors()
    check_orbits()
    check_covers()
    check()
    assert dimensions(2) == (118882,7266274)
    for A,h in product((0,1,3),(0,1,4,64)):
        closed = (1-cdf(A/sqrt(2*(h+1)))**2)/2
        assert abs(quadrature(A,h) - closed) < 1e-11
    print("12 numerical block integrals agree to absolute error below 1e-11.")
