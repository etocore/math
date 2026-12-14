"""Check common-shear compatibility and the closed form for a block of M."""
from itertools import product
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


if __name__ == '__main__':
    check()
    assert dimensions(2) == (118882,7266274)
    for A,h in product((0,1,3),(0,1,4,64)):
        closed = (1-cdf(A/sqrt(2*(h+1)))**2)/2
        assert abs(quadrature(A,h) - closed) < 1e-11
    print("12 numerical block integrals agree to absolute error below 1e-11.")
