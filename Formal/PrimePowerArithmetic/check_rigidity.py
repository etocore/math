"""Two independent exact evaluations of the local score. Python 3.10+."""
from fractions import Fraction
from itertools import combinations
from random import Random


def snf_rows(columns, p):
    """Smith reduction. Keep a copy changed by row operations alone."""
    a = [list(row) for row in zip(*columns)]
    b = [row[:] for row in a]
    r, n = len(a), len(a[0])
    for i in range(r):
        for _ in range(10000):
            _, u, v = min((abs(a[u][v]), u, v) for u in range(i, r)
                          for v in range(i, n) if a[u][v])
            for m in (a, b):
                m[i], m[u] = m[u], m[i]
            for row in a:
                row[i], row[v] = row[v], row[i]
            if a[i][i] < 0:
                for m in (a, b):
                    m[i] = [-x for x in m[i]]
            pivot = a[i][i]
            for u in range(i+1, r):
                q = a[u][i] // pivot
                for m in (a, b):
                    m[u] = [x-q*y for x,y in zip(m[u], m[i])]
            for v in range(i+1, n):
                q = a[i][v] // pivot
                for row in a:
                    row[v] -= q * row[i]
            if any(a[u][i] for u in range(i+1, r)) or any(a[i][i+1:]):
                continue
            bad = next((u for u in range(i+1, r) if any(x % pivot for x in a[u][i+1:])), None)
            if bad is None:
                break
            for m in (a, b):
                m[i] = [x+y for x,y in zip(m[i], m[bad])]
        else:
            raise ArithmeticError("Smith reduction did not finish")
    diag = [a[i][i] for i in range(r)]
    exponents = [valuation(x, p) for x in diag]
    assert exponents == sorted(exponents) and diag == [p**e for e in exponents]
    assert all(x % d == 0 for row,d in zip(b,diag) for x in row)
    rows = [[(x//d) % p for x in row] for row,d in zip(b,diag)]
    return exponents, list(zip(*rows))


def flags(columns, weights, p):
    shift = -min(weights)
    w = [x+shift for x in weights]
    floors = [x//1 for x in w]
    T = max(floors)+1
    scaled = [[x*p**(T-k) for x in v] for v,k in zip(columns,floors)]
    exps, residues = snf_rows(scaled,p)
    assert max(exps) <= T
    pivots = {}
    for f, col in sorted(zip([x-k for x,k in zip(w,floors)],residues),reverse=True):
        z = list(col)
        for j, (vec, _) in sorted(pivots.items()):
            z = [(x-z[j]*y) % p for x,y in zip(z,vec)]
        if any(z):
            j = next(i for i,x in enumerate(z) if x)
            assert j not in pivots
            pivots[j] = ([(x*pow(z[j],-1,p)) % p for x in z],f)
    assert len(pivots) == len(exps)
    return sum(T-shift-exp+pivots[j][1] for j,exp in enumerate(exps))


def valuation(x,p):
    assert x
    e = 0
    while x % p == 0:
        x //= p
        e += 1
    return e


def det(cols):
    if len(cols) == 1:
        return cols[0][0]
    return sum((-1)**i * col[0] * det([c[1:] for j,c in enumerate(cols) if i!=j])
               for i,col in enumerate(cols) if col[0])


def minors(columns, weights, p):
    return max(sum(weights[i] for i in comb) - valuation(d,p)
               for comb in combinations(range(len(columns)),len(columns[0]))
               if (d := det([columns[i] for i in comb])))


def main():
    rng = Random(741031)
    count = 0
    for r in (1,2,3,4):
        eye = [tuple(int(i==j) for j in range(r)) for i in range(r)]
        for p in (2,3,5,7):
            for t in range(100):
                cols = eye + [tuple(rng.randint(-9,9) for _ in range(r)) for _ in range(1+t%5)]
                if t % 6 == 0:
                    cols += [cols[-1],(0,)*r]
                w = [Fraction(rng.randint(-15,15),rng.randint(1,7)) for _ in cols]
                assert flags(cols,w,p) == minors(cols,w,p), (cols,w,p)
                count += 1
    print(count, "Smith and flag evaluations agreed with independent maximal-minor enumeration")


if __name__ == "__main__":
    main()
