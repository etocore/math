"""Independent exact finite checks for probe-code counting and grouping."""
from itertools import combinations, product
from math import comb
from random import Random
rng = Random(20261203)
def subsets(s):
    for k in range(len(s)+1):
        for t in combinations(s,k):
            yield frozenset(t)
def code(M,x):
    return M, frozenset(v for v in M if x[v])
counts=0
agreements=0
for n in range(8):
    U=tuple(range(n))
    for h in range(n+1):
        book={(M,A) for M in subsets(U) if len(M)<=h for A in subsets(tuple(M))}
        assert len(book)==sum(comb(n,i)*2**i for i in range(h+1))
        counts+=1
        for _ in range(100):
            x=tuple(rng.randrange(2) for _ in U)
            y=list(x)
            M=frozenset(rng.sample(U,rng.randrange(h+1)))
            for v in U:
                if v not in M:
                    y[v]=rng.randrange(2)
            assert code(M,x) in book
            assert code(M,x)==code(M,y)
            assert all(x[v]==y[v] for v in M)
            agreements+=1
print(f'{counts} exact codebook counts, {agreements} agreement checks passed.')
