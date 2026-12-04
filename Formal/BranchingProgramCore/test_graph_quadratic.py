"""Exact finite checks of the graph/shore decomposition and sparse rank support."""
from itertools import combinations, product
from fractions import Fraction as Q
from random import Random
def rank(rows):
    basis={}
    for x in rows:
        while x:
            b=x.bit_length()-1
            if b in basis: x^=basis[b]
            else: basis[b]=x; break
    return len(basis)
count=0
for p,q in product(range(1,4),repeat=2):
    for rows in product(range(1<<q),repeat=p):
        supported=0
        for a in rows: supported|=a
        d=max(a.bit_count() for a in rows)
        assert supported.bit_count()<=d*rank(rows)
        count+=1
rng=Random(20261203)
decomp=0
for n in range(2,9):
    for _ in range(100):
        E=[(i,j) for i,j in combinations(range(n),2) if rng.randrange(2)]
        L=set(rng.sample(range(n),n//2))
        x=[rng.randrange(2) for i in range(n)]
        full=sum(x[i]*x[j] for i,j in E)%2
        a=sum(x[i]*x[j] for i,j in E if i in L and j in L)
        b=sum(x[i]*x[j] for i,j in E if i not in L and j not in L)
        cross=sum(x[i]*x[j] for i,j in E if (i in L)!=(j in L))
        assert full==(a+b+cross)%2
        decomp+=1
assert 1000000*501**1000 < 2**23*500**1000
assert Q(1,42)-Q(23,1000)==Q(17,21000)>0
print(f'{count} exact sparse-rank support checks and {decomp} graph decomposition checks passed; rational budget passed.')
