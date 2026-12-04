"""Exact finite checks for mixed-rank rectangles; independent of Lean."""
from itertools import product
from random import Random
rng=Random(20261203)
def rank(rows):
    basis={}
    for r in rows:
        while r:
            i=r.bit_length()-1
            if i in basis: r^=basis[i]
            else:
                basis[i]=r
                break
    return len(basis)
def bil(rows,a,b):
    return sum(((row&b).bit_count()&1) for i,row in enumerate(rows) if (a>>i)&1)%2
def rectangles(p,q,rows,g,h):
    # Enumerate left sets and calculate the entire common right neighborhood.
    # Every monochromatic rectangle is contained in one of these maximal-right rectangles.
    for c in (0,1):
        nbr=[sum(1<<b for b in range(1<<q) if g[a]^h[b]^bil(rows,a,b)==c)
             for a in range(1<<p)]
        common=[(1<<(1<<q))-1]
        for mask in range(1,1<<(1<<p)):
            lsb=mask&-mask
            a=lsb.bit_length()-1
            common.append(common[mask^lsb]&nbr[a])
            yield mask.bit_count()*common[-1].bit_count()
checks=0
for p,q in product(range(4),repeat=2):
    matrices=list(product(range(1<<q),repeat=p))
    if len(matrices)>64: matrices=rng.sample(matrices,64)
    for rows in matrices:
        r=rank(rows)
        for _ in range(4):
            g=[rng.randrange(2) for _ in range(1<<p)]
            h=[rng.randrange(2) for _ in range(1<<q)]
            for size in rectangles(p,q,rows,g,h):
                assert size<=1<<(p+q-r),(p,q,rows,size,r)
                checks+=1
print(f'{checks} exact maximal-right rectangle comparisons passed.')
