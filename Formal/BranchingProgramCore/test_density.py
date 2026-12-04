"""Independent exhaustive checks for binary quadratic acceptance density."""
from itertools import product
checks=0
for n in range(6):
    terms=[(i,j) for i in range(n) for j in range(i,n)]
    for mask in range(1<<len(terms)):
        rows=[0]*n
        for j,(a,b) in enumerate(terms):
            if mask>>j&1: rows[a]|=1<<b
        even=zero=0
        for x in range(1<<n):
            if x.bit_count()&1: continue
            even+=1
            q=sum((rows[i]&x).bit_count() for i in range(n) if x>>i&1)&1
            zero+=q==0
        assert 4*zero>=even and 8*zero>=1<<n
        checks+=1
print(f'{checks} exact parity-guarded quadratic density checks passed, including diagonal terms.')
