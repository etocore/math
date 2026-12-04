"""Exact finite regression for complementary-minor probe accounting."""
from itertools import product, combinations
from math import comb

def rank(rows):
    piv = {}
    for row in rows:
        while row:
            j = row.bit_length() - 1
            if j in piv:
                row ^= piv[j]
            else:
                piv[j] = row
                break
    return len(piv)

def sub(rows, I, J):
    return tuple(sum(((rows[i] >> j) & 1) << k for k, j in enumerate(J)) for i in I)

def subsets(n):
    return [tuple(i for i in range(n) if m >> i & 1) for m in range(1 << n)]

def inv(rows):
    n = len(rows)
    w = [r | (1 << (n+i)) for i, r in enumerate(rows)]
    for j in range(n):
        k = next(i for i in range(j,n) if w[i] >> j & 1)
        w[j], w[k] = w[k], w[j]
        for i in range(n):
            if i != j and w[i] >> j & 1:
                w[i] ^= w[j]
    return tuple(x >> n for x in w)

def W(m,h,r):
    return sum(comb(r,a)*comb(m-r,b)*2**a for a in range(min(r,h)+1)
               for b in range(min(m-r,h-a)+1))

matrices = minor_checks = aggregate_checks = 0
for p,q in product(range(1,4),repeat=2):
    ss,tt = subsets(p),subsets(q)
    for M in product(range(1<<q),repeat=p):
        r = rank(M)
        I,J = next((I,J) for I in combinations(range(p),r)
                   for J in combinations(range(q),r) if rank(sub(M,I,J)) == r)
        N = sub(M,I,J)
        Ni = inv(N)
        totals = [[0]*(q+1) for _ in range(p+1)]
        inverse_totals = [[0]*(q+1) for _ in range(p+1)]
        for B,A in product(ss,tt):
            keepI = tuple(i for i in range(p) if i not in B)
            keepJ = tuple(j for j in range(q) if j not in A)
            DB = tuple(i for i,b in enumerate(I) if b in B)
            DA = tuple(j for j,a in enumerate(J) if a in A)
            keepIB = tuple(i for i in range(r) if i not in DB)
            keepJA = tuple(j for j in range(r) if j not in DA)
            credit = rank(sub(Ni,DA,DB))
            rem = rank(sub(N,keepIB,keepJA))
            assert rem == r-len(DB)-len(DA)+credit
            actual = rank(sub(M,keepI,keepJ))
            assert actual >= rem
            assert 0 <= r-actual <= len(DB)+len(DA)-credit <= len(A)+len(B)
            totals[len(B)][len(A)] += 2**(r-actual)
            inverse_totals[len(B)][len(A)] += 2**(r-rem)
            minor_checks += 1
        for hb in range(p+1):
            for ha in range(q+1):
                actual = sum(totals[i][j] for i in range(hb+1) for j in range(ha+1))
                upper = sum(inverse_totals[i][j] for i in range(hb+1) for j in range(ha+1))
                signed = sum(comb(p,i)*2**i for i in range(hb+1))*sum(comb(q,j)*2**j for j in range(ha+1))
                assert actual <= upper <= W(p,hb,r)*W(q,ha,r) <= signed
                aggregate_checks += 1
        matrices += 1
print(f'{matrices} matrices, {minor_checks} deletion identities/inequalities, {aggregate_checks} aggregate bounds passed.')
for n,r,h,z,k in [(5250,125,6,460,124),(21000,500,21,524,440)]:
    assert z**(2*h)*(z+2)**(2*r)*(z+1)**(n-2*r) < 2**k*z**n
    print(f'n={n}, r={r}, h={h}: weighted cost < 2^{k}, rank margin {r-k}/{n}')
M=(1,0,0)
exact=sum(2**(1-rank(sub(M,tuple(i for i in range(3) if i not in B),
                            tuple(j for j in range(3) if j not in A))))
          for B,A in product(subsets(3),repeat=2) if len(A)<=1 and len(B)<=1)
assert exact == 23 and W(3,1,1)**2 == 25
print('Strict example: ordinary signed cost 49, pivot cost 25, inverse-credit cost 23.')
