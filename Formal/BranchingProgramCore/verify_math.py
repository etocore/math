"""Independent finite sanity checks. Not a Lean elaboration or proof check."""
from fractions import Fraction as Q
from itertools import product
from math import comb

survival = 0
for m in range(201):
    assert Q(1, 2)**m >= 1-Q(m, 2)
    survival += 1
print('survival comparisons:', survival)

conflicts = 0
for u, v, c in product(range(17), range(17), range(9,16)):
    au,av,c = Q(u,16),Q(v,16),Q(c,16)
    for cc, tc, ct, tt in product((False,True),repeat=4):
        p=au*av
        if (tc or ct) and p>Q(1,2) or tt and p>Q(1,4):
            continue
        good = Q(0) if any((cc,tc,ct,tt)) else p
        elig = int(not cc)
        rhs = p-c-int(cc)*(1-c)-Q(int(tc)+int(ct),2)-Q(int(tt),4)
        assert good-c*elig >= rhs
        conflicts+=1
print('conflict comparisons:',conflicts)

rects=0
for i in range(1,100):
    rho=Q(i,100); lam=rho/(1-rho)
    for l0,l1,r0,r1 in product((False,True),repeat=4):
        if l0 and r0: continue
        W=int(l1 and r1)+lam*(int(l1 and r0)+int(l0 and r1))
        assert W/(1+2*lam)<=1/(1+rho)
        rects+=1
print('hard-core rectangle comparisons:',rects)

sampling=0
for M in range(51):
    for B in range(M+4):
        for t in range(M+1):
            lhs=Q(comb(max(0,M-B),t),comb(M,t))
            rhs=max(Q(0),1-Q(B,M-t+1))**t
            assert lhs>=rhs,(M,B,t)
            sampling+=1
print('falling-factorial comparisons (including t=0 and B>M):',sampling)

quota=0
for n in range(6):
    for reads in product(range(7),repeat=n):
        aux=sum(max(0,x-1) for x in reads)
        for k in range(7):
            assert k*sum(x>k for x in reads)<=aux
            quota+=1
print('quota comparisons:',quota)

anchors=0
for n in range(5):
    U=(1<<n)-1
    for l0,r0,lz,rz in product(range(1<<n),repeat=4):
        if l0|r0!=U: continue
        h=max((a&b).bit_count() for a in (l0,lz) for b in (r0,rz))
        assert (lz & (U^l0)).bit_count()<=h
        assert (l0&rz).bit_count()<=h
        anchors+=1
print('anchor comparisons:',anchors)
assert Q(1,3)+Q(1,4)/2==Q(11,24)<Q(48,100)
assert (Q(27,100)*54)**2>4*53
print('both rational parameter checks passed')
