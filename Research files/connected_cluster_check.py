"""Exact rational checks and finite combinatorial tests for the partial theorem.
No simulation or proof of the isotropic continuum limit is claimed.
"""
from fractions import Fraction as Q
from math import factorial, ceil, log, exp
from collections import defaultdict

# All rational inequalities used to make the analytic estimates explicit.
assert Q(8,3)**12 > 65536
assert sum(Q(25,36)**k/factorial(k) for k in range(5)) > 2
assert Q(11,4)**2 < 8
assert sum(Q(1,factorial(k)) for k in range(5)) + Q(1,100) < Q(11,4)
assert Q(8,65536) < Q(1,4096)
assert Q(85*8,4096-4*84*8) == Q(85,176) < 1
assert (6*Q(25,3)+1)*(8*Q(25,3)+13) == 4063 < 4096
assert Q(192,4096**2)<1
assert Q(768,4096**2)==Q(3,65536)<Q(1,4097)
print('Exact rational certificates passed.')

# Build the actual electric/magnetic support graph on small spatial tori.
def graph_max_degree(n,m):
    from itertools import product, combinations
    sites=list(product(range(n),repeat=3))
    def move(x,i):
        y=list(x); y[i]=(y[i]+1)%n;return tuple(y)
    links=[(x,i) for x in sites for i in range(3)]
    faces=[((x,i),(move(x,i),j),(move(x,j),i),(x,j)) for x in sites for i,j in combinations(range(3),2)]
    supports=[]
    for t in range(m):
        nxt=(t+1)%m
        for e in links:
            supports.append({('boundary',t,e),('boundary',nxt,e)})
        for p in faces:
            supports.append({('boundary',u,e) for u in (t,nxt) for e in p}|{('bridge',t,e) for e in p})
    inv=defaultdict(set)
    for i,s in enumerate(supports):
        for v in s:inv[v].add(i)
    return max(len(set().union(*(inv[v] for v in s))-{i}) for i,s in enumerate(supports))
for n in (3,4,5):
    for m in (3,4,5):
        d=graph_max_degree(n,m)
        assert d<=84
        print(f'spatial side={n}, temporal blocks={m}, max factor degree={d}')

# Exact test of periodic cancellation through order m-1 in a two-factor,
# inhomogeneous, finite-state chain. A toy model, not a simulation of SU(2).
# Two transfer factors on each slab depend on its two endpoints. Their formal
# activities are scaled by z. Each endpoint has independent uniform base law.
def add(a,b,k):
    return [(a[i] if i<len(a) else Q(0))+(b[i] if i<len(b) else Q(0)) for i in range(k+1)]
def mul(a,b,k):
    out=[Q(0)]*(k+1)
    for i,x in enumerate(a[:k+1]):
        for j,y in enumerate(b[:k+1-i]):out[i+j]+=x*y
    return out
def matmul(a,b,k):
    return [[add(mul(a[i][0],b[0][j],k),mul(a[i][1],b[1][j],k),k) for j in range(2)] for i in range(2)]
def partition(m,repeat,k):
    a=[[[Q(int(i==j))] for j in range(2)] for i in range(2)]
    for t in range(m*repeat):
        t=t%m
        M=[]
        for x in range(2):
            row=[]
            for y in range(2):
                f=Q((t+1)*(1 if x==y else -1),20)
                g=Q((2*x-y+1)*(t+2),31)
                row.append([Q(1,2),(f+g)/2,f*g/2])
            M.append(row)
        a=matmul(a,M,k)
    return add(a[0][0],a[1][1],k)
def log_series(z,k):
    assert z[0]==1
    u=z[:];u[0]=0
    p=[Q(1)];l=[Q(0)]*(k+1)
    for n in range(1,k+1):
        p=mul(p,u,k)
        l=add(l,[Q((-1)**(n+1),n)*v for v in p],k)
    return l
for m in range(3,10):
    short=log_series(partition(m,1,m),m)
    long=log_series(partition(m,2,m),m)
    delta=[2*a-b for a,b in zip(short,long)]
    assert all(x==0 for x in delta[:m])
    print(f'period={m}: orders 0..{m-1} cancel exactly; first allowed coefficient {float(delta[m]):.5g}')

for T in (4096,8192,16384):
    b=log(T);L=ceil(8*b+12);m=T//L;P=24*T**3
    s_new=1/(16384*L);s_old=1/(32*T**3*(2*b+3))
    print(f'T={T}, L={L}, m={m}, s_new={s_new:.8g}, improvement={s_new/s_old:.5g}, pressure bound={32*P*m*exp(-m):.5g}')
