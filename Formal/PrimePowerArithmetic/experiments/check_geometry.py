"""Python 3.10+ standard library. Verification of the incidence test and the finite guard."""
from random import Random
from itertools import product, combinations
from blind import Geometry

def levels(N):
    # The universe is [-N,N]. Include every prime power up to 2N,
    # plus one strictly larger power of two for the zero gap.
    out=[]
    for p in range(2,2*N+1):
        if any(p%d==0 for d in range(2,int(p**.5)+1)):
            continue
        q,k=p,1
        while q<=2*N:
            out.append((p,k))
            q*=p
            k+=1
        if p==2:
            out.append((p,k))
    return out

def depth(p,gap,k):
    v=0
    while v<k and gap%p==0:
        v+=1
        gap//=p
    return v

def score_bit(p,k,gap):
    J = k if gap==0 else 2*k
    L = max(k,2*k-depth(p,gap,k))
    return J-L>=k

def scrambled(B,seed):
    N=4*B*B
    rng=Random(seed)
    names=list(range(-N,N+1))+[0,0,1,-1,2,-4,7,7]
    rng.shuffle(names)
    ids=[rng.randbytes(12) for _ in names]
    truth=dict(zip(ids,names))
    pick={x:i for i,x in truth.items()}
    layers=levels(N)
    rng.shuffle(layers)
    # Include one redundant level. The algorithm never uses layer counts.
    layers.append(layers[0])
    layer_ids={rng.randbytes(12):pair for pair in layers}
    cache=[frozenset(i for i,(p,k) in layer_ids.items() if score_bit(p,k,gap))
           for gap in range(2*N+1)]
    data={i:{j:cache[abs(x-y)] for j,y in truth.items()} for i,x in truth.items()}
    g=Geometry(data,frozenset(layer_ids),pick[0],pick[1])
    assert len(g.points)==2*N+1
    assert all(truth[g.twin[i]]==x for i,x in truth.items())
    sums=products=0
    for a,b in product(range(-B,B+1),repeat=2):
        x,y=pick[a],pick[b]
        assert truth[g.add(x,y)]==a+b
        sums+=1
        assert truth[g.multiply(x,y)]==a*b
        products+=1
    for x in range(-2*B,2*B+1):
        assert truth[g.square(pick[x])]==x*x
    print('seed',seed,'hidden IDs',len(ids),'layers incl. repeat',len(layer_ids),
          'sums',sums,'products',products,'squares',4*B+1)

def det3(A):
    (a,b,c),(d,e,f),(g,h,i)=A
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

def probes(B,p,T):
    # The columns below are fixed before selecting an input triple.
    ids=range(-B,B+1)
    X={x:(1,0,x) for x in ids}
    Y={x:(0,1,x) for x in ids}
    Z={x:(1,1,x) for x in ids}
    P={x:(x,-1,0) for x in ids}
    I=[(1,0,0),(0,1,0),(0,0,1)]
    G=(0,0,p**T)
    count=0
    for a,b,c in product(ids,repeat=3):
        for cols,F in [([X[a],Y[b],Z[c]],c-a-b),([X[a],P[b],Y[c]],a*b-c)]:
            assert det3(cols)==F
            # All other zero-offset columns are combinations of I.
            active=cols+[G]
            A=I+active
            w=[0]*3+[T]*4
            J=L=-1
            for S in combinations(range(7),3):
                d=det3([A[i] for i in S])
                if d:
                    t=sum(w[i] for i in S)
                    J=max(J,t)
                    L=max(L,t-depth(p,d,3*T))
            assert J==3*T and J-L==depth(p,F,T)
            assert (J-L==T)==(F%p**T==0)
            if p**T>max(3*B,B*B+B):
                assert (J-L==T)==(F==0)
            count+=1
    print('prime',p,'depth',T,'guarded tests',count,'bounded exactness guaranteed',
          p**T>max(3*B,B*B+B))

def extension(S, xs, ys, x):
    # Extend a finite isometry by one new point using prime powers and CRT.
    assert x not in xs
    def val(p,n):
        assert n
        return depth(p,n,abs(n).bit_length()+1)
    m=1
    ans=0
    for p in S:
        k=max(val(p,x-u) for u in xs)
        j=next(j for j,u in enumerate(xs) if val(p,x-u)==k)
        block=p**k
        modulus=block*p
        taken={y%modulus for y in ys}
        res=next(y for r in range(p) if (y:=(ys[j]%block+block*r)) not in taken)
        ans+=m*((res-ans)*pow(m,-1,modulus)%modulus)
        m*=modulus
    assert ans not in ys
    assert all(val(p,x-u)==val(p,ans-v) for p in S for u,v in zip(xs,ys))
    return ans

def obstruction():
    S=[2,3,5]
    # Fix 0,1,2,8,14 and move 7. This ruins both 7+1=8 and 7*2=14.
    xs=[0,1,2,8,14,7]
    ys=[0,1,2,8,14,7+(2*3*5)**2]
    for i,j in combinations(range(len(xs)),2):
        for p in S:
            assert depth(p,xs[i]-xs[j],64)==depth(p,ys[i]-ys[j],64)
    for n in range(-25,26):
        if n not in xs:
            y=extension(S,xs,ys,n)
            xs.append(n)
            ys.append(y)
        if n not in ys:
            x=extension(S,ys,xs,n)
            xs.append(x)
            ys.append(n)
    print('finite-prime isometry',len(xs),'paired points, moved 7 to',ys[xs.index(7)])

if __name__=='__main__':
    for seed in [109,253,2026]:
        scrambled(10,seed)
    probes(6,2,6)
    probes(6,3,4)
    probes(6,2,2)
    obstruction()
    print('PASS')
