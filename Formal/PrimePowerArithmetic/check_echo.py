"""Exact arithmetic and wiring checks for compensated carrier transport."""
from fractions import Fraction as F
from math import prod
from check_chain import Chain

WEIGHTS = ((F(1),), (F(9,8),-F(1,8)), (F(150,128),-F(25,128),F(3,128)))


def program(n,order):
    # Register ids are site indices with offsets for data, left, right,
    # temporary resonator and error. Each instruction has an owning site.
    gates = []
    def edge(src,dst,base,undo=False):
        block = [('add',src,base+src,3*n+src,1)]
        for a,c in enumerate(WEIGHTS[order-1]):
            block.extend([('pair',src,3*n+src,3*n+dst,1 if a==0 else 2),
                          ('add',dst,3*n+dst,base+dst,float(c))])
        block.extend([('pair',dst,3*n+src,3*n+dst,1-2*order),
                      ('add',src,base+src,3*n+src,-1)])
        if undo:
            block = [(op,site,i,j,-s) for op,site,i,j,s in reversed(block)]
        gates.extend(block)

    for i in range(n):
        gates.append(('load',i,0,0,1))
        if i+1<n:
            edge(i,i+1,n)
    for i in reversed(range(1,n)):
        edge(i,i-1,2*n)
    for i in range(n):
        gates.append(('mark',i,0,0,1))
        if i+1<n:
            edge(i+1,i,2*n,True)
    for i in reversed(range(n)):
        gates.extend([('load',i,0,0,-1),('repair',i,0,0,1)])
        if i:
            edge(i-1,i,n,True)
    assert all(abs(a[1]-b[1])<=1 for a,b in zip(gates,gates[1:]))
    for op,site,i,j,_ in gates:
        if op in ('pair','add'):
            assert max(site,i%n,j%n)-min(site,i%n,j%n)<=1
    return gates


def check():
    c = Chain(2)
    # At six points this certifies identities of polynomials of degree <=5.
    for x in map(lambda j:F(j,5),range(6)):
        losses = [x,x*(3-4*x)**2,x*(5-20*x+16*x*x)**2]
        targets = [x,x*x*(3-2*x),x**3*(10-15*x+6*x*x)]
        for w,t in zip(WEIGHTS,targets):
            assert sum(w)==1 and sum(a*b for a,b in zip(w,losses))==t
    # pi < 22/7 and w > 1.48 for all the stated bounds.
    assert F(9,4)-F(5,4)*F(1,40)>F(148,100)**2
    for order,eps in enumerate([F(1,10000),F(1,200),F(1,40)],1):
        half_angle = F(22,7)*F(5,4)*eps/F(298,100)
        loss = (1,3,10)[order-1]*half_angle**(2*order)
        assert 18*loss*c.M<1540
        g=program(9,order)
        print(order,'detuning',float(eps),'grid bound',float(18*loss*c.M),
              'triggers',len(g),'exchange periods',sum(abs(k) for op,_,_,_,k in g if op=='pair'))
    assert prod(c.p)==3234846615
    # Check the entire spatial program on a basis of local contributions.
    for order in (1,2,3):
        for basis in range(9):
            state = [F(0)]*45
            for op,a,i,j,k in program(9,order):
                if op=='load':
                    state[9+a] += k*(basis==a)
                    state[18+a] += k*(basis==a)
                elif op=='pair' and k%2:
                    state[i],state[j] = state[j],state[i]
                elif op=='add':
                    state[j] += F(k)*state[i]
                elif op=='mark':
                    assert state[9+a]+state[18+a]-(basis==a)==1
            assert not any(state)


if __name__=='__main__':
    check()
