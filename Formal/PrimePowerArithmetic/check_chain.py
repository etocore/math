"""Exact endpoint and interval certificates for the local triggered Hamiltonian."""
from itertools import combinations, product
from math import prod
import json

B = 10920
P = (3, 5, 7, 11, 13, 17, 19, 23, 29)


def layout(n):
    # Each tuple lives at i. An exchange also uses i+direction.
    gates = []
    for i in range(n):
        gates.append(('load', i, 1))
        if i < n-1:
            gates.append(('swap', i, 1))
    for i in reversed(range(n)):
        gates.append(('mark', i, 1))
        if i:
            gates.append(('swap', i, -1))
    for i in range(n-1):
        gates.append(('swap', i, 1))
    for i in reversed(range(n)):
        gates.extend([('load', i, -1), ('repair', i, 1)])
        if i:
            gates.append(('swap', i, -1))
    assert all(abs(a[1]-b[1]) <= 1 for a,b in zip(gates,gates[1:]))
    return gates


def faults(p, t):
    for k in range(t+1):
        for support in combinations(range(len(p)), k):
            for values in product(*(range(1,p[i]) for i in support)):
                d = [0]*len(p)
                for i,v in zip(support,values):
                    d[i] = v
                yield d


class Chain:
    def __init__(self,t):
        self.t = t
        self.p = P[:5+2*t]
        self.n = len(self.p)
        self.M = M = prod(self.p)
        self.a = [pow(M//p,-1,p) for p in self.p]
        # Periodic switch indexed by local digit d and frequency m=h/p.
        self.banks = []
        for p in self.p:
            bank = []
            for rest in combinations([q for q in self.p if q != p],t-1):
                m = prod(rest)
                c = pow(M//(m*p),-1,p)
                bank.append((m,[(d*c%p)*(M//p) for d in range(1,p)]))
            self.banks.append(bank)
        self.gates = layout(self.n)

    def contribution(self,i,r):
        p = self.p[i]
        return ((self.a[i]*r+p//2)%p-p//2)*(self.M//p)

    def mark(self,i,Q,cert=False):
        # Argument in M-grid units. cert checks every displacement within
        # +/-7000 around this offset, using the triangle inequality.
        hits = set()
        M = self.M
        for m,centers in self.banks[i]:
            for d,center in enumerate(centers,1):
                dist = abs((m*Q-center+M//2)%M-M//2)
                if cert:
                    assert dist == 0 or 2*dist >= m*(15015+14000)
                if dist <= 7000*m:
                    hits.add(d)
                else:
                    assert 2*dist >= 15015*m
        assert len(hits)<=1
        return sum(hits)

    def walk(self,y,record,undo=False):
        # Exact integrated gates on the clean momentum slice.
        y,record = list(y),list(record)
        bus = [0]*self.n
        sign = -1 if undo else 1
        for op,i,v in reversed(self.gates) if undo else self.gates:
            if op=='swap':
                j = i+v
                bus[i],bus[j] = bus[j],bus[i]
            elif op=='load':
                bus[i] += sign*v*self.contribution(i,y[i])
            elif op=='mark':
                record[i] += sign*self.mark(i,bus[i]-B//2)
            else:
                y[i] = (y[i]-sign*record[i])%self.p[i]
        assert bus==[0]*self.n
        return y,record


def check(t):
    c = Chain(t)
    count = 0
    blank = [0]*c.n
    for d in faults(c.p,t):
        offset = sum(c.contribution(i,r) for i,r in enumerate(d))
        assert [c.mark(i,offset,True) for i in range(c.n)] == d
        for x in (0,B//2,B):
            y = [(x+e)%p for p,e in zip(c.p,d)]
            z,tag = c.walk(y,blank)
            assert z==[x%p for p in c.p] and tag==d
            assert c.walk(z,tag,True)==(y,blank)
        count += 1
    assert count == (69 if t==1 else 6007)
    return dict(rings=c.n, substitutions=t, patterns=count, covered_words=count*(B+1),
                simulated_endpoint_roundtrips=3*count, pulses=len(c.gates),
                cosine_windows=sum(len(v) for bank in c.banks for m,v in bank),
                canonical_pairs=3*c.n+len(c.gates))


if __name__ == '__main__':
    print(json.dumps([check(1),check(2)],indent=2))
