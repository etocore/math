from math import comb
from random import Random
from time import monotonic
import json

def admissible(group,m):
    return all(any(all((p & y)!=p or (x & y)==x for y in group) for p in [0]+[1<<i for i in range(m) if x>>i&1]) for x in group)

def bound(m,r=1):
    return max(((sum(comb(m,j) for j in range(t,m+1))+comb(m-t+r,r)-1)//comb(m-t+r,r),t) for t in range(1,m+1))

def search(m,k,seconds=3):
    rng=Random(1234); start=monotonic(); trial=0
    while monotonic()-start<seconds:
        groups=[[] for _ in range(k)]; xs=list(range(1<<m)); rng.shuffle(xs); xs.sort(key=int.bit_count,reverse=True)
        for x in xs:
            opts=[g for g in groups if admissible(g+[x],m)]
            if not opts: break
            if trial%3==0: g=min(opts,key=lambda g:len(g)+rng.random()*2)
            elif trial%3==1:g=max(opts,key=lambda g:len(g)+rng.random()*2)
            else:g=rng.choice(opts)
            g.append(x)
        else:
            assert sorted(x for g in groups for x in g)==list(range(1<<m))
            assert all(admissible(g,m) for g in groups)
            return dict(partition=groups,trials=trial+1,seconds=monotonic()-start)
        trial+=1
    return dict(partition=None,trials=trial,seconds=monotonic()-start)

if __name__=='__main__':
    results=[]
    for m in range(2,9):
        lb,t=bound(m); result=dict(m=m,old=(2**m+m)//(m+1),previous=(2**m-1+m-1)//m,lower_bound=lb,threshold=t,**search(m,lb))
        print(m,lb,t,bool(result['partition']),result['trials'],flush=True);results.append(result)
    with open('/mnt/data/selector_weight_tail_results.json','w') as f:json.dump(results,f,indent=2)
