import math, json, time
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import csc_matrix

def admissible(F,m):
    common=(1<<m)-1
    meet=[(1<<m)-1]*m
    for x in F:
        common &= x
        for i in range(m):
            if x>>i&1: meet[i]&=x
    return all(x==common or any(x>>i&1 and meet[i]==x for i in range(m)) for x in F)

def enumerate_classes(m):
    out=[]
    def rec(F,start):
        for x in range(start,1<<m):
            G=F+(x,)
            if admissible(G,m):
                out.append(G)
                rec(G,x+1)
    rec((),0)
    return out

def solve(m):
    t=time.monotonic(); C=enumerate_classes(m); n=1<<m
    print(m,len(C),'enumerated',time.monotonic()-t,flush=True)
    rows=[]; cols=[]
    for j,F in enumerate(C):
        rows.extend(F); cols.extend([j]*len(F))
    A=csc_matrix((np.ones(len(rows)),(rows,cols)),shape=(n,len(C)))
    lb=math.ceil((n-1)/m)
    from scipy.sparse import vstack
    A=vstack([A,csc_matrix(np.ones((1,len(C))))],format='csc')
    res=milp(np.ones(len(C)),integrality=np.ones(len(C)),bounds=Bounds(0,1),constraints=LinearConstraint(A,np.r_[np.ones(n),lb],np.r_[np.ones(n),np.inf]),options={'time_limit':20})
    part=[list(C[j]) for j,v in enumerate(res.x) if v>.5] if res.x is not None else []
    if part:
        assert sorted(x for F in part for x in F)==list(range(n)) and all(admissible(F,m) for F in part)
    result=dict(m=m,classes=len(C),counting=math.ceil(n/(m+1)),structural=lb,status=int(res.status),objective=len(part) if part else None,dual_bound=getattr(res,'mip_dual_bound',None),partition=part,seconds=time.monotonic()-t)
    print(result,flush=True);return result
if __name__=='__main__':
    results=[]
    for m in range(2,6):
        results.append(solve(m))
        with open('/mnt/data/selector_r1_results.json','w') as f:json.dump(results,f,indent=2)
