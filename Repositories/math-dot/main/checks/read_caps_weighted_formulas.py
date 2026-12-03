from itertools import combinations, product
from collections import Counter
stats=Counter()
for n in range(2,6):
    E=list(combinations(range(n),2))
    # All graphs through n=4; all maximum-degree-three 5-vertex graphs with <= 6 edges.
    for mask in range(1,1<<len(E)):
        es=[e for j,e in enumerate(E) if mask>>j&1]
        f=len(es)
        if n==5 and (f>6 or any(sum(v in e for e in es)>3 for v in range(n))):continue
        tau=min(len(S) for k in range(n+1) for S in combinations(range(n),k) if all(u in S or v in S for u,v in es))
        W=f+1; base=W*3*f+f
        best=None
        for assign in product(*[(None,u,v,n+i) for i,(u,v) in enumerate(es)]):
            sel=[x for x in assign if x is not None]
            C=len(set(sel)); A=len(sel)
            rows={}
            counts=Counter()
            for i,(e,b) in enumerate(zip(es,assign)):
                for o in (*e,n+i):
                    head,leaf=(o,n+f+i) if o==b else (n+f+i,o)
                    rows.setdefault(head,[]).append(leaf)
            for head,ls in rows.items():
                counts[head]+=1
                counts.update(ls)
            assert all(counts[n+f+i]<=2 for i in range(f))
            val=sum(c*(1 if u>=n+f else W) for u,c in counts.items())
            assert val==base+W*(C-A)+A
            best=val if best is None else min(best,val)
        assert (best-base)//W+f==tau,(es,best,tau)
        stats['graphs']+=1
print(stats)
