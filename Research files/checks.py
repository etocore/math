"""Independent finite checks of the DLMST November 23 argument and limits of transfer.
Python 3 standard library only. No dependency on authors' implementation.
Graph test is a scaled invariant stress test, NOT the asymptotic algorithm.
"""
from itertools import permutations, product, combinations
from math import comb, prod
from fractions import Fraction
from collections import Counter
from random import Random
import json


def maxima_checks():
    total_families = total_orders = 0
    rows = []
    for n in range(1, 5):
        sets = [tuple(i for i in range(n) if s >> i & 1) for s in range(1, 1 << n)]
        orders = list(permutations(range(n)))
        all_vectors = [tuple(max(s, key=lambda i: order[i]) for s in sets) for order in orders]
        mx = 0
        for fam in range(1 << len(sets)):
            indices = [i for i in range(len(sets)) if fam >> i & 1]
            hist_to_vec = {}
            for v0 in all_vectors:
                v = tuple(v0[i] for i in indices)
                h = tuple(v.count(a) for a in range(n))
                assert hist_to_vec.setdefault(h, v) == v
            assert len(hist_to_vec) <= comb(n + len(indices) - 1, len(indices))
            mx = max(mx, len(hist_to_vec))
        total_families += 1 << len(sets)
        total_orders += (1 << len(sets))*len(orders)
        rows.append(dict(n=n, families=1<<len(sets), orders=len(orders), max_vectors=mx))
    # Repeated subsets: exhaustive multisets of up to 4 nonempty subsets on 3 elements.
    from itertools import combinations_with_replacement
    repeated = 0
    for m in range(5):
        for fam in combinations_with_replacement(range(1,8), m):
            hist_to_vec = {}
            for order in permutations(range(3)):
                v = tuple(max((i for i in range(3) if s>>i&1),key=lambda i:order[i]) for s in fam)
                h = tuple(v.count(a) for a in range(3))
                assert hist_to_vec.setdefault(h, v) == v
                repeated += 1
    return dict(families=total_families, family_order_cases=total_orders, repeated_family_order_cases=repeated, by_n=rows)


def bad_count(h,s):
    return sum(r in B for r,B in zip(s,h))


def schedule_checks():
    # Exact arithmetic: E[sum_H 2^X] <= |H| ((q+b)/q)^m.
    # The integer bound avoids floating-point logs.
    q,m,b=3,3,1
    schedules=list(product(range(q), repeat=m))
    histories=[tuple(frozenset([r]) for r in h) for h in schedules]
    weights=[[1<<bad_count(h,s) for s in schedules] for h in histories]
    cases=0; worst_best=0
    for k in range(1,4):
        for inds in combinations(range(len(histories)),k):
            vals=[sum(weights[h][j] for h in inds) for j in range(len(schedules))]
            j=min(range(len(vals)),key=vals.__getitem__)
            assert sum(vals) <= k*(q+b)**m
            assert vals[j]*q**m <= k*(q+b)**m
            best_bad=max(bad_count(histories[h],schedules[j]) for h in inds)
            assert (1<<best_bad)*q**m <= k*(q+b)**m
            worst_best=max(worst_best,best_bad); cases+=1
    rng=Random(231126)
    rnd=0
    for q,m,b in [(4,5,1),(9,4,6),(9,4,2)]:
        schedules=list(product(range(q),repeat=m))
        for _ in range(30):
            hs=[tuple(frozenset(rng.sample(range(q),rng.randrange(b+1))) for _ in range(m)) for _ in range(rng.randrange(1,12))]
            # deterministic conditional expectation, using q-scaled integer factors
            pref=[]
            for i in range(m):
                def potential(r):
                    trial=pref+[r]
                    v=0
                    for h in hs:
                        num=(1<<bad_count(h[:len(trial)],trial))
                        for B in h[len(trial):]: num*=q+len(B)
                        v+=num
                    return v
                pref.append(min(range(q),key=potential))
            obj=sum(1<<bad_count(h,pref) for h in hs)
            assert obj*q**m <= len(hs)*(q+b)**m
            # verify expectation and global minimum by direct enumeration
            vals=[sum(1<<bad_count(h,s) for h in hs) for s in schedules]
            assert sum(vals)<=len(hs)*(q+b)**m
            assert min(vals)<=obj
            rnd+=1
    return dict(exhaustive_history_families=cases,random_history_families=rnd,worst_bad_count_at_selected_schedule=worst_best)


class DSU:
    def __init__(self,V): self.p={v:v for v in V}
    def find(self,x):
        while self.p[x]!=x:
            self.p[x]=self.p[self.p[x]];x=self.p[x]
        return x
    def union(self,a,b):
        a,b=self.find(a),self.find(b)
        if a==b:return False
        self.p[a]=b;return True


def forest(V, edges, ids):
    d=DSU(V); F=set()
    for i in sorted(ids):
        a,b=edges[i]
        if d.union(a,b):F.add(i)
    return F


def connected(V,edges,F,a,b,w):
    d=DSU(V)
    for i in F:
        if i<=w:d.union(*edges[i])
    return d.find(a)==d.find(b)


def graph_checks():
    """Stress lemmas 3.2, 3.5, 3.6, 3.7 with exact threshold forest updates.
    Uses t=3 rounds/block, k=2 or 4, r=2 (nonasymptotic scale).
    Distinct weights are edge IDs. An invalid level is recorded eagerly by
    the simulator, and ALL inadmissible batched edges are rejected, not just
    failed lazy tests. All comparisons are oracle operations. Estimates can
    flip only when both spokes exist and lead to distinct portals.
    """
    rng=Random(20261123)
    stats=Counter()
    def call(V,E,first_invalid,depth,t,k):
        stats['calls']+=1;stats['max_depth']=max(stats['max_depth'],depth)
        if not E:return set(),{},set()
        F=set();R={};sp={};P=set();hist={i:[] for i in E};est={};actions={};errors=set();desc_errors=set();local_returns=set();
        rho={i:rng.randrange(t*t) for i in E}
        def portal(v):
            i=sp[v];a,b=E[i];return b if a==v else a
        def pref(i):
            a,b=E[i]
            if a not in sp or b not in sp or portal(a)==portal(b):return 'F'
            return 'F' if connected(V,E,F,a,b,max(sp[a],sp[b])) else 'P'
        for block in range(t):
            B=set()
            for rnd in range(block*t,(block+1)*t):
                for i in E:hist[i].append(pref(i))
                A=[i for i in E if rho[i]==rnd]
                child={};invalid={};spoke_snapshot=sp.copy();oldF=F.copy()
                for i in A:
                    a,b=E[i];p=hist[i][-1];e=p
                    if a in sp and b in sp and portal(a)!=portal(b) and rng.random()<.15:e='F' if p=='P' else 'P'
                    est[i]=e;actions[i]=p
                    if p!=e:errors.add(i)
                    if e=='F':B.add(i);continue
                    stats['projections']+=1
                    child[i]=(portal(a),portal(b))
                    bad=first_invalid.get(i)
                    if bad is None and max(sp[a],sp[b])>i:bad=depth
                    if bad is not None:invalid[i]=bad
                # Nonempty child is strictly smaller in edge count because the first block is all find.
                if child:assert len(child)<len(E)
                Fc,Rc,Ec=call(P,child,invalid,depth+1,t,k) if child else (set(),{},set())
                desc_errors.update(Ec)
                F=forest(V,E,F|Fc|{i for i,j in Rc.items() if j==depth})
                R.update({i:j for i,j in Rc.items() if j<depth})
                for i in child:
                    a,b=E[i];x,y=child[i]
                    if connected(P,child,Fc,x,y,i):
                        stats['lift_checks']+=1
                        assert connected(V,E,F,a,b,max(i,spoke_snapshot[a],spoke_snapshot[b]))
                for i in Fc:assert i not in invalid
                for i,j in Rc.items():
                    if j==depth:
                        stats['first_invalid_returns']+=1;local_returns.add(i)
                        assert connected(V,E,F,*E[i],max(spoke_snapshot[v] for v in E[i]))
                # monotone threshold connectivity for all prior forest edges
                for i in oldF:assert connected(V,E,F,*E[i],i)
            D=set();Sv={};Rbatch={i:first_invalid[i] for i in B if i in first_invalid}
            R.update(Rbatch)
            for v in V:
                reps={}
                for i in B-Rbatch.keys():
                    a,b=E[i]
                    if v!=a and v!=b:continue
                    u=b if v==a else a
                    reps[u]=min(i,reps.get(u,i))
                sel=sorted(reps,key=reps.__getitem__)[:k]
                Sv[v]=set(sel);D.update(reps[u] for u in sel)
            remaining={v for v in V if len(Sv[v])==k};new=[]
            while remaining:
                cnt=Counter(u for v in remaining for u in Sv[v]);u=max(cnt,key=lambda x:(cnt[x],-x))
                if cnt[u]<2:break
                new.append(u);remaining={v for v in remaining if u not in Sv[v]}
            for v in sorted(remaining):
                if not any(u in Sv[v] for u in new):new.append(min(Sv[v]))
            P=P|set(new)
            for v in V:
                if len(Sv[v])!=k:continue
                p=next(u for u in new if u in Sv[v]);i=min(i for i in D if set(E[i])=={v,p})
                sp[v]=min(i,sp.get(v,i))
            F=forest(V,E,F|D)
            for i in B-Rbatch.keys():
                a,b=E[i];stats['batch_edge_checks']+=1
                assert connected(V,E,F,a,b,i) or (a in sp and b in sp and max(sp[a],sp[b])<=i)
            for v,i in sp.items():assert connected(V,E,F,*E[i],i)
        for i,h in hist.items():
            bad=set();last_find=-1
            for bl in range(t):
                H=h[bl*t:(bl+1)*t]
                assert 'FP' not in ''.join(H)
                proj=[bl*t+j for j,a in enumerate(H) if a=='P']
                if proj:bad.add(proj[-1])
                if 'F' in H:last_find=bl
            if last_find>=0:bad.update(last_find*t+j for j,a in enumerate(h[last_find*t:(last_find+1)*t]) if a=='F')
            assert len(bad)<=2*t
            if rho[i] in bad:errors.add(i)
        # For child rejections with first invalid projection here, check the assigned action is bad or misestimated.
        for i in E:
            if i in R:assert i in first_invalid
        # Check local charge for every rejected edge returned from a child.
        for i in local_returns:assert i in errors
        allerr=errors|desc_errors
        for i in E:
            if i not in allerr and i not in first_invalid:
                stats['error_free_edge_checks']+=1
                assert i not in R
                assert connected(V,E,F,*E[i],i), (V,E,i,hist[i],rho[i])
            if not connected(V,E,F,*E[i],i):
                stats['unsupported_edges']+=1
                # At nonroot a previously invalid edge can fail without a local error;
                # error is charged to its ancestor. R marks it.
                assert i in allerr or i in R
        assert not (F&first_invalid.keys())
        return F,R,allerr
    for _ in range(2500):
        n=rng.randrange(4,14);V=set(range(n));m=rng.randrange(n,4*n+1)
        E={i:tuple(rng.sample(range(n),2)) for i in range(m)}
        F,R,err=call(V,E,{},1,3,rng.choice([2,4]));assert not R
        for i in E:
            if not connected(V,E,F,*E[i],i):assert i in err
        stats['root_instances']+=1;stats['root_edges']+=m
    return dict(stats)


def transfer_checks():
    # Histograms of bits are not sufficient for exact weighted contraction.
    a=(1,0);b=(0,1);assert Counter(a)==Counter(b)
    w=(1,0);dot=lambda a,b:sum(x*y for x,y in zip(a,b))
    assert dot(a,w)%3!=dot(b,w)%3
    # Multilinear correction identity for an exact affine row contraction.
    # F = sum_X product_j (a_j(X)+delta_j(X)), selected corrections expanded.
    rng=Random(702);cases=0
    for _ in range(500):
        M=rng.randrange(1,8);n=rng.randrange(1,5);P=rng.choice([3,8,32,128])
        A=[[rng.randrange(P) for _ in range(1<<n)] for _ in range(M)]
        B=[v.copy() for v in A];S=rng.sample(range(M),rng.randrange(M+1))
        for i in S:B[i]=[rng.randrange(P) for _ in range(1<<n)]
        def modprod(xs):
            a=1
            for x in xs:a=a*x%P
            return a
        actual=sum(modprod(B[i][x] for i in range(M)) for x in range(1<<n))%P
        expansion=0
        for mask in range(1<<len(S)):
            T={S[j] for j in range(len(S)) if mask>>j&1}
            expansion+=sum(modprod((B[i][x]-A[i][x]) if i in T else A[i][x] for i in range(M)) for x in range(1<<n))
        assert expansion%P==actual;cases+=1
    # Uniform valuation-gap pruning of the exact subset expansion.
    pruned=allterms=vcases=0
    for _ in range(500):
        M=rng.randrange(1,9); P=rng.randrange(1,19); mod=1<<P; N=rng.randrange(1,7)
        alpha=[rng.randrange(4) for _ in range(M)]; g=[rng.randrange(6) for _ in range(M)]
        base=[[2**alpha[i]*rng.randrange(-20,21) for _ in range(N)] for i in range(M)]
        delta=[[2**(alpha[i]+g[i])*rng.randrange(-20,21) for _ in range(N)] for i in range(M)]
        full=sum(prod(base[i][x]+delta[i][x] for i in range(M)) for x in range(N)) % mod
        reduced=0
        for mask in range(1<<M):
            allterms+=1
            S={i for i in range(M) if mask>>i&1}
            term=sum(prod(delta[i][x] if i in S else base[i][x] for i in range(M)) for x in range(N))
            if sum(alpha)+sum(g[i] for i in S)>=P:
                assert term%mod==0;pruned+=1
            else:reduced+=term
        assert reduced%mod==full;vcases+=1
    # Actual native kernel, capacity L=2, anchor T=3. Both ends of each wire
    # receive the same slot number; the second legal packing swaps both ends.
    L,T=2,3
    C=prod(T-j for j in range(-L,L)); Cprime=prod(-j for j in range(-L,L) if j)
    def W(k):return Fraction(C,Cprime*(T-k))
    layouts=[(0,1),(1,0)]
    matrices=[[[W(pi[y]-pi[x]) for y in range(2)] for x in range(2)] for pi in layouts]
    assert Counter(x for row in matrices[0] for x in row)==Counter(x for row in matrices[1] for x in row)
    # Integer vertex tensors pin X=(1,0), Y=(1,1).
    values=[prod(row[0] for row in M) for M in matrices]
    assert values==[300,600]
    assert values[0]%3==values[1]%3==0
    assert values[0]%8!=values[1]%8
    # One literal sign change in an otherwise identical incidence graph.
    sat=[0,0]
    for x,y,z,w0 in product([False,True],repeat=4):
        sat[0]+=int((x or y or z) and (x or y or w0))
        sat[1]+=int((x or y or z) and (not x or y or w0))
    assert sat==[13,12] and sat[0]%3!=sat[1]%3
    return dict(histogram_collision=[a,b],weighted_contraction=[dot(a,w),dot(b,w)],correction_cases=cases,
                native_kernel_matrices=[[[int(z) for z in row] for row in M] for M in matrices],
                native_kernel_values=list(map(int,values)),native_kernel_mod8=[int(v%8) for v in values],sat_counts=sat,valuation_gap_cases=vcases,subset_terms=allterms,pruned_terms=pruned)

if __name__=='__main__':
    print(json.dumps(dict(maxima=maxima_checks(),schedule=schedule_checks(),graphs=graph_checks(),transfer=transfer_checks()),indent=2))
