# One-swap exact threshold-erasure preservers

This is an alternative to maintaining the fragile minimum subset of the [recourse note](2026-11-25-planar-threshold-erasure-and-recourse.md). For a labeled matroid M of rank R and erasure budget k−1, take N to be the matroid union of k copies of M. On an input set A, return F(A), the greedy basis in N under the common threshold order with a fixed label tie-break. Then:

1. |F(A)|≤kR. At every threshold and after any shared set D of fewer than k deletions, the M-closure of the retained survivors equals that of the full survivors.
2. One insertion or deletion in the underlying input changes F(A) by at most one removal and one addition.
3. F(A∪B)=F(F(A)∪F(B)), with a common ambient matroid and order. This holds even if shards overlap as sets of the same labeled elements.
4. Relative to minimum cardinality, the size factor is at most k and can approach k. This is a size-versus-recourse guarantee for this construction, not a universal lower bound for all stable algorithms.

## Proof
The matroid union independence criterion is that each subset X has |X|≤k r_M(X). If e is rejected by greedy in N, some violating X containing e lies within the earlier accepted labels plus e. By independence of X−e and monotonicity of rank, |X−e|=k r_M(X)=k r_M(X−e). The partition of X−e into k independent sets therefore consists of k disjoint full-rank bases of X in M. After fewer than k deletions, at least one whole basis survives, and it spans e. Since this holds at the moment each e was rejected, it holds for every later threshold. Every retained surviving label is already in the input, proving closure equality. The initial total size follows directly from partition into k independent sets.

For one deletion of a label e, examine N-ranks of each prefix before and after the deletion. Their difference is zero before e; after e it is 1 exactly as long as e is outside the N-closure of the prefix without e. Once the difference turns 0 it stays 0. Greedy accepts exactly where rank increases. Thus e can drop and at most one later label can enter; insertion reverses this relation. This bounds recourse in the list itself, not how quickly an oracle or a particular implementation updates it.

For merging, each greedy basis in N spans each corresponding prefix in N. Taking unions preserves that prefix closure, so greedy on the merged compressed shards has exactly the same rank increments and accepted labels as on their full union. For a fixed raw input of rank r in M, any admissible subset needs ≥r labels even with no erasures, while F(A) uses ≤kr. To see that the factor k is approached, take the uniform M=U_{R,kR} with distinct weights and k fixed. The union matroid accepts every label. The minimum preserver is the first R+k−1 labels: each has an earlier threshold witness against omission, and after those labels at least R always survive. The ratio kR/(R+k−1) tends to k as R grows. For k=2 one can also realize an asymptotically tight size gap over GF(2): take a standard basis, then its all-ones sum, then labeled copies of the basis. The first R+1 vectors keep full span after one deletion, each is mandatory at its threshold, and the union rank is 2R.

## Related work and exact checks
[Dey–Kavitha](https://arxiv.org/html/2605.13800v1) already obtain the kR deletion-preserving size guarantee via successive minimum bases (shift their deletion budget by one). [Liang et al.](https://maths-people.anu.edu.au/brent/pd/rpb204.pdf) use stable strong connectivity certificates for graphs, and [Dynamic Matroids](https://drops.dagstuhl.de/storage/00lipics/lipics-vol388-esa2026/html/LIPIcs.ESA.2026.57/LIPIcs.ESA.2026.57.html) studies dynamic minimum bases and matroid-union applications. The result here combines classical matroid-union and greedy facts for the exact all-threshold erasure target with an explicit size-gap example. Not a priority claim. The replay uses direct partitions and XOR span, checking 4,092 labeled list/budget cases and 112,344 shard splits, plus all single deletions and all allowed erasures.

```python
from itertools import product
from functools import lru_cache

def check(A,k):
    n=len(A); full=(1<<n)-1
    @lru_cache(None)
    def span(S):
        if not S: return frozenset({0})
        p=S&-S
        V=span(S^p)
        return V|frozenset(v^A[p.bit_length()-1] for v in V)
    @lru_cache(None)
    def pack(S,t):
        if not S: return True
        if not t: return False
        P=S
        while P:
            if len(span(P))==1<<P.bit_count() and pack(S^P,t-1): return True
            P=(P-1)&S
        return False
    def greedy(A):
        S=0
        for i in range(n):
            p=(1<<i)&A
            if p and pack(S|p,k): S|=p
        return S
    S=greedy(full)
    for q in range(n):
        assert (S^greedy(full^(1<<q))).bit_count()<=2
    for P in range(full+1):
        Q=full^P
        assert greedy(greedy(P)|greedy(Q))==S
        if P.bit_count()<k:
            for j in range(n+1):
                t=(1<<j)-1
                assert span(t&~P)==span(t&S&~P)
    return 2**n
count=cases=0
for n in range(1,6):
    for A in product(range(4),repeat=n):
        for k in (1,2,3):
            count+=check(A,k);cases+=1
print(cases,count)
```
