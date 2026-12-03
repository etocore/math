# Exact threshold-erasure preservers and the decoding barrier

## Model and theorem
Let E be a finite labeled matroid of rank R, each element having a real threshold weight. For each prefix A=E_{≤t} and every common deletion set D of size <k, a preserver S must satisfy cl((S∩A)\D)=cl(A\D). The reference can lose rank, and these losses must be reproduced, not hidden. Multiple copies are separate labels.

For every cocircuit C of the ambient matroid, define the clipped profile p_C(A)=min(k,|C∩A|). A subset B⊆A preserves closure after every common deletion of size <k **if and only if** the profiles agree. To see necessity, if B has a smaller clipped count on C, delete B∩C. Some surviving member of A avoids the hyperplane E\C while all surviving members of B lie in it. For sufficiency, if closure differs then some e in A\D lies outside a hyperplane containing B\D (extend a basis of B\D together with e to a basis, then drop e). All B∩C lie in D, so its count is less than k; A∩C has strictly larger count because e survives, a contradiction.

On disjoint label sets, profiles add coordinatewise with saturation at k. Thus profile reduction composes across shards, provided every shard uses the same ambient matroid, thresholds, and k, and the labels are disjoint. This is an equality for fixed arbitrary deletions, not just a pairwise connectivity assertion.

With distinct weights, the **unique inclusion-minimal and minimum-cardinality preserver** consists of exactly those elements which increment some clipped coordinate at their own threshold. Every such e is mandatory at that threshold, because e is the only new label and removing it leaves at most the preceding full profile. Conversely, induction on prefixes shows that the mandatory labels achieve the full profile: every skipped e has a zero clipped increment. Equivalently, take the first k appearances in each cocircuit and union their labels. With ties, write p^- and p^+ for full profiles before and after the block. The feasible selections within this block are exactly those B satisfying |B∩C|≥p^+_C−p^-_C for all C. Prior choices are irrelevant once their profiles are correct. This yields independent finite multicover problems per distinct threshold for any additive nonnegative record cost, distinct from the weights controlling which queries must be preserved.

## Two realizations and an exact barrier
Graphic matroid: the membership test for edge uv of distinct weight is whether the u–v minimum unit-capacity cut among strictly earlier edges has size <k. Indeed, its endpoints lose connectivity after some <k deletions exactly then. Thus maximum flow gives an exact polynomial algorithm, even when k varies. Already a triangle of three earlier edges followed by a parallel copy of the first edge gives a strict improvement over two successive greedy forests when k=2: both forests together keep the copy, but the first three edges suffice and are mandatory.

Binary linear matroid: the membership test is NP-complete with k in the input, even for the last element and all weights distinct. It is in NP by presenting <k earlier labels whose deletion leaves e outside the span and checking by elimination. For hardness take a binary nearest-codeword instance with generator G, target y and Hamming budget b. Give column i the vector a_i=(G_{:,i},y_i), give the last element vector e=(0,…,0,1), and set k=b+1. The last element is mandatory iff there is a linear functional taking value 1 on e and nonzero on ≤b earlier columns, iff some (x,1) has wt(xG+y)≤b. This is exactly nearest codeword. A separating functional exists whenever e survives outside the earlier span; conversely delete precisely the earlier labels on which the functional is nonzero. This proves hardness for computing the exact unique minimum set, not for the (already known) small greedy preserver, and does not imply hardness for any fixed k.

## Prior art and scope
[Dey–Kavitha, §4](https://arxiv.org/html/2605.13800v1) already use successive min-cost bases to preserve optimal surviving bases. Their preservation target is mathematically equivalent to these prefix-closure tests: greedy yields an optimal basis with each prefix count maximal, and any strictly smaller prefix rank of a same-rank subset forces strictly larger optimal total weight by summation against successive positive threshold gaps. If ranks differ, the subset cannot contain a full surviving basis at all. Do not claim the layered theorem or the preserver formulation as novel.
[When Elements Fail, §1.1 and §3](https://arxiv.org/html/2611.16333v1) treats a different optimization target, preserving the original rank after failures, explicitly distinguishes basis preservers, and also proves deletion-closure compression. [Karger’s sparse-certificate comparison](https://people.csail.mit.edu/karger/Papers/skeleton-journal.pdf) discusses the known graph capped-cut criterion. [Berlekamp–McEliece–van Tilborg (1978)](https://authors.library.caltech.edu/records/aw9vs-ann16) supplies the classical NP-complete decoding problem. The useful addition here is the exact labeled all-prefix optimizer and its graphic/binary computational split, not a priority assertion.

## Exact finite check
For every list of up to four labeled vectors in GF(2)^2, k=1,2,3, and every candidate subset, the replay compares the profile, an independent explicit XOR-span calculation for all allowed prefix deletions, and containment of the predicted mandatory set. Totals: 1,020 list/budget cases and 14,040 candidate tests.

```python
from itertools import product
def signature(A,S,k):
    B=[a for i,a in enumerate(A) if (S>>i)&1]
    return tuple(min(k,sum((a&f).bit_count()%2 for a in B)) for f in range(1,4))
def span(A,mask):
    X={0}
    for i,a in enumerate(A):
        if mask>>i&1: X|={x^a for x in X}
    return X
cases=checks=0
for n in range(1,5):
 for A in product(range(4),repeat=n):
  for k in range(1,4):
   F=(1<<n)-1
   T=0
   for j in range(n):
    P=(1<<j)-1
    if signature(A,P,k)!=signature(A,P+(1<<j),k): T|=1<<j
   for S in range(F+1):
    clipped=all(signature(A,S&((1<<j)-1),k)==signature(A,(1<<j)-1,k) for j in range(1,n+1))
    brute=all(span(A,(S&((1<<j)-1))&~D)==span(A,((1<<j)-1)&~D)
              for j in range(1,n+1) for D in range(1<<j) if D.bit_count()<k)
    assert clipped==brute==(S&T==T)
    checks+=1
   cases+=1
print(cases,checks)
```
