# Exact indistinguishability diameter for unsigned phase networks with noisy signed chords

Let G be a connected undirected base graph with an a priori bound a_e on the absolute principal phase difference across each edge. Its unsigned reading is the magnitude of that difference (equivalently its cosine, when exact). Let b be the diameter of the shortest-path metric of these bounds, and assume b<π/2. Add a list H of oriented signed relative-angle readings with independent deterministic angular error at most ε_h. Erasing a signed reading deletes it from H. Let Q be the graph G augmented by every surviving h, treated as undirected of length ε_h, while original edges retain lengths a_e. Length zero is allowed and amounts to contraction.

For two configurations define their distance as the least possible maximum circular vertex distance after one common rotation. Then the **largest distance between two configurations compatible with the same data is exactly the diameter of Q**, taking the supremum over data and admissible configurations. This is a pairwise ambiguity, not an assertion that a reconstruction algorithm attains half of it. The result is nonadaptive, worst-case over the actual magnitudes, and does not require phase separation or a typical-data assumption. It assumes the extra signed measurements between the specified pairs are physically available.

## Proof
Fix a root at angle zero in each world. Circular triangle inequality along a base shortest path places each vertex in [−b,b], so it has a canonical real lift. Lift differences between vertices have absolute value <π and hence are the principal differences; in fact their absolute value is at most the base shortest-path length, by the same circular triangle inequality.

If θ and φ produce the same data, the real difference d=θ−φ changes by at most 2a_e on each base edge. On a signed chord the two true angles both lie within ε_h of the same reported angle modulo 2π. The raw difference between these two true angles is <π because each has absolute value at most b, so the circular triangle inequality gives |d_u−d_v|≤2ε_h. Hence |d_u−d_v|≤2dist_Q(u,v); its oscillation is ≤2diam(Q)≤2b<π. In this range the best common rotation halves the oscillation: the midpoint attains it, and the two extrema are at circular distance equal to their separation, giving the lower bound. The same upper bound remains true under arbitrary noise in the unsigned readings, since it used the hard bounds a_e, not the observed magnitudes.

For sharpness choose a diameter endpoint p and set f(v)=dist_Q(p,v). The two worlds θ_v=f(v), φ_v=−f(v) respect the bounds a_e and give identical unsigned data on every original edge. Their signed differences across h are opposite numbers with absolute value ≤ε_h, so both accept the common report zero. The pair distance is diam(Q). This also proves sharpness if unsigned noise allows at least exact reports. With up to r observed signed erasures, the corresponding exact worst case is max_{|D|≤r} diam(Q−D), under unchanged base magnitude constraints.

## Concrete consequence on a 20-vertex ring
Let all base bounds equal a, with 10a<π/2. Four exact local signed readings contract four ring edges: regardless of where they are placed, the remaining cycle has 16 edges and diameter 8a (also 8a after one loss, when there are 17 edges). Four exact nonlocal readings from vertex 0 to 4, 8, 12, and 16 contract those five anchor vertices together. There are then five loops of four original edges, joined at the contracted anchor, and the diameter is 4a. Losing one signed chord merges two adjacent loops into a loop of length eight, with others of length four, giving diameter 6a. The gains are exact for these designs, not a claim of global placement optimality. This is how network redundancy geometry makes a previously qualitative phase ambiguity question into a quantitative sensor-placement objective.

## Baselines and replay
[Angular synchronization](https://web.math.princeton.edu/~amits/publications/angular_synchronization.pdf) treats signed edge offsets and noisy algorithms. [Cycle shortcut augmentation](https://doi.org/10.4230/LIPIcs.SWAT.2016.27) is classical but there uses geometric shortcut lengths and continuous diameter; here shortcut length is angle-error budget, independent of physical distance. Compare also the [earlier sign-branch note](2026-11-25-robust-cycle-signs.md), which asks whether a specific magnitude instance has another sign assignment rather than bounding its worst possible reconstruction separation under a chosen measurement layout. This transfer uses standard shortest-path potentials and reflection; no worldwide novelty claim.

The replay enumerates integer phase worlds independently for all small cycles of length 3–5, grouping by exact unsigned data and testing all choices of up to two chords of tolerance 0 or 1. Units may be rescaled to lie within the small-angle region. It checks 293 designs and the 20-cycle claim with every single chord erasure.

```python
from itertools import product, combinations
from collections import defaultdict

def metric(n, chords):
    d=[[0 if i==j else (1 if (i-j)%n in (1,n-1) else n+1)
        for j in range(n)] for i in range(n)]
    for i,j,w in chords:
        d[i][j]=d[j][i]=min(d[i][j],w)
    for k in range(n):
        for i in range(n):
            for j in range(n):
                d[i][j]=min(d[i][j],d[i][k]+d[k][j])
    return max(map(max,d))

checks=0
for n in range(3,6):
    buckets=defaultdict(list)
    for tail in product(range(-n//2,n//2+1),repeat=n-1):
        x=(0,)+tail
        sig=tuple(abs(x[i]-x[(i+1)%n]) for i in range(n))
        if max(sig)<=1: buckets[sig].append(x)
    for k in range(3):
        for pairs in combinations(list(combinations(range(n),2)),k):
            for weights in product((0,1),repeat=k):
                C=[(*p,w) for p,w in zip(pairs,weights)]
                best=0
                for group in buckets.values():
                    for x,y in combinations(group,2):
                        z=[a-b for a,b in zip(x,y)]
                        if all(abs(z[i]-z[j])<=2*w for i,j,w in C):
                            best=max(best,max(z)-min(z))
                assert best==2*metric(n,C)
                checks+=1

star=[(0,i,0) for i in (4,8,12,16)]
local=[(i,i+1,0) for i in (0,4,8,12)]
for C,expected in [(star,(4,6)),(local,(8,8))]:
    assert (metric(20,C),max(metric(20,C[:i]+C[i+1:]) for i in range(4)))==expected
print(checks)
```
