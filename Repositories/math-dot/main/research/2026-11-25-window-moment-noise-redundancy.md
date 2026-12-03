# When an extra exact moment does not help

Take any probability measure μ supported on K=[−1,−t]∪[t,1], with 0<t<1. The desired scalar is its mass on the positive window. Observe moments with deterministic coordinatewise error δ_j, meaning the report can differ from ∫x^j dμ by at most δ_j. Consider worst-case ambiguity: the largest difference in positive-window mass between two measures that accept the same report. Since the output is scalar, half that worst diameter is exactly the minimax absolute reconstruction error (output the midpoint of feasible extremes).

The surprising feature is that the usefulness of a new exact moment need not change monotonically as a preexisting reading gets noisier. For first-moment noise δ<t, the exact condition for adding moment x^j, odd j>1, to improve the worst case is
```
δ_j < | (t^j − t + (1+t^j)δ)/(1+t) |.
```
Thus even a *perfect* cubic reading gives **no** worst-case gain at δ=(t−t³)/(1+t³), yet it strictly helps on either side within [0,t). For instance t=1/2 gives δ=1/3 and ambiguity 7/9 with or without the exact cubic. This is a statement about worst-case ambiguity, not an assertion that adding data can make inference worse.

## Reduction and certificates
Two distributions can share a report precisely when their moment differences fit double the individual noise budgets. Every signed zero-mass measure of total variation ≤2 is a difference of probabilities (add common mass to its two Jordan parts). Reflection changes the sign of the desired positive-window discrepancy for such a signed measure. Antisymmetrizing the difference therefore preserves its signed discrepancy, removes even moment differences, and keeps each odd constraint. Consequently it is exact to write the difference as τ minus its reflection, where τ is a signed measure on [t,1] with TV≤1. Its odd moment constraints are |∫x^j dτ|≤δ_j and the objective is total mass of τ. This is the same two-world reduction principle as for phase ambiguity, with total variation instead of network-distance potentials.

The first-moment-only upper bound follows from |1−2x/(1+t)|≤(1−t)/(1+t) on [t,1]. It is tight: when δ<t the unique maximizing τ is
```
τ = ((1+δ)/(1+t)) point_mass(t) − ((t−δ)/(1+t)) point_mass(1).
```
Equality requires full TV on the two extremal residual points, the displayed signs, and first-moment integral δ. The added odd moment rules out this optimizer exactly when its permitted tolerance is smaller than the absolute value of its moment there, giving the stated criterion. Compactness then makes the reduction strict, not merely possible. When δ≥t, the first-only ambiguity is 1; it stays 1 with the extra reading iff δ_j≥t^j, since for mass 1 the signed optimizer must itself be a probability and its j-th moment is at least t^j.

For the clean control δ=δ_3=0, the two-moment ambiguity is explicitly (M−c)/(M+c), where s=sqrt((1+t+t²)/3), M=2s³ and c=t+t². The cubic u(x)=(1+t+t²)x−x³ exactly ranges from c at both endpoints to M at s. So 2u/(M+c) has uniform target error (M−c)/(M+c). The signed measure supported at t,s,1 with signs +,−,+ and proportional masses ((s−s³)/(t−t³), −1, s−t(s−s³)/(t−t³)) annihilates x and x³; normalize total variation to one. It attains the bound because all three signs match the extremal residual. Thus the perfect-cubic redundancy at the intermediate noise level does not come from the cubic always being uninformative.

For any finite set of surviving moments the exact dual is the infimum of ||1−Σλ_j x^j||∞ plus Σδ_j|λ_j| over odd j. This follows by support-function separation on the compact convex set of signed moment/target vectors of TV≤1; zero tolerances follow by relaxing to positive tolerances and taking the compactness limit. With arbitrary s silent corrupted coordinates and r known erasures, take the largest of the same optima after deleting up to r+2s moment labels: use the union of corrupted labels in two worlds for the upper bound, and for the reverse split a maximizing deletion pattern and report the other world's true values on the assigned bad coordinates. This general statement does not assume a fixed number of atoms, and does not transfer directly to the calibrated finite-peak inverse problem without respecting that constraint.

[Han–Jiao–Weissman, Lemma 25](https://proceedings.mlr.press/v75/han18b/han18b.pdf) already establish classical exact matching and best polynomial approximation; [Musco et al.](https://proceedings.mlr.press/v291/musco25a.html) study noisy Chebyshev moments and Wasserstein loss. The addition here is a closed condition for redundancy of one extra moment on separated support with coordinatewise noise, and the explicit intermediate-noise counterexample. The prior [filter-degree note](2026-11-25-window-filter-degree-frontier.md) constrains value and derivative of an implemented filter; it is a distinct objective. No priority claim.

Independent exact rational replay enumerates vertices of the signed-weight polytope on three positive support points for 63 cases. It tests the sharp redundancy threshold in both directions against the full first-only value (the continuous result is proved above).

```python
from fractions import Fraction as F
from itertools import product, combinations
def solve(A,b):
    M=[list(map(F,a))+[F(y)] for a,y in zip(A,b)]
    for i in range(3):
        k=next((j for j in range(i,3) if M[j][i]),None)
        if k is None: return
        M[i],M[k]=M[k],M[i]
        M[i]=[v/M[i][i] for v in M[i]]
        for j in range(3):
            if j!=i:
                z=M[j][i]
                M[j]=[x-z*y for x,y in zip(M[j],M[i])]
    return [row[-1] for row in M]
def maximum(t,d,e):
    R=(t,(1+t)/2,F(1))
    best=F(0)
    for S in product((-1,1),repeat=3):
        H=[(tuple(-int(i==j) for j in range(3)),F(0)) for i in range(3)]
        H+=[((1,1,1),F(1))]
        for j,err in [(1,d),(3,e)]:
            for u in (-1,1): H.append((tuple(u*s*x**j for s,x in zip(S,R)),err))
        for I in combinations(H,3):
            z=solve(*zip(*I))
            if z is not None and all(sum(v*w for v,w in zip(a,z))<=b for a,b in H):
                best=max(best,sum(v*w for v,w in zip(S,z)))
    return best
n=0
for t in (F(1,4),F(1,2),F(3,4)):
    cross=(t-t**3)/(1+t**3)
    for d in (F(0),cross/2,cross,(cross+t)/2,t,F(1)):
        q=abs((t**3-t+(1+t**3)*d)/(1+t)) if d<t else t**3
        baseline=min(1,(1-t+2*d)/(1+t))
        for e in set((F(0),q/2,q,2*q)):
            assert (maximum(t,d,e)==baseline)==(e>=q)
            n+=1
print(n)
```
