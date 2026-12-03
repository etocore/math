# The optimal terrace sequence orders itself on each monotone half

In [TerracedZonal §2.1](https://arxiv.org/html/2611.15783v1), the preliminary dynamic program chooses each integer population from a sliding interval and pays a positive cost per change, without imposing monotonicity. The ideal sequence y is proportional to sin of the strip midpoint and increases then decreases. I checked that every exact optimum of that preliminary problem is already ordered away from the one possible terrace spanning the turn. Combined with the preceding bulk estimate, this controls all cross-terrace rotation interactions in a fixed bulk region before the point-count repair.

## Exchange lemma for a Potts chain
Let real data y_i be nondecreasing, with a finite allowed label interval [l_i,u_i] at each site, both endpoints nondecreasing. Suppose for labels m>n, the unary difference F(m,y)−F(n,y) is nonincreasing in y. Add a strictly positive position-dependent penalty at each edge where the two labels differ. Then every minimum labeling is nondecreasing. More locally, even within a longer chain, two adjacent maximal constant runs wholly contained in such a regime cannot form a descending step.

Indeed, consider adjacent maximal runs with labels m>n. Both recolorings (first run to n, or second run to m) are legal, since the allowed intervals' endpoints move monotonically and the labels are inverted. If F(m,y)>F(n,y) anywhere in the second run, the inequality is non-strict everywhere in the first run, so recolor the first. Otherwise recolor the second, with no increase in its unary costs. Either recoloring removes the edge separating the runs. A different outer edge cannot become newly charged, because any outer edge of a maximal run was already a change. The objective strictly drops. The decreasing-data case is the reversed chain.

For the actual stretching cost (Eq. 6) this condition holds: ignoring the positive common constant, expand
```
F(m,y)=m^(4/3)y^(-1/3)−2m^(1/3)y^(2/3)+m^(-2/3)y^(5/3).
∂m∂y F=−(4/9)m^(1/3)y^(-4/3)−(4/9)m^(-2/3)y^(-1/3)−(10/9)m^(-5/3)y^(2/3)<0.
```
The rounded sliding windows have monotone lower and upper cutoffs on each half; truncation below at 1 preserves this. Thus the runs wholly in each half are strictly ordered by label (one per label in that half). There is at most one exceptional run that intersects both halves.

## Geometric consequence
Take the unrepaired optimal sequence, placing its zonal heights with its actual point count (which is Θ(N) since K=Θ(√N) and total population discrepancy is O(KN^(1/3))). In a fixed bulk band, the [previous bound](2026-11-25-spherical-terrace-locality-audit.md) eliminates unequal-population rotations up to an exponentially small total. For an equal-population pair in different runs, either it crosses the turn cut or it straddles one of the two boundaries of the exceptional run. Across a fixed cut, at most d pairs are separated by d indices. Each bulk pair has absolute rotation energy at most C√N exp(−c d) by zonal spacing and lcm≥c√N. Hence their aggregate across three cuts is O(√N), which is smaller than N^(2/3). This establishes a genuinely smaller cross-terrace remainder throughout the fixed bulk under the preliminary algorithm, without needing a conjecture about which populations recur.

The point-count repair is not covered: the theorem uses unconstrained optimality and deliberately does not identify the unrepaired system with the requested N-point output. This also does not remove the polar or in-terrace approximation terms. [Boykov–Veksler–Zabih](https://www.cs.cornell.edu/~dph/papers/bp-long.pdf) discuss position-weighted Potts models; the argument here exploits the additional single-crossing unary and ordered feasibility properties of this chain. No priority claim. An independent exact integer exhaustive control checks all optimizers on 300 monotone squared-cost chains with varying windows and seam costs, including 79 ties.

```python
from itertools import product
from random import Random
r=Random(20261125)
cases=ties=0
for z in range(300):
    n=r.randrange(2,7)
    y=sorted(r.randrange(1,8) for _ in range(n))
    lo=sorted(r.randrange(1,4) for _ in range(n))
    hi=sorted(r.randrange(4,7) for _ in range(n))
    w=[r.randrange(1,15) for _ in range(n-1)]
    best=None
    opts=[]
    for m in product(*(range(a,b+1) for a,b in zip(lo,hi))):
        E=sum((a-b)**2 for a,b in zip(m,y))+sum(c for a,b,c in zip(m,m[1:],w) if a!=b)
        if best is None or E<best:
            best,opts=E,[m]
        elif E==best:
            opts.append(m)
    assert all(all(a<=b for a,b in zip(m,m[1:])) for m in opts)
    cases+=1
    ties+=len(opts)>1
print(cases,ties)
```
