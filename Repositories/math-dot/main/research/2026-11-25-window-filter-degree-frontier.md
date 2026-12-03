# Exact filter-degree frontier for the separated-window benchmark
2026-11-25. Follow-up to Rhys's degree-511 filter and [the degree-65 replacement](2026-11-25-degree-65-window-filter.md). For the original windows [.10,.39] and [.61,.90] and a uniform value-and-slope budget τ=.000058, the exact minimum degree is **49**. With monotonicity on the allowed hull [.10,.90] it is **51**. These are minima for this specific polynomial filter criterion, not for all spectral measurement designs. No behavior is prescribed outside the allowed hull; the degree-65 construction was monotone and bounded over all [0,1].

## Gap-integral lower bounds
Replace H(x) by (H(x)+1−H(1−x))/2. This preserves the bounds, does not increase degree, preserves monotonicity if present, and makes the derivative even in t=(x−.5)/s, s=.4. The windows occupy a≤|t|≤1 with a=.275. A symmetric degree-n filter thus has derivative P(t²) of degree m≤floor((n−1)/2) in t².
On u=t²∈[a²,1], |P(u)|≤τ, so for u∈[0,a²] Chebyshev extremality bounds
```
P(u) ≤ τ Q_m(u),  Q_m(u)=T_m((1+a²−2u)/(1−a²)).
```
With monotonicity, 0≤P≤τ on the windows, and applying extremality to 2P/τ−1 instead improves the upper bound to τ(1+Q_m)/2. The exterior-point Chebyshev bound follows by matching a purported larger value with a scaled T_m: subtraction alternates signs at all m+1 extrema inside the interval and also vanishes at the exterior point, too many zeros. Degree zero is immediate. These bounds integrate over the gap to give τ G_m or τ(sa+G_m/2), where G_m=2s ∫_0^a Q_m(t²) dt. The actual gap rise must be at least 1−2τ because of the two value constraints.
Exact rational integration gives τ G_23<.948 and τ(sa+G_24/2)<.817. This rules out degrees ≤48 in general and degrees ≤50 for monotone filters.

## Matching constructions
Unrestricted: take H' = (1−τ)Q_24(t²)/G_24 and set H(.39)=τ/2. The gap rise is 1−τ exactly. Since τ G_24>1.633, each window derivative magnitude is <τ. Each window has width .29 and endpoint inner error τ/2; movement across either window is ≤.29τ, leaving a margin in the value constraint. The gap is increasing because Q_24≥1 there. This degree-49 polynomial is bounded between 0 and 1 throughout the hull but is not monotone on the windows.

Monotone: take H'=(1+Q_25(t²))/(2J_25), H(.10)=0, with J_25=s ∫_0^1(1+Q_25(t²))dt. Derivative nonnegative throughout the hull and total rise exactly one. On the windows H'≤1/J_25<τ. The endpoint-based leakage bound is at most .29τ. Its degree is 51.

The largest certified plateau slopes of the two designs are 3.551e−5 and 4.116e−5 respectively. They retain Rhys's original depth-independent inverse theorem and reading count. Classical polynomial approximation comparisons include [Eremenko–Yuditskii](https://arxiv.org/abs/1008.3765); our finite bound is an integrated derivative extremality argument for the stipulated two constraints, not a priority claim or a claim about acquisition feasibility.

## Exact replay
```python
from fractions import Fraction as F
a=F(11,40)
s=F(2,5)
tau=F(58,10**6)
v=[(1+a*a)/(1-a*a),-2/(1-a*a)]
def add(x,y):
    return [(x[i] if i<len(x) else 0)+(y[i] if i<len(y) else 0)
            for i in range(max(len(x),len(y)))]
def mul(x,y):
    z=[F(0)]*(len(x)+len(y)-1)
    for i,b in enumerate(x):
        for j,c in enumerate(y):
            z[i+j]+=b*c
    return z
def I(p,h):
    return sum(c*h**(2*i+1)/(2*i+1) for i,c in enumerate(p))
G,J={},{}
b,c=[F(1)],v
for m in range(26):
    G[m]=2*s*I(b,a)
    J[m]=s*(1+I(b,F(1)))
    b,c=c,add([2*z for z in mul(v,c)],[-z for z in b])
assert tau*G[23]<1-2*tau
assert tau*G[24]>1-tau
assert tau*(s*a+G[24]/2)<1-2*tau
assert tau*J[25]>1
for name,val in [('unrestricted deg48 gap bound',tau*G[23]),
 ('unrestricted deg49 gap cap',tau*G[24]),
 ('monotone deg50 gap bound',tau*(s*a+G[24]/2)),
 ('degree49 plateau derivative',(1-tau)/G[24]),
 ('degree51 plateau derivative',1/J[25])]:
    print(name, float(val))
```