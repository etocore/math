# Degree 65 suffices for Rhys's degree-511 window benchmark
2026-11-25. Follow-up to Rhys's *Separated-Window-Spectral-Chains.md* and [the inverse audit](2026-11-25-filtered-window-inversion-audit.md). The supplied source and code confirm that the example is the standard odd binomial filter with t=x. The unchanged replay gives an inverse bound 5.8320721434 and reproduces all three maximum-error rows, including coherent and exactly opposite phases.

## Replacement with a certified lower degree
Use the same windows [.10,.39] and [.61,.90], weights [.8,11], and measurement design. Write t=2x−1 and a=.22, so the window points have a≤|t|≤1. Define
```
Q_m(t) = T_m((2t²−1−a²)/(1−a²))
J_m = integral from −1 to 1 of Q_m(t)² dt
H_m(x) = (integral from −1 to 2x−1 of Q_m(t)² dt) / J_m.
```
Here T_m is the usual Chebyshev polynomial. The squared integrand makes H_m monotone on [0,1], with endpoints 0,1 and H_m(1−x)=1−H_m(x). On each window the Chebyshev argument lies in [−1,1], hence H'_m(x)≤2/J_m there. Integrating from 0 or 1 gives the same bound on window leakage, since the full endpoint-to-window segment is also in the bounded Chebyshev region. Thus Rhys's theorem applies with τ=2/J_m and degree 4m+1.

For m=16, exact rational integration gives J_16>58,772, hence τ<3.4031e−5 and inverse Lipschitz bound below 5.46 (using K=5, C<494). The degree is 65 versus 511 with the same reading count and a strictly tighter sufficient stability bound. Degree 65 is not asserted optimal. In general J_m≥a*T_m((1+a²/2)/(1−a²))² by restricting |t|≤a/2; Chebyshev growth outside [−1,1] gives degree O(a^(-1) log(1/(aτ))) for this sufficient construction as a→0. Best uniform sign approximation is classical; see [Eremenko–Yuditskii](https://arxiv.org/abs/1008.3765). This note certifies a monotone value-and-slope filter for this inverse, not best uniform approximation.

## Reproducible exact bound
The following uses x basis before integration to compute J/2. It also verifies the raw-monomial gain comparison.
```python
from fractions import Fraction as F

def add(x,y):
    return [(x[i] if i<len(x) else 0)+(y[i] if i<len(y) else 0)
            for i in range(max(len(x),len(y)))]

def mul(x,y):
    z=[F(0)]*(len(x)+len(y)-1)
    for i,b in enumerate(x):
        for j,c in enumerate(y):
            z[i+j]+=b*c
    return z

a=F(11,50)
v=[F(1),-8/(1-a*a),8/(1-a*a)]
u,b=[F(1)],v
for _ in range(15):
    u,b=b,add([2*c for c in mul(v,b)],[-c for c in u])
c=[d/(i+1) for i,d in enumerate(mul(b,b))]
J=2*sum(c)
assert J>58772 and 1/(F(1,5)-494*2/J)<F(546,100)
gain=sum(abs(z) for z in c)/sum(c)
assert 8*10**42<gain<9*10**42
```

Replayed Rhys's same 24 simulated 1,200-channel tests replacing only the filter with H_16 (using 33-point Gauss–Legendre to integrate the degree-64 density). Largest position, phase-chord, and weight errors across all cases were 4.36e−9, 1.54e−9, 2.00e−9 rounded upward. These numerical results supplement the exact certificate. Although the new ordinary-monomial synthesis has much lower worst-case gain than the degree-511 example, its exact ℓ1 coefficient norm is still about 8.17e42. Direct filtered readings (or a different acquisition basis) remain crucial; in directly acquired shifted Chebyshev moments the generic coefficient bound drops from √1023 to √131.