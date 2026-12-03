# A single optimized filtered moment can replace every measurement in its span

Use the separated-window [probability-measure model](2026-11-25-window-moment-noise-redundancy.md) with K=±[t,1], output positive-window mass, and half-diameter minimax error. Let V be any finite-dimensional subspace of continuous odd test functions. Assume one can directly query any q∈V satisfying ||q||∞≤1, with the same deterministic absolute error budget η per query. These are direct queries, not combinations reconstructed from noisy raw measurements. The following is exact for this model:

* No number of distinct preselected queries in V improves the optimal worst-case accuracy of one well-chosen query.
* Under at most r erasures and s silent arbitrary errors, 2s+r+1 repeats of that same query attain the all-clean optimum, and with 2s+r or fewer queries the worst-case ambiguity is one.

The dual from the preceding note for a fixed list q_i is the infimum over λ of ||1−p||∞+η Σ|λ_i|, with p=Σ λ_i q_i on the positive window. By the norm bound, this is at least inf over p∈V of ||1−p||∞+η||p||∞. A minimizing nonzero p can itself be measured after dividing by its norm; using that direct measurement in the dual gives the reverse inequality. A zero minimizer means no observation improves the worst case. A minimizer exists by finite dimension and coercivity of the uniform error. Erasures and silent errors cost r+2s labels by indistinguishability; with enough repeats at least one usable common copy always remains. Equivalently a median of the surviving repeated reports is within budget. If all labels can be removed from pairwise comparison, measures concentrated in opposite windows can share adversarial data, giving ambiguity one.

## Exact optimum over cubic direct filters
An odd filter q having a zero on [t,1] leaves full ambiguity even when noiseless (use opposite point masses at that zero and its reflection). Otherwise flip its sign if needed, normalize ||q||∞=1, and put m=min q on [t,1]>0. The one-reading ambiguity is
```
min(1,(1−m+2η)/(1+m)).
```
The scaled filter 2q/(1+m) gives the upper bound. For η<m, an extremal signed measure on a minimizer and maximizer of q, with positive and negative masses (1+η)/(1+m) and (m−η)/(1+m), gives equality; if η≥m, concentrate all mass at a minimizer. A constant q on the positive window is a degenerate m=1 case with ambiguity min(1,η), obtained by measuring its multiple of the target directly.

Thus the optimal shape maximizes m, and does not depend on η. For the span of x,x³ it is q(x)=[(1+t+t²)x−x³]/(2s³), with s=sqrt((1+t+t²)/3). Its range on the positive interval is [m,1] with m=(t+t²)/(2s³). To see optimality, if another bounded cubic has larger m, its difference from q is positive at t and 1 and nonpositive at s. A nonzero difference is x times an affine function of x², which cannot have that pattern. At t=1/2 and η=0 the exact ambiguity is approximately 0.086. In contrast, at the previous δ=1/3 blind spot, adding a perfect *raw cubic* to the noisy raw linear moment leaves ambiguity 7/9. These are deliberately different access models: the contrast identifies what direct filtered access buys, not a way to obtain an exact reading from the same noisy raw moments.

## Checks and prior art
Rational parameterization of s²=(1+t+t²)/3 makes five exact extrema cases and 25 exact ambiguity witnesses. Existing scalar optimal recovery theory includes [Donoho](https://web.stanford.edu/dept/statistics/cgi-bin/donoho/wp-content/uploads/2018/08/SEOR.pdf) and [Foucart–Liao](https://doi.org/10.1016/J.JCO.2020.101503); [Musco et al.](https://proceedings.mlr.press/v291/musco25a.html) study preselected noisy Chebyshev moments. This scalar result is a direct dual consequence. It does not extend by this argument to recovering an entire distribution simultaneously, random errors, gain-dependent noise, unstable filter synthesis, or paid acquisition per coefficient.

```python
from fractions import Fraction as F
tested=0
for l in (F(9,20),F(5,11),F(7,15),F(12,25),F(25,51)):
    h=(3-6*l)/(3*l*l-1)
    t,s=1+h,1+l*h
    assert 0<t<s<1 and 3*s*s==1+t+t*t
    u=lambda x:(1+t+t*t)*x-x**3
    cap=2*s**3
    m=u(t)/cap
    assert u(1)==u(t) and u(s)==cap and 0<m<1
    for e in (F(0),m/7,m/2,m,1):
        d=min(F(1),(1-m+2*e)/(1+m))
        p,q=(d+1)/2,(1-d)/2
        assert p+q==1 and p-q==d and abs(p*m-q)<=e
        assert d==min(F(1),(1-m)/(1+m)+2*e/(1+m))
        tested+=1
print(tested)
```
