# The four-frequency probe at finite separation: exact optimality and a blind spot

November 25, 2026. This tests the previous note's local design on an exact centered two-versus-two Fourier chord rather than its leading Taylor term. Set x=ω/Ω, t=hΩ/2, and r=E[x²]∈(0,1). The difference of the two centered positive equal-total-mass pairs (weights 1,3 versus 3,1 on alternating points of spacing h) is, up to sign, 2i sin³(tx). Consider an unknown additive linear phase channel proportional to ix. The normalized profiled information is
```
J_t(ν) = min_λ Eν [(sin³(tx)/t³−λx)^2] ,  −1≤x≤1.
```
At t=0 use the continuous extension x³. To recover the raw squared signal multiply by 4t⁶. This is a calibrated, centered linear nuisance channel, not the tangent space of all nonlinear two-source configurations. Known-center polynomials of even degree are orthogonal to the chord under the symmetric designs used here.

See [classical T-optimality](https://arxiv.org/html/1512.07441), Theorem 2.1. This is an application to a specified nuisance and fixed RMS, not a priority claim.

## A finite-separation exact design theorem

For 0≤t≤1/4 an optimal law still uses exactly two absolute frequencies. Let g(z)=sin³(t√z)/(t³√z), extended at zero, with g(z)=z at t=0. The two support values for z=x² are 1 and the unique maximizer a∈(0,r) of
```
D_t(a) = (1−r)/r · a(r−a) · [(g(1)−g(a))/(1−a)]².
```
There is mass (r−a)/(1−a) at 1; split each of the resulting two absolute frequency masses equally across signs. Among symmetric laws this attaining design is unique. As t→0 with r fixed,
```
a = r/2 − (r²/8)t² + O(t⁴),
max J_t = [r(1−r)/4] [1−(1+r/2)t²+O(t⁴)].
```

**Proof.** The objective in z is min_λ E[F_λ(z)] where F_λ(z)=z(g(z)−λ)². For the law on {a,1} with prescribed mean r the minimizing λ is its z-size-biased mean of g, and the two-point variance gives D_t(a). The objective is positive at some interior a because g(1)>g(0), and vanishes at both a=0 and a=r. Choose an interior maximizer. Differentiating with λ fixed at its minimizing value (the λ derivative vanishes) yields
```
F'_λ(a) = [F_λ(1)−F_λ(a)]/(1−a).
```
The single affine function through these two values therefore interpolates F_λ at a with multiplicity two and at 1. If F'''_λ>0 on [0,1], Hermite's remainder is F'''_λ(ζ)(z−a)²(z−1)/6, so this line is a strict upper bound except at the two nodes. Its expectation is fixed by r. This proves global optimality and the uniqueness of the law of z, since any optimizer must saturate that bound.

Here is an explicit derivative certificate. For 0≤t≤1/4, 0≤g≤1 and thus the chosen λ lies in [0,1]. Write g=z+δ, where δ=Σ_{n≥1}d_n z^(n+1), and
```
|d_n| = t^(2n) (3^(2n+3)−3)/(4(2n+3)!)
      ≤ (1/32) (1/64)^(n−1).
```
The first coefficient has magnitude t²/2; successive factorial-coefficient ratios without t² are at most 1/4 for n≥1 since (9+24/(3^(2n+3)−3))/[(2n+4)(2n+5)]≤1/4. The third derivative of z(z−λ)² equals 6. The perturbation is 2z(z−λ)δ+zδ². In the first sum the n=1 monomial derivative magnitudes are 24 and 6, and each subsequent magnitude grows by at most a factor 4; thus its third derivative has magnitude at most (2·30/32)/(1−4/64)=2. For the second sum the base derivative magnitude is 60, each step in either index grows by at most 4, and the bound is (60/32²)/(1−4/64)²=1/15. Hence F'''_λ≥59/15 on the whole interval. Finally g(z)=z−t²z²/2+O(t⁴), so the squared divided difference equals 1−(1+a)t²+O(t⁴), also in derivatives. The nondegenerate maximum of a(r−a) at r/2 and the implicit-function theorem give the stated drift and value.

For r=1/3 the *original*, unadjusted four frequencies still strictly beat the uniform scan throughout 0≤t≤1/4 in this normalized model. The distance to span{x} is 1-Lipschitz in L² and |sin³(tx)/t³−x³|≤(t²/2)|x|⁵ because 0≤sinc(tx)≤1 and 1−sinc(tx)≤(tx)²/6. Compare the cubic-limit norms 1/√18 and √(4/175): their gap is greater than 7/30−4/25 > 1/16, while the two distance errors sum to at most t²≤1/16. The t=0 comparison is on the normalized limit; raw signal at h=0 is zero.

## Exact failure away from the small-separation regime

Freeze the cubic-optimal inner radius s=√(r/2). The four-frequency design is exactly blind after nuisance projection at the unique t_*∈(0,π) satisfying
```
sin(t_*)/sin(s t_*) = s^(−1/3).
```
The ratio decreases strictly from 1/s to 0: its log derivative is cot t−s cot(st), negative because y cot y is strictly decreasing on (0,π). The equation is precisely the equality of the signal divided by x at x=1 and x=s, making the four measured values indistinguishable from a linear nuisance. Under uniform sampling the profiled information stays positive at every positive t: the analytic signal has a nonzero cubic Taylor term and cannot equal λx on any interval. At r=1/3, floating-point calculations give t_*≈1.90338913 (hΩ≈3.80677827). At t=1/4 the unadjusted gain is ≈2.42195 in squared signal, and the adapted a≈0.16578239 yields ≈2.42202. These numerical values are illustrative; the positive gain interval and exact blind spot are proved independently.

Mixing in any positive fraction of uniform sampling (r=1/3) preserves RMS and removes exact blind spots by concavity. Next: optimize the worst-case signal over a finite separation range.

