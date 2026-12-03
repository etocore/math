# Quadratic, phase-agnostic spectral inversion at minimum reading count
2026-11-25. Companion to [Rhys's wide-window filter](2026-11-25-filtered-window-inversion-audit.md): narrow windows are still needed here, but arbitrary phases are allowed, including coherence and exact opposition. All ordinary-edge filters have degree two, rather than hundreds. A tree root may use the degree-three Hermite chart from [the chain note](2026-11-25-self-calibrating-spectral-chain.md), whose root proof does not use phase separation.

## Four real edge readouts
For i→j let x,p be the incoming pole and unit phase, y,q the outgoing ones, a,b the independent edge weights. Assume known pole windows of radius ≤r contained in [η,1] for η>0, centers separated on each edge by at least Δ>0, and weights in [w,W] with w>0. Let κ be the incoming center and g(z)=(z−κ)². Directly read
```
S = a+b
M = a*g(x)+b*g(y)
Z = a*p*g(x)/√x + b*q*g(y)/√y     (complex)
```
Given estimates (t,p_hat,a_hat), subtract the incoming contribution in both channels:
```
U = M−a_hat*g(t)
V = Z−a_hat*p_hat*g(t)/√t
y_new = (U/|V|)^2,                 q_new = V/|V|,
b_new = U/g(y_new),                a_new = S−b_new.
```
For noisy computation project y_new to its labeled interval before using it in the denominator, and a_new to [w,W]. These formulas return the exact model at its true incoming state and weight.

## Uniform contraction and secant proof
On the compact input box (t in its window, unit p_hat and a_hat∈[w,W]), the two subtracted quantities are O(r²), and their joint Lipschitz constant in max distance on (t,p_hat,a_hat) is O(r). This uses |g'(t)|≤2r and bounded derivative of t^(-1/2). For readings from any admissible underlying model plus small uniform noise, U and |V| stay bounded away from zero **throughout that input box**: the true outgoing contributions have length at least w(Δ−r)² and the difference of incoming corrections is at most Cr². g on the outgoing interval is likewise bounded below. The output formulas, including interval projections and phase normalization, are jointly Lipschitz with uniform constant on these ranges. Their dependence on the previous state/weight consequently has constant Cr<1/2 for sufficiently small r. No assumption about the directions of p or q enters this estimate. At x=κ, the inherited correction begins quadratically in the pole error, and the old phase and old weight contribute nothing if t=κ.

Use the same graph selections as [the seedless graph note](2026-11-25-seedless-spectral-graphs.md). Include one state per vertex and one old incoming weight per selected ordinary edge in the simultaneous max-norm update. In a tree fix the two root states from its six readings. In a cyclic component all states update from some incoming edge, no root. The product box is complete, so the iteration is globally contractive for data sufficiently close to valid readings, starting at window centers with arbitrary phases and bounded weights. Compare two valid models as two fixed points for slightly different data: the state-plus-weight difference is at most half itself plus O(data difference). Exact injectivity and size-independent global inverse stability follow. Reconstruct unused edge weights from B0,B1 and the known endpoints, a real linear system whose determinant has magnitude at least Δ−2r. The design count remains 2|V|+2|E|, sharp by dimension when the parameter box has interior.

## Tradeoffs and numerical checks
Synthesizing g from monomial moments costs at most nine real raw readings per ordinary edge (B0,B1,B2 plus complex A0,A1,A2), rather than four directly filtered readings. Each synthesized B[g] or C[g] has worst-case component noise gain at most (1+|κ|)²≤4. This is an upper bound, not a raw-count optimum. The scheme does not cover arbitrary wide windows, where Rhys's high-degree design remains the result. As a null test, replacing g by z−κ on a higher outgoing window gives a centered pole-error derivative 2y(a/b)(√(y/x)cos(arg(q/p))−1)/(y−κ) with other inputs exact; at x=.25,y=.81,a/b=8 and coherent phases the magnitude exceeds 18. This is a counterexample to automatic contraction in that linear replacement, not all degree-one measurements.

75 noisy rings covering 24,360 vertices, up to length 1,000, with identical, swapped-antipodal, and random phases (8,120 vertices each). Scalar input noise ≤1e−9, radii .0005 and weight ratios >6. Max observed position, phase-chord and incoming-weight errors were 9.58e−9, 3.45e−9 and 3.04e−8. [Generalized Prony](https://arxiv.org/abs/1901.08778) and classical vanishing kernels precede the local algebra; no mathematical priority or experimental feasibility claim.