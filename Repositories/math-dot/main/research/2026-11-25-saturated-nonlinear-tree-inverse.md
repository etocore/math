# What the boundary can and cannot recover in a nonlinear tree

November 25, 2026. This tests the two-hidden-center case after the star–mesh obstruction. The broader result concerns all finite trees, not all graphs. All leaves are observed and every hidden vertex has degree at least three. For each oriented edge e assume F_e∈C²(R), F_e(0)=F'_e(0)=0 and F_e''>0 everywhere; currents may saturate and the law need not be odd. Let E be the minimum energy over hidden voltages. Exact boundary data mean E or its gradient on all leaf voltages.

**Result.** Within this tree class, the boundary data determine topology and the inverse current law of each edge on its entire reachable open interval. No such statement is possible outside that interval, even with all leaves observed and all boundary voltages available. A two-center tree gives exact nonlinear nonuniqueness.

## Current-coordinate certificate

For total-zero leaf currents s, orient edges and put q_e(s)=Σ_{i on one side of e}s_i, with the orientation determining which sign is taken. Tree flow with these divergences and zero interior divergence is unique. Summation by parts pairs leaf currents with voltages as Σ_e q_e Δv_e. All edge voltage drops on a tree are independent up to one overall voltage translation. Therefore by taking the supremum over all vertex voltages,
```
E*(s) = Σ_e F_e*(q_e(s)).
```
This is an extended-real identity, not a formal local dual expansion. The relative interior P of its effective domain is the set where all q_e are strictly inside their individual current ranges: 0 is interior, and each q_e is a nonconstant linear functional. Every point in P is realized by setting Δv_e=(F_e')^(-1)(q_e) and integrating on the tree. Let ℓ_e(s)=(F_e*)''(q_e(s))>0. At each s∈P the observable quadratic forms
```
d_s(i,j) = (e_i−e_j)^T Hess(E*)(s) (e_i−e_j)
         = Σ_(e on path i,j) ℓ_e(s)
```
give a positive additive tree metric, since q_e(e_i−e_j) is 0 or ±1. [Buneman's theorem](https://homepages.inf.ed.ac.uk/opb/homepagefiles/phylogeny-scans/metricproperties.pdf) at s=0 determines the reduced leaf-labeled topology. At any operating point, for an internal edge e between branch vertices u and v pick leaves a,a' in distinct other branches at u and b,b' in distinct other branches at v. Then twice ℓ_e is d(a,b)+d(a',b')−d(a,a')−d(b,b'). For a pendant edge at a, pick b,c in distinct other branches at its neighbor; twice ℓ_e=d(a,b)+d(a,c)−d(b,c).

Thus ℓ_e is recovered throughout q_e(P), an open interval containing zero, and integrates to the inverse edge law using (F_e*)'(0)=0. With correct topology and each measured d_s within ε, the internal-edge formula perturbs ℓ_e by ≤2ε (pendant ≤3ε/2), and a uniform such derivative bound gives inverse law error ≤2ε|q_e|. This is a conditioning statement for differential current probes, not for first obtaining the Hessian from noisy DC measurements. The classical resistance shape result [L. Johnson](https://sites.math.washington.edu/~reu/papers/1994/johnson/johnson.pdf) supplies linear precedent; [W. Johnson](https://arxiv.org/abs/1203.4045) treats broader topology with bijective nonlinear conductors in its central recovery class. No priority claim is made for this specialization.

## Exact hidden law and a caution about high-order witnesses

Take two hidden centers, each bearing two observed leaves, with leaf edges F(v)=log cosh(v), so |q_leaf|<1. The middle edge's possible currents lie in (−2,2). Compare bridge dual costs s²/2 and s²/2+η(max(0,|s|−2))^6, η>0. Both are everywhere defined and strictly convex, with smooth strongly monotone inverse law locally. They are identical for every bridge current in [−2,2], including the closure. They thus give identical full E* and E on all boundary data, although the bridge laws differ. This is not a topology ambiguity within the tree class. It distinguishes inaccessible response from an unresolved numerical estimate.

For a different two-center control, let every edge have quadratic unit coefficient and quartic coefficient λ_e/4 in primal voltage. The first nonlinear term after elimination is Σ_e λ_e(Δv_e^lin)^4/4 by quadratic stationarity. The four-leaf derivative at zero is (6/4096)(16λ_bridge−15Σ_leaf λ_e): linear harmonic drops on the leaf edges have coefficient products −15/8^4, bridge +16/8^4. Thus equal positive quartic coefficients produce a genuine four-way witness, but positive tuning λ_bridge=15λ_leaf/4 (equal leaf coefficients) erases that particular witness. This cancellation alone does not imply pairwise reducibility. Tested 1,517 edge recovery formulas on exact integer trees and the integer quartic coefficients. Next: test the whole quartic interaction tensor and determine what split directions remain observable when the graph has cycles.
