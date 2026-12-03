# Minimal stable inversion of linked two-pole moment channels
2026-11-25. An exact model transfer from [linked electrical loops](2026-11-25-loop-chain-stable-minimal-probes.md) to sparse spectral moments. The local Prony algebra is classical. The result here concerns measurement count and noise propagation **across** a chain; no literature-priority claim or application to actual EFT data.

## Design and exact inverse
Channel j=1,...,L has measure a_j δ_(x_(j-1)) + b_j δ_(x_j), with positive, independently varying weights. Nodes are in [0,1] and the labels alternate between two known disjoint windows; adjacent nodes are separated by at least γ>0. Nonadjacent nodes need not be separated. Read the first four monomial moments of channel 1 and the first three of each subsequent channel. This is 3L+1 real readings, exactly the L+1 node coordinates plus 2L weights. No smaller fixed continuous design can be injective on an open parameter box by invariance of domain. This is exact in the stated model, not in the class of all positive measures.

At the root let D=m0*m2−m1²=ab(y−x)². The roots of z²−sz+p are the two nodes, where s=(m0*m3−m1*m2)/D and p=(m1*m3−m2²)/D; assign them by window. At each child, with incoming x known, the difference moments m_(k+1)−x*m_k annihilate its incoming atom, so the new node is F(x) for
```
F(t) = (m2−t*m1)/(m1−t*m0),
b = (m1−x*m0)/(y−x),   a = m0−b.
```
Root and weights are uniformly locally stable under fixed positive weight bounds and γ, by these formulas and the separated-root formula. Project noisy nodes onto [0,1] (or their labeled windows); this cannot increase error.

## When noise is forgotten, and when it accumulates
Write Δ=y−x and e=t−x. For noisy moments m_k+n_k with |n_k|≤ε, the exact signed identity is
```
F_noisy(t)−y = (aΔe + n2−(t+y)n1+ty*n0)
             / (bΔ−(a+b)e+n1−t*n0).
```
In particular the exact local interface gain is a/b, independent of separation (though local measurement noise is not). Suppose a/b≤ρ<1 in all child channels, weights lie in [w,W], and h=γ(1−ρ)/(4(1+ρ)). For |e|≤h, t∈[0,1], and 2ε≤wγ(1−ρ)/4, the denominator magnitude is at least b|Δ|(1+ρ)/2. Hence |e_next|≤q|e|+Kε, q=2ρ/(1+ρ)<1 and K=8/(wγ). With root error ≤Cε, choose ε small enough that max(C,K/(1−q))ε≤h. Inductively all node errors are O(ε), independent of L. Since h≤γ/4, estimated adjacent nodes remain at least γ/2 apart, so recovered weights are also uniformly O(ε). The positive gap and weight bounds are essential for the stated noise budget.

Conversely use alternating interior nodes 1/5,4/5 and child weights (2,1), with parameter bounds and windows admitting a neighborhood. Perturb the first channel's outgoing node by δ, then apply each child's *unchanged* moment chart to the perturbed incoming node and adjust its weights using the two linear equations above. Every downstream observation stays exactly fixed, including m2 by the defining equation for F, and all constraints persist for sufficiently small δ at each fixed L. The last-node derivative is 2^(L−1), while first-channel readings change O(δ) with an L-independent constant. Therefore the local inverse of this particular fixed left-seeded design necessarily has exponential max-norm condition number, even for joint rather than recursive reconstruction. This is not a lower bound on other designs (e.g. measuring the opposite end).

## Checks, overlap and scope
792 rational parameter cases (both input perturbation signs) verified annihilation, determinant and exact inherited-noise numerator by integer cross multiplication. 40,000 simulated noisy child solves, 20 chains × 2,000, respected the recurrence bound. One 16-link expanding control gave gain about 65,529 at seed error 10^-9, versus derivative 65,536. These are checks, not the stability proof.

Classical comparisons: [operator Prony](https://link.springer.com/article/10.1007/s10092-021-00431-8) reconstructs unknown nodes by an annihilating polynomial; [Golub and Meurant Appendix A.4](https://digital.lib.washington.edu/bitstreams/a6062fb8-99de-4b8a-bce7-bc6100579e52/download) treats preassigned nodes; [near-colliding Prony geometry](https://arxiv.org/abs/1701.04058) studies separation-based amplification. Shared-all-pole multichannel methods are also prior. Here each pair shares only one node with the next, and the moving anchor is estimated, not prescribed exactly.

The existing phase-linked inverse-source result instead bounds support of arbitrary finite positive competitors from normal and anomalous moments. The present normal-moment result assumes exactly two atoms per channel and known overlap, and cannot replace that guarantee. Both electrical and moment examples amortize one reading and pass one measured coordinate; their interface gains come from different physical algebra. Next: test general overlap patterns and whether phase observations can stabilize hostile weight ratios without increasing the real reading count.