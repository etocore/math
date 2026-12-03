# Exactly 2n pair readings suffice for a positive ring with known order

November 25, 2026. A known cyclic order of n≥5 hidden ring vertices, each with one separately observed pendant leaf, gives 2n positive unknown resistances. The following fixed design uses exactly 2n raw effective-resistance scalars and recovers them globally. This count refers to pair readings, not physical current injections that may return several scalars at once.

## Two-anchor design and rational inversion

Number vertices 0,…,n−1; edge i goes from i to i+1 cyclically. Measure all pairs incident to either anchor 0 or 1, giving 2n−3 samples, and the three extra pairs (2,3), (n−2,n−1), (2,n−1). They are distinct for every n≥5. Normalize u_i=r_i/sqrt(R), R=Σr_i. Use the previous note's quartet identity to form
```
X_i = d_(0,i)−d_(1,i)
A_i = (X_i−X_(i+1))/2 = u_0 u_i,             i=2,…,n−2
G_ij = (d_(0,i)+d_(1,j)−d_(0,1)−d_(i,j))/2
     = (Σ_(k=1..i−1) u_k)(Σ_(k=j..n−1) u_k).
```
The measured extra pairs provide B=G_(2,n−1)=u_1 u_(n−1). Set
```
N_L=G_(2,3)−B,              S_L=Σ_(i=3..n−2) A_i,
N_R=G_(n−2,n−1)−B,          S_R=Σ_(i=2..n−3) A_i.
```
These are strictly positive; N_L/S_L=u_1/u_0 and N_R/S_R=u_(n−1)/u_0. Then u_0²=B/[(N_L/S_L)(N_R/S_R)], yielding all ratios w_i=u_i/u_0 by division. Recover r_i=u_0² w_iΣw_j, with no square roots needed in a rational implementation. Subtract the reconstructed cycle effective distance from observed pairs. The three residuals on (0,1),(0,2),(1,2) recover p_0 as half the sum of the first two minus the third, and all remaining pendants from their pairs with 0.

This is globally minimal among fixed continuous scalar maps of all independent positive resistances. A continuous injection from the open 2n-dimensional parameter orthant into fewer coordinates would, by adding zero coordinates, violate invariance of domain. This does not claim minimality among adaptive noncontinuous schemes, nor identify an unknown cyclic order from these 2n specified pairs.

## The cost of this measurement pattern

Suppose each raw distance is perturbed by at most η and g_* is the minimum of the true A_i, B, N_L,N_R,S_L,S_R. Each derived scalar above changes by at most 2η: for the N differences cancel two incidences, and the S sums telescope in the X's. If η≤g_*/4, their log errors are ≤τ=4η/g_*. Since log u_0 and the two anchor-endpoint log u's are signed half-sums of log B and the log ratios, their errors are ≤5τ/2. The middle u's have log error ≤7τ/2. The sum Σu_i has log error bounded by the maximum coordinate log error, so every log r_i has error ≤7τ=28η/g_*. In particular g_*≥(min r_i)^2/R. This estimate covers ring resistances, not the subtraction used to recover small pendant resistances.

At unit resistances g_*=1/n, and the linear order in n cannot be improved for this design. For n≥7 start with all cycle and pendant weights 1; change r_3 to 1+δ and r_4 to 1−δ, and adjust p_4 to cancel the change in d_(0,4). For |δ|≤1/4 it remains positive. All measured pairs are unchanged except d_(1,4), which changes by exactly 2δ/n. Reason: only anchor arcs to 4 change, the three extra pairs avoid vertex 4 and either traverse both modified edges or neither, and f(s−1+δ)−f(s−1)−f(s+δ)+f(s)=2δ/n for f(s)=s−s²/n. Thus the inverse max-norm conditioning near the unit model is Θ(n) for the cycle weights and this data pattern. It does not rule out a better-conditioned different minimal design.

Exact arithmetic tests: 208 unequal rational networks, n=5,…,30 and 24 exact perturbation controls. Prior [Forcey–Scalzo, Thm. 3.2](https://pmc.ncbi.nlm.nih.gov/articles/PMC7593533/) gives cycle split products from complete distance matrices, [Dress–Huber–Steel](https://arxiv.org/abs/1102.0309) studies minimal partial distances for tree metrics; neither is cited as establishing this particular fixed ring design. Related [NANUQ+](https://link.springer.com/article/10.1186/s13015-025-00274-w) studies level-1 phylogenetic reconstruction in a different statistical model. No priority claim. Next: separate the cost of an adjacent-anchor design from a true minimum-reading conditioning barrier.
