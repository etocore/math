# The graph behind the four-port ring's two blind directions

November 25, 2026. The model is one positive cycle with n≥4 hidden vertices, each bearing one separately observed leaf, and no other edges. Within this specified graph family, the linear boundary response determines the cyclic order. It leaves an exact two-dimensional resistance ambiguity at n=4, and recovers all edge resistances uniquely for n≥5. The same argument gives a quantitative inversion and extends to nonlinear edge laws by differential measurements.

## The ring-product graph

Let r_i>0 be consecutive cycle resistances, R=Σ r_i, and p_i>0 the pendant resistances. The observable leaf-pair effective resistance is
```
d_ij=p_i+p_j+f(s_ij),    f(s)=s−s²/R,
```
where s_ij is either oriented arc resistance between the two adjacent-to-leaf cycle vertices. For four distinct cyclically ordered labels a,b,c,d, subtracting the pair sums gives
```
[d_ac+d_bd−d_ad−d_bc]/2 = s_ab s_cd/R,
[d_ac+d_bd−d_ab−d_cd]/2 = s_bc s_da/R.
```
The p's cancel and the product comes directly from f. The unique largest of the three pair sums identifies the crossing pair of pairs. Two leaves are adjacent around the cycle iff their pair is never a crossing pair with another pair (nonadjacent labels have a third and fourth label on the two open arcs). This reconstructs the cycle up to orientation.

In particular we measure r_i r_j/R for every pair of disjoint ring edges. Put u_i=r_i/sqrt(R). The product graph is the complement of C_n on the edges, and its observations are u_i u_j on its links. Logarithms give an unsigned incidence system with rows e_i+e_j, whose nullity is the number of its bipartite connected components: alternate signs along paths, and an odd closed path forces zero. The complement of C_4 consists of two isolated links; C_5's complement is an odd pentagon, and n≥6 gives a connected complement in which i,i+2,i+4 form a triangle. Once u is known, r_i=u_iΣu_j; subtracting known f leaves p_i+p_j, invertible by three labels.

At n=4 the two independent quartet constraints, equivalently the two observed products, describe the whole non-additive part of the six distances. Indeed the injective four-dimensional map p↦(p_i+p_j) lies in their two-dimensional-constraint kernel, so is the kernel. The exact fiber is therefore the positive part of independent reciprocal rescalings (u_0,u_2)↦(t u_0,u_2/t) and (u_1,u_3)↦(v u_1,u_3/v), with unique pendant compensation. For example r=(1,1,1,1), p=(3,3,3,3) gives exactly the same response as r=(9/4,9/8,9/16,9/8), p=(11/4,11/4,25/8,25/8). Equal pair resistance matrices give equal response: double centering recovers the inverse response on mean-zero inputs.

## Measured conditioning and nonlinear transfer

The unsigned incidence Gram of the product observations is (n−4)I+J−A(C_n). Its constant-mode eigenvalue is 2(n−3) and on the other Fourier modes k it is n−4−2cos(2π k/n). At n=4 exactly modes k=1,3 are blind. For n≥5, in the log-product measurement norm the least singular value is sqrt(n−4−2cos(2π/n)). Alternatively, each u_i is a square root of a ratio of three products around a triangle, or five alternating products around the pentagon. Thus uniform log-product error ≤η gives uniform log-r error ≤3η for n≥6 and ≤5η for n=5. This does not bound errors of obtaining those log-products from a noisy nearly collapsed ring: each product is a difference of measured d's. In exact replay, checked 966 independent-product recoveries, 69,762 crossing inequalities, and the rational n=4 example.

For nonlinear edge costs F_e∈C² with F'_e(0)=0 and F_e''>0, the derivative of the full boundary map at each voltage input is the linear response of this same graph with incremental conductance F_e'' evaluated at its realized edge drop. For n≥5 invert at each operating point, solve the associated incremental harmonic equations to obtain derivatives of the hidden voltages, and integrate from the all-zero state. This recovers F_e'' on its reachable drop interval and then its current law by the zero anchor. If all conductors are bijective, each range is all R: prescribe any hidden voltages and choose leaf voltages through inverse pendant laws to balance the ring currents; for any pendant, vary one incident ring drop while keeping the other zero to get arbitrary current. The argument does not identify an arbitrary unknown graph or beyond reachable drops under saturation.

**Prior and overlap.** [Forcey–Scalzo, Theorems 3.1–3.2](https://pmc.ncbi.nlm.nih.gov/articles/PMC7593533/) already gives Kalmanson resistance and per-cycle split weights as edge products divided by the total; [Curtis–Ingerman–Morrow](https://sites.math.washington.edu/~reu/jim_announcement/papers/cim.pdf) classifies linear circular-planar recoverability. The contribution here is the explicit product-graph diagnosis, full four-ring gauge, conditioning statement and differential reconstruction for this model. No claim of priority. Next test which probe subsets suffice and how this graph certificate extends to multiple cycles without conflating missing measurements with a true response gauge.
