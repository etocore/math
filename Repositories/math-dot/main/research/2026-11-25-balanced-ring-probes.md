# Optimal-count ring probes with size-independent noise amplification

November 25, 2026. Same positive n-cycle with known cyclic order and separately observed pendants. The previous adjacent-anchor design used the minimal 2n scalar pair distances but had worst-case inverse amplification Θ(n). Here is a different 2n-distance design. For resistances in any fixed compact positive interval [m,M], its max-norm error is O_(m,M)(η) when every measured resistance distance has error at most η≤η0(m,M); constants are independent of n≥5. It also recovers every strictly positive ring exactly, even outside that compact set.

## Geometry and explicit inverse

Put anchors at 0,k, k=ceil(n/2). Let A,B be the two total arc resistances, R=A+B, c=AB/R, T_A=A²/R, T_B=B²/R. For interior i on arc A let x_i be the fraction of A from 0 to i. For interior j on B let y_j be the fraction of B from k to j. Measure d_0k and all pairs from either anchor to each other label (2n−3). Set i=max(1,floor(k/3)), l=ceil(2k/3), j=k+floor((n−k)/2). Measure exactly three more pairs (i,j),(l,j),(i,l). In particular i<l are inside A and j is inside B.

Write X_s=d_0s−d_ks. Cancelling pendant resistances and using f(v)=v−v²/R gives X_s=p_0−p_k+c(2x_s−1) on A, and X_t=p_0−p_k+c(1−2y_t) on B. The opposite-arc quartet identity from the preceding note gives
```
P_s=(d_0k+d_sj−d_0j−d_ks)/2 = c x_s y_j,   s=i,l.
W=(d_0l+d_ik−d_0k−d_il)/2 = T_A x_i(1−x_l).
```
Let Δ=(X_l−X_i)/2 and K=(X_i−X_j)/2. Then recover
```
y_j=(P_l−P_i)/Δ,     α_i=P_i/y_j,        c=(α_i−K)/(1−y_j),
α_s=c x_s=α_i+(X_s−X_i)/2 on A,
β_t=c y_t=c y_j+(X_j−X_t)/2 on B,
T_A=W/[(α_i/c)(1−α_l/c)],                 T_B=c²/T_A.
```
All divisions are well defined for the exact data. Set prefixes at the start/end of each arc to 0,c. Edge resistances are successive differences in α times 1+T_A/c on A and successive differences in β times 1+T_B/c on B. The anchor pendant sum is d_0k−c, and their difference is X_i−2α_i+c. Recover every other pendant by subtracting its near arc's anchor pendant and the geometric term; on A the latter is α_s+T_A x_s(1−x_s), on B it is β_t+T_B y_t(1−y_t). The inverse uses rational operations only. The prior dimensional argument proves its scalar count optimal.

## Uniform error control and a necessary measurement type

The numbers of edges in each selected subarc from 0 to i, i to l, l to k, k to j, and j to 0 are bounded below by a positive constant times n for all n≥5. Thus with individual weights in [m,M], c,T_A,T_B,Δ and W are Θ_(m,M)(n), and x_i, x_l−x_i, 1−x_l, y_j, 1−y_j are bounded below by constants. Each X,P,W,Δ,K has O(η) error, obtained with a fixed number of pair differences. The formulas therefore give error O(η/n) in y_j and all other fractions, and O(η) in c,T_A,T_B,α_s,β_t. The ratios T_A/c,T_B/c have O(η/n) error, whereas each single prefix increment is bounded by M. Thus every ring edge has O(η) error. The geometric terms for pendant recovery use products of an O(n) quantity and fractions with O(η/n) error, again giving O(η). This proves uniform max-norm conditioning for small enough η; it does not require summing n noisy edge estimates to evaluate any long arc.

**Control:** taking only cross-arc extras cannot recover A/B, even if *all* cross-arc pairs are measured. Keep c and all fractions fixed and vary T_A>0 with T_B=c²/T_A. The two anchor pendants stay fixed; compensate each other pendant by the negative change of its geometric term to its arc's start anchor. Both anchor readings of that pendant are unchanged because X depends only on c and its fraction. Every cross reading is then unchanged by the P identity. Small variations preserve positive pendants. One within-arc reading supplies exactly the missing scale. This is an exact nonuniqueness control, not a numerical rank estimate.

Checked 256 unequal rational rings (n=5,…,36) exactly, and 80 bounded-error rational simulations through n=1,000. Related prior: [Forcey–Scalzo Thm. 3.2](https://pmc.ncbi.nlm.nih.gov/articles/PMC7593533/) for full metric split products, and [Borcea et al.](https://www.math.uh.edu/~mamonov/circular.pdf) for partial boundary measurement design in broader EIT models. No claim of priority for the measurement pattern, and no hardware noise or unknown-order conclusion.
