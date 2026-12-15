# Displacement of two integers after restriction

The [large discrepancy before restriction](Sector.md) disappears when each input is joined with the source's lower endpoint $O$. Here we work **inside** the interval $[O,M]$. For tests with the same support, the three-way discrepancy can be estimated by one two-way intersection. For one integer per label, [affine symmetry](#why-only-the-depth-of-a-difference-matters) reduces the possible intersections to at most one per valuation depth, with all other parameters fixed.

These are deductions from the residue model in [CommonFrame.md](CommonFrame.md). The exact sizes of the intersections for distinct residues remain open in this project. References are to `Arithmetic/project-11/src/P/` in the [source archive](https://math.mit.edu/~drew/alpoge-anon-claude/source/index.html).

[The three-input continuation](MidpointFrame.md) proves that every finite meet/join word at one common threshold has permutation-invariant rank when the three pair distances agree. It compares this information with an extra observation before restriction.

## Which tests survive

Write $H,N,\Delta$ for `P.A`, `P.N`, `P.Δ` with $N>0$ and $\Delta=\varepsilon N>0$. Use the source's $M$ and $O$ (`M38138:62–75`, `M04007:141–174`). In the original Gaussian frame the part of $M$ outside $O$ is

$$
K=\{H\le X_i+Y_i<H+\Delta,\ Y_i\ge0\ \text{for every block }i,\quad \sum_iY_i<N\}.
$$

Write $\rho(F)=(d(F)-d(O))/(d(M)-d(O))$ on this interval. The denominator is the positive Gaussian measure of $K$ because the number of blocks is finite and the inequalities admit an interior point. In the original cell map $\rho$ is conditional probability on $K$.

Fix a nonempty set $T$ of $k$ blocks, the same for all the tests below. For source `.t` atoms use all blocks over the selected coordinates. Let $U_z(\theta)$ denote the first-slot step with shear vector $z$, weights $1_T$ and threshold $kH-\theta N$, intersected with $M$ and then joined with $O$. Write $B(\theta)$ for the analogous second-slot test with threshold $\theta N$ and weights $1_T$. These are the forms in `M04007:176–195`. For arbitrary block subsets we are testing the ambient model.

On $K$ in the zero frame put

$$
y=\sum_{i\in T}Y_i/N,\qquad
s=\sum_{i\in T}(X_i+Y_i-H)/N .
$$

Then $0\le y<1$, $0\le s<k\varepsilon$, and $U_0(\theta)$ tests $y\le\theta+s$, while $B(\theta)$ tests $y\ge\theta$. The rank-preserving map of `M89801:46–63` sends $U_0$ to $U_z$ and fixes $M,O,B$ by `M31764:72–74`. Thus for every shear

$$
\begin{aligned}
U_z(\theta)&=M &&\text{if }\theta\ge1,\\
U_z(\theta)&=O &&\text{if }\theta\le-k\varepsilon,\\
U_z(\theta)\vee B(\theta)&=M,\qquad
U_z(\theta-k\varepsilon)\wedge B(\theta)=O .
\end{aligned}
$$

Only one shear and the fixed test are used at a time. This does not put $U_a,U_b,B$ in one cell map.

## A two-way intersection controls the three-way discrepancy

Fix $\theta$ and write $A=U_a(\theta)$, $C=U_b(\theta)$, $B=B(\theta)$. The two sheared inputs have equal rank. Their normalized rank distance is

$$
D(A,C)=\rho(A)+\rho(C)-2\rho(A\wedge C).
$$

For any third input $C'$ in the interval let $G(C')$ be the difference between the ranks of $(A\vee B)\wedge C'$ and $(A\wedge C')\vee(B\wedge C')$, using $\rho$. Since $A\vee B=M$, modularity gives exactly

$$
G(C')=\rho(C')-\rho(A\wedge C')-\rho(B\wedge C')
       +\rho(A\wedge B\wedge C').
$$

**With a shift** take $C'=U_b(\theta-k\varepsilon)$. Its meet with $B$ is $O$, so

$$
\boxed{G(C')=\rho(C')-\rho(A\wedge C').}
$$

A strict rank loss in this one intersection is sufficient and necessary for a positive discrepancy. This is a test with two prescribed thresholds.

**At equal thresholds** the triple term is between zero and $\rho(B\wedge C)$. Consequently

$$
0\le \tfrac12 D(A,C)-G(C)\le e(\theta)
=\Pr(\theta\le y\le\theta+s\mid K).
$$

This error uses a single known frame and is independent of the residue pair. Its integral over $0\le\theta\le1$ is at most $k\varepsilon$. For a fixed sample the admissible values of $\theta$ lie in $[y-s,y]$, of length $s<k\varepsilon$. Integrate the indicator in either order. This is an average bound and does not control a particular threshold by itself. For example, a uniform random threshold has error exceeding $\eta>0$ with probability at most $k\varepsilon/\eta$.

The sandwich bounds and shifted identity are checked under abstract rank hypotheses by `Rank.cover_bounds` and `Rank.cover_exact` in [MixedRank.lean](MixedRank.lean). Passing from $d$ to $\rho$ cancels the same lower endpoint in each difference. The integration is a written argument.

## Why only the depth of a difference matters

We need an extra symmetry. The source's stated shear map by itself tracks the zero frame. We show that a single change of frame acts on an entire list by the same invertible affine change of labels.

### Unit scaling of one slot

Fix $R_n=\mathbb Z/p^n\mathbb Z$ with $n\ge1$, a uniform local $R_n$-valued slot $X$, a unit $v$ and a level $h<n$. Denote its single-slot filtration at unit weight by $F(X)$. We claim

$$
F(vX)=F(X).
$$

The concrete `w216828` fields in `M46990:37–49` give the following proof. We use a limit to avoid assuming cancellation for the filtration addition operation.

1. Adjoin $m$ fresh uniform local slots $Y_1,\ldots,Y_m$ independent of one another and of $X$. The ambient product has infinitely many coordinates of size $p^n$ indexed by $(p^n-2,j)$, and $X$ depends on only finitely many coordinates (`M64137:21–27`, `M27058:14–29`). Choose unused coordinates and identify each alphabet with $R_n$.
2. In the enlarged frame use the weight array $f_i$ putting $1/m$ on $X$ and $Y_i$ at level $h$, zero elsewhere. Replacing $X$ by $vX$ preserves the filtration for $f_i$ by `w381272`, taking the auxiliary slot $Y_i$ and the off-diagonal coefficient zero. The two tail-weight functions agree at every level. By `add`, the filtration for $\sum_i f_i$ is also unchanged. Apply the same parenthesization in both frames.
3. Call this common filtration $L_m$. It has weight one on the first slot and weight $1/m$ on each auxiliary slot. By `sub` the first-slot filtration alone is $F(X)$ in the first frame and $F(vX)$ in the second. The Gram formula (`M68977:29–35`, `M70436:13–21`) gives
   $$\operatorname{dist}(F(X),L_m)^2=\operatorname{dist}(F(vX),L_m)^2=(h+1)\kappa/m.$$
   Indeed the distinct slots are orthogonal and each contributes squared length $(h+1)\kappa$ at unit weight.
4. The triangle inequality now bounds $\operatorname{dist}(F(X),F(vX))$ by $2\sqrt{(h+1)\kappa/m}$ for every positive integer $m$. Separation in the metric gives equality of the filtrations.

### Simultaneous action

Independently on each block choose $c_i\in R_n$ and $v_i\in R_n^\times$. Transform the frame by

$$
(E_{0i},E_{1i})\longmapsto(E_{0i}+c_i E_{1i},v_i E_{1i}).
$$

This is a bijection on the finite joint alphabet. As in `M73559:317–324`, conjugacy of uniform local frames gives **one** input relabeling carrying the original frame to this one. It carries each $E_{0i}+z_iE_{1i}$ to $E_{0i}+(c_i+v_i z_i)E_{1i}$, simultaneously for every $z$. Equivariance `w163620` acts on every sheared frame by that same rank-preserving order map. Unit scaling just proved removes the extra $v_i$ on each second slot, using `sub`, `smul` and `add` to reconstruct arbitrary nonnegative block weights. Each equal-weight sum step is unchanged by `M73559:309–315`. Hence the map fixes $M,O$ and the second-slot tests and sends $U_z(\theta)$ to $U_{c+vz}(\theta)$.

For a pair $a,b$ set $r_i=\min(v_p(b_i-a_i),h_i+1)$, with $v_p(0)=\infty$. Translate the first label to zero and choose the unit in each block to remove the unit part of the difference modulo $p^{h_i+1}$. By [locality of the active residues](CommonFrame.md#several-shears-can-still-share-one-frame), the pair is now equivalent to $0,p^{r_i}$ on each block, where $p^{h_i+1}$ represents zero. All ranks of expressions in these two labels and the fixed second-slot tests are therefore determined by the truncated valuations **as far as label dependence is concerned**. The prime, frame model, depths, support and thresholds are held fixed.

### Consequence for several integers

Use the same integer on every active block of each label. Put $l=\max_{i\in T}(h_i+1)$. The pair distance at fixed $\theta$ is one of

$$
d_r=D(U_0(\theta),U_{p^r}(\theta)),\quad 0\le r<l,\qquad d_l=0,
$$

indexed by $r=\min(v_p(b-a),l)$. For $s>r$, the two steps $0\to p^r\to p^s$ both have valuation $r$, so $d_s\le 2d_r$ by the rank triangle inequality. Thus exact zero at one depth forces zero at every deeper level. The argument does not give monotonicity with constant one.

For three integers, a pair with minimal difference valuation $r<l$ may be sent to $0,p^r$. The third becomes $p^r w$, where $w$ is the ratio of the two differences after division by $p^r$, modulo $p^{l-r}$. The denominator is a unit. This retains information that a list of pairwise depths can lose. For example $(0,1,2)$ and $(0,1,3)$ modulo five have the same depths but no affine map sends the first ordered triple to the second. This distinction of orbits alone gives no proof of a difference in ranks.

### Replacing many labels at once

Let $F$ be a finite expression using meets and joins in this interval, with input occurrences $U_{a_i}(\theta_i)$ on possibly different supports $T_i$, and any fixed second-slot tests. Use a single integer on each occurrence. Replace the integers by a common integer $b$ to obtain $F_b$. Each replacement has its own depth bound $l_i$, depth $r_i=\min(v_p(a_i-b),l_i)$ and distance table $d^{(i)}$. Then

$$
\boxed{\quad |\rho(F)-\rho(F_b)|\le \frac12\sum_i d^{(i)}_{r_i}.\quad}
$$

The right side counts occurrences in an expression tree, including repeated leaves. The rank of $F_b$ is computable in one Gaussian frame, as every leaf is moved by the same shear fixing $M,O$. Thus the estimate reduces the cost of replacing many integers to separate two-integer measurements.

For the proof put $L(X,Y)=\rho(X)-\rho(X\wedge Y)=\rho(X\vee Y)-\rho(Y)$. The triangle inequality for $L$ follows from that for $D$ since $2L(X,Y)=D(X,Y)+\rho(X)-\rho(Y)$. Meeting both inputs with a fixed $Z$ cannot increase $L$. Indeed $L(X\wedge Z,Y\wedge Z)=L(X\wedge Z,Y)\le L(X,Y)$ by the join formula. Joining both with $Z$ also cannot increase $L$, by the dual calculation $L(X\vee Z,Y\vee Z)=L(X,Y\vee Z)\le L(X,Y)$. Change the leaves one at a time. Both directed losses at a changed leaf equal half the distance by equal rank, and fixed second-slot leaves cost zero. The triangle inequality in both directions proves the estimate.

[check_frame.py](check_frame.py) checks 4,011 finite ordered residue pairs and 32,363 equal-rank subspace configurations with a common covering subspace over $\mathbb F_2$. [MixedRank.lean](MixedRank.lean) proves the rank triangle inequality and its equal-step consequence. The scaling lemma, action, valuation reduction and source applications above are written arguments. The next quantitative question is to bound $d_0$ for a single depth-zero block in the interval $[O,M]$ at an interior threshold.
