# From the shared Gaussian to a finite abelian code

This note continues the one-geodesic calculation in *Reconstructing integers together*, pp. 5–7 (14 December 2026). It gives a way to compute that same number using the geometric functional on a finite abelian code. The determinant valuations are encoded by ordinary congruences. There is no good-reduction assumption.

**Scope.** We prove the translation of a specified numerical formula, using the Gaussian cut formula in the linked preprint as an input. The earlier identification of this number with an abstract local score has extra hypotheses, recalled below. We make no priority claim and draw no conclusion about an author's intended definition.

For three residue labels, [the midpoint tensor](MidpointTensor.md) uses one fixed input tensor, separate maps at the leaves and two cuts to compute the exact conversion cost. It is a separate family whose proof does not require the geodesic hypothesis.

## What is given

Take $n$ integral columns $v_i$ of an $r$-row matrix $V$ containing the identity, with $r\ge 1$, a prime $p$, arbitrary real offsets $\beta_i$, and real slopes $a_i$. Let $B$ run over sets of $r$ columns with nonzero determinant. Define

$$
 F(y)=\max_B\left(\sum_{i\in B} y_i-\nu_p(\det V_B)\right),
 \qquad D=\mathbb E F(\beta+aG),\qquad G\sim N(0,1).
$$

The **same** $G$ is used at every column. In the earlier calculation, $a_i=d\lambda_i$ where $\lambda_i\in[0,1]$ locates the label on a common geodesic of length $d$. Two endpoints are allowed. The [equal-label formula](Rigidity.md) is $a=0$. The [three-label obstruction](MixedLabels.md) explains why a shared vector of scalar offsets cannot model all source data. Here $D$ is defined by the displayed expression throughout.

**Claim.** From the entries, $p$, offsets and slopes one can specify a finite abelian code $C$, collinear real positions $x$ and a nonnegative integer $b$ such that

$$
 \boxed{D=\frac{H(T_C;x)}{\log_2 p}-rb.}
$$

Here $T_C$ is the indicator tensor of the code and $H$ is the ordinary geometric functional in OpenAI's [Gaussian cut formula, Appendix A](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7000-L7044). The construction needs no prior evaluation of the optimizing minors. Real positions may involve normal probabilities. A single code with fixed positions is produced **per instance**. Its size can be very large.

## 1. Integer offsets measure an image size

For $N\ge 1$ and $0\le m_i\le N$ integral, let $I_m$ be the image of the additive map

$$
 (\mathbb Z/p^N)^r\longrightarrow\prod_i\mathbb Z/p^{m_i},
 \qquad z\longmapsto (v_i^\top z\bmod p^{m_i})_i .
$$

Zero depth means a trivial coordinate. Then $\log_p |I_m|=F(m)$. Indeed, put $L=\sum_i p^{-m_i}v_i\mathbb Z_p$. The identity columns and nonnegative depths give
$\mathbb Z_p^r\subseteq L\subseteq p^{-N}\mathbb Z_p^r$.
The kernel is $L^\vee/p^N\mathbb Z_p^r$ for the standard dot product. Thus the image size is the index of the dual in $\mathbb Z_p^r$, equal to $[L:\mathbb Z_p^r]$. By elementary divisors its base-$p$ logarithm is the negative minimum valuation of the full minors of the generators, as asserted.

This is where bad reduction enters. For example, two forms which agree modulo $p$ contribute fewer independent outputs there. The prefix lengths retain the divisibility relevant at those depths.

## 2. One common rounding variable preserves the optimum

Let $U$ be uniform on $[0,1)$. For every real $y$,

$$
 F(y)=\mathbb E_U F(\lfloor y+U\mathbf 1\rfloor).
$$

Choose a maximizing $B$ and express each outside column $v_j$ in this basis with coefficients $c_{ij}$. A swap gives $y_j-y_i\le \nu_p(c_{ij})$ for each nonzero coefficient. These inequalities suffice as well. For any replacement of several columns, expand the corresponding coordinate minor. Every nonzero determinant term has valuation at least the total weight gain, so the minor does too. This proves optimality including ties.

Each right side is integral. Adding one common $U$ and flooring preserves every inequality. Thus $B$ stays optimal and each rounded coordinate has expectation $y_i$. Independent rounding would fail even for the row $(1,1)$ at $(1/2,1/2)$, giving $3/4$ instead of $1/2$. This is an instance of linear interpolation on ordered fractional parts. Compare [Murota, §7.2, (7.30)](https://kzmurota.fpark.tmu.ac.jp/mybooks/DCAamsExtr.pdf#page=185).

## 3. A cut implements the rounding

For now fix $y$ and integers $b\ge0$, $N\ge1$ with $0\le y_i+b\le N$. Use the graph code

$$
 C_N=\left\{\left(z,(v_i^\top z\bmod p^s)_{i,\ 1\le s\le N}\right):
 z\in(\mathbb Z/p^N)^r\right\}.
$$

Place the full input $z$ at the origin and coordinate $(i,s)$ at

$$
 x_{is}=\min(1,\max(0,y_i+b+1-s)).
$$

At a cut $0<u<1$ the right side retains precisely the depths through $m_i=\lfloor y_i+b+1-u\rfloor$ almost everywhere. The smaller depths are determined by the largest one. The left side contains the entire input. The cut flattening therefore has rank $|I_m|$ over any field, since each nonzero row indexed by the input and its left outputs has a unique right output and all right outputs occur.

For collinear placements the Gaussian cut formula gives the integral in $u$ of the binary log cut rank. Indeed a one-dimensional standard normal projection scales lengths by $|g|$, with $\sqrt{2\pi}\mathbb E |g|/2=1$. Reversing the cut does not change its rank. Applying the first two steps,

$$
 \frac{H(T_{C_N};x)}{\log_2 p}
 =\int_0^1 F(\lfloor y+b\mathbf1+(1-u)\mathbf1\rfloor)\,du= F(y)+rb .
$$

The projection variable $g$, the cut parameter $u$ and the original displacement $G$ have different roles.

## 4. The unbounded Gaussian needs only finitely many positions

Set $A=\max_{ij}|V_{ji}|$ and $K=\lfloor\log_p(r! A^r)\rfloor$. Every nonzero full minor has valuation in $[0,K]$. Partition the real line at all solutions of

$$
 (\beta_i-\beta_j)+(a_i-a_j)t=h,\qquad
 a_i\ne a_j,\quad h\in\mathbb Z\cap[-K,K].
$$

There are at most $\binom n2(2K+1)$ distinct cuts for $n$ columns. Differences with equal slopes never switch. On each interval $J$, including the two tails, a maximizing basis at any interior point stays optimal. Indeed its swap bounds in step 2 are differences of two minor valuations and hence cannot change truth there. Consequently $t\mapsto F(\beta+at)$ is affine on $J$.

Write $q_J=\Pr(G\in J)$ and $t_J=\mathbb E[G\mid G\in J]$. For $J=(l,h)$ the latter is $(\varphi(l)-\varphi(h))/q_J$ with $\varphi$ the standard normal density, zero at infinite endpoints. Therefore

$$
 D=\sum_J q_J F(\beta+at_J).
$$

Choose one $b,N$ covering all these finitely many vectors. For each $J$ form a fresh copy of the graph code with the positions from step 3 at $y=\beta+at_J$, then multiply those positions by $q_J$. Take the direct product of the codes. Cut ranks multiply because the inputs are independent copies, and scaling each copy scales its cut integral by $q_J$. The costs add and $\sum_J q_J=1$. This proves the claim exactly, without truncating the tails.

## 5. A bad prime as a control

Take columns $(1,0),(0,1),(1,2)$, offsets $(2,0,t)$ and $p=2$. The three scores are $2,1+t,t$. Thus for $t=G$,

$$
 D=2+\varphi(1)-(1-\Phi(1))=2.083315470587686\ldots
$$

The determinant of columns one and three has valuation one. Ignoring it would give $2+1/\sqrt{2\pi}$. Only the cut at $t=1$ is active, so two copies with $b=1,N=3$ suffice. Each has 64 possible inputs.

[check_residue_code.py](check_residue_code.py) counts outputs directly. It compares 300 rational placements with the determinant formula, checks midpoint linearity on 12,352 finite intervals and compares the two-copy example in floating point. Run `python3 -B check_residue_code.py`. These are regression tests of the reductions. The proof uses the code-cut theorem and ordinary lattice algebra. Neither the general proof nor the code-cut theorem is checked by this script.

## 6. Which part depends on the earlier model?

The algebra above concerns $D$. To apply it to the project's local lattice score, we use the following earlier **conditional argument**. Work in valuation units with centered endpoints $U_0,U_1$, a shift $\tau$, modular volume, the scalar valuation law, product volume, determinant change of basis and the relative index bound for column joins. Suppose

$$
 \operatorname{vol}(U_0\vee\tau_t U_1)=\mathbb E(t+Z)_+,\qquad Z=dG,
 \qquad L_\lambda=\bigvee_{s\in\mathbb R}\tau_{\lambda s}(U_0\wedge\tau_{-s}U_1)
$$

with each $L_\lambda$ centered. Put $W_s=U_0\wedge\tau_{-s}U_1$, $M(s)=F(\beta+\lambda s)$. Modularity gives $f(s)=\operatorname{vol}W_s=-\mathbb E(s-Z)_+$. On a finite grid in $[-R,R]$ containing the breakpoints of $M$, accumulate the joins of $S_s(W_s)=\bigvee_i v_i\tau_{\beta_i+\lambda_i s}W_s$. At the first point the volume is $M(-R)+rf(-R)$ by the common-input determinant calculation.

For consecutive $l<u$ a common maximizing basis works at both ends. The prior join lies between $S_l(W_l)$ and $S_l(U_0)$ since $0\le\lambda_i\le1$. In that basis the new term meets the upper bound in the product of $\tau_{\beta_i+\lambda_i l}W_{u-\lambda_i(u-l)}$ over the basis. This product is inside the lower bound, so it is the exact meet with the prior join. The increment is therefore the sum over basis indices of

$$
 \lambda_i(u-l)+f(u)-f(u-\lambda_i(u-l))
 =\int_{u-\lambda_i(u-l)}^u\Pr(Z>s)\,ds .
$$

For mesh $h$ the accumulated error in replacing these increments by the integral of $M'(s)\Pr(Z>s)$ is at most $rh$, by monotonicity and telescoping. The limit is $\mathbb E M(Z)$ by clipping, integrability and $f(-R)\to0$. The same calculation for a singleton gives limiting volume zero. The relative index bound controls the deficit of the whole finite join by the sum of the singleton deficits, which tend to zero. This identifies the actual column score with $D$ under these hypotheses.

See the [MIT archive](https://math.mit.edu/~drew/alpoge-anon-claude/source/index.html), project-zeros, modules M21843, M70853, M50673, M12870, M11166, M88553 and M53546. For the relative law and geodesic compare OpenAI's [two chains and cloud metric](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex#L2455-L2505). For the deterministic part see [El Maazouz, Definition 1.3](https://arxiv.org/pdf/2512.12127#page=2), taking the top-degree part. For a separate expanded determinant construction see [Brox project, T37–38](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/13f0107c7867357e07616d4e23a65e3d368a3204/checkpoints/CP-T08-noncommuting-entropy-filtration-and-joint-defect.md#L167-L184).

The finite realization recovers this numerical score. It does not construct a common arithmetic space for every prime, preserve all maps between configurations, compute the post-restriction distance in [Quotient.md](Quotient.md), or identify the private definition behind the announcement.
