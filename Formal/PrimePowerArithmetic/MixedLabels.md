# Three labels rule out a common random offset

**Answer.** Consider two independent fair bits $X,Y$ and their parity $Z=X\oplus Y$. In the filtered model specified below, no single random triple of scalar offsets reproduces even five zero-offset scores for these three labels. The failure holds globally and, under the strengthened source hypotheses, **at each prime**. The joint law may be arbitrary. Gaussianity is needed for the source calculation, and is never imposed on the proposed scalar representation.

This is a conditional mathematical deduction from specified source properties. It rules out an extension of our [minor formula](Rigidity.md) and leaves the source construction intact. A separate positive result for a family in rational abc is in [CommonFrame.md](CommonFrame.md).

## The five measurements

For a single row use the matrix $(1,1,1)$ and call its global score $J_1$. For two rows use the three columns $(1,0),(0,1),(1,1)$ and call the score $J_2$. Let $P$ be the sum of the three scores of $(1,1)$ on pairs. Use the same labels, with offsets zero, throughout. All nonzero maximal minors have absolute value one.

For any three numbers $x,y,z$,

$$
\max(x,y,z)+\max(x+y,x+z,y+z)
=\max(x,y)+\max(x,z)+\max(y,z).
$$

Both sides equal twice the largest plus the middle value. So any **one** integrable random vector shared across all five measurements forces $J_1+J_2=P$ by expectation. The same test works locally because the minors are units. It even allows a different joint distribution at each prime.

We prove for the parity triple with positive step duration $L$ that

$$
P-J_1-J_2>L/375.
$$

In particular a different coupling of the same three offsets cannot fix the discrepancy. Letting the coupling depend on the matrix would avoid this test and give up the shared representation.

## What the source supplies

Use [the released sources](https://math.mit.edu/~drew/alpoge-anon-claude/source/index.html) under `Arithmetic/project-zeros/src/P/`. The following argument works for the positive labels in the initial `v827334` model. The additional unscaled all-prime claim uses `v359527`. The source also supplies a construction between stages. Its output need not preserve the earlier model's individual values.

Use three binary coordinates for $X,Y$ and an independent control $T$. In the strengthened model choose indices $(0,0),(0,1),(0,2)$, each of size two. For a finite observation $V$, use the label with equality of all inputs at times $t\le0$, equality of the observed value $V$ at $0<t\le L$, and universal equivalence thereafter. Write $F_V(a)$ for its filtration step at threshold $a$. Put $W=(X,Y)$ and $\sigma=L\sqrt{\log 2}$, with natural logs.

The required facts and their source locations are as follows.

- The normalized rank $d$ is monotone, strictly increasing on strict inclusions and modular, so $d(U\vee V)+d(U\wedge V)=d(U)+d(V)$. The global score integrates the image rank minus $r\,1_{a<0}$ for $r$ rows. See `M52415:13–55`, `M96269:19–25,46–53`, `M17294:22–65` and `M24562:37–41`.
- For comparable partition labels the step intersections have the joint normal tail specified by the entropy profiles in `M64137:51–96,198–200` and `M17294:42–64`. A uniform one-bit label has profile $L$ up to entropy $\log 2$ and zero beyond, except at irrelevant endpoints. $W$ extends this to $2\log 2$. The covariance of $W,Z$ is therefore $\sigma^2$, and their variances are $2\sigma^2,\sigma^2$ respectively. Their pair law is that of $\sigma(U+V,V)$ with independent standard normals $U,V$. This is a calculation with **two** labels.
- The product rule on disjoint supports gives independence in rank for the steps of $X,Y$. On a single coordinate its product is a meet up to a coordinate identification. Any pair among $X,Y,Z$ is carried to the two coordinate observations by an invertible permutation of the four inputs, so their join ranks agree for all pair thresholds. Modularity gives the meet ranks. See `M17294:14–18,34–43,49–64`, `M52415:89–96`, `M69452:124–130` and `M69405:16–27`. For the independent control, $F_X(a)\vee F_Y(a)$ is itself in the generated class on the first two bits and is independent in rank of $F_T(a)$.
- $W$ is the addition of the two disjoint bit labels. Its filtration is the convolution of their filtrations. For the strengthened model, `M64361:15–27` and `M58573:19–27,45–55` supply the corresponding product, convolution, renaming and comparable-pair facts.

## Step ranks and the source of the gap

At $a=\sigma t$, put $A=F_X(a), B=F_Y(a), C=F_Z(a)$ and $D=F_W(2a)$. Write $Q=1-\Phi$ for the standard normal upper tail, $q=Q(t)$ and $z=Q(\sqrt2 t)$. Then

$$
d(A)=d(B)=d(C)=q,\quad d(A\wedge B)=d(A\wedge C)=d(B\wedge C)=q^2,
\quad d(D)=z,\quad d(D\wedge C)=\frac{z+q^2}{2}.
$$

For the last equality, on $U+V\ge2t$ at least one of $U,V$ reaches $t$. Both do so with probability $q^2$. Symmetry gives the formula.

**One useful intermediate step is**
$$
A\wedge B\le D\le A\vee B .
$$
Indeed `M99878:34–36` expresses the convolution at $c$ as the meet over $c'<c$ of the joins of $F_X(u)\wedge F_Y(c'-u)$. For $c=2a$ take $u=a$ for the lower inclusion. For $c=2a+\epsilon$ take $c'=2a$ for the upper inclusion, since at least one argument is at least $a$. To pass to $D$, the ranks of $F_W(2a+\epsilon)$ tend to $d(D)$ by continuity of its Gaussian tail. Each lies below $D\wedge(A\vee B)$. Strict monotonicity of rank gives the inclusion.

The two image ranks are

$$
r_1=d(A\vee B\vee C),\qquad r_2=3q-d(A\wedge B\wedge C).
$$

For the second formula the image is $(A\times B)+\operatorname{diag}(C)$. Its two summands intersect in the diagonal of the triple meet. Rank is additive on a direct sum and unchanged under the diagonal embedding, which has a left inverse. See `M96269:49–53` and `M85829:32–34,74–76`.

By modularity the sum of the three pair ranks minus $r_1+r_2$ is exactly

$$
d((A\vee B)\wedge C)-d((A\wedge C)\vee(B\wedge C))\ge0 .
$$

This is the failure of the distributive law measured by rank. Probability events would give equality. For a quantitative bound, $(A\vee B)\wedge C$ contains $D\wedge C$, and $(A\wedge B)\vee C$ lies below $D\vee C$. Applying modularity to the latter inclusion bounds the triple meet below by $(3q^2-z)/2$. Thus

$$
r_1\le\min(1,H_1),\qquad r_2\le\min(3q,H_2),\qquad
H_1=3q-\tfrac32 q^2-\tfrac12z,\quad H_2=3q-\tfrac32q^2+\tfrac12z.
$$

## Integrating the bounds

The sum $H_1+H_2=3(2q-q^2)$ is exactly the three pair ranks. Under the substitution $t\mapsto-t$, $H_1(-t)-1=H_2(t)-3q(t)=(z(t)-3q(t)^2)/2$. On the negative tail $t\le-1$ use the cap for $r_1$, and on the positive tail $t\ge1$ use the cap for $r_2$. Elsewhere keep the uncapped bounds. The row baselines cancel. Therefore

$$
P-J_1-J_2\ \ge\ \sigma I,\qquad
I=\int_1^\infty\big[Q(\sqrt2t)-3Q(t)^2\big]\,dt .
$$

All centered integrals converge by Gaussian tail bounds. For example the image ranks are bounded below by the ranks of the first one or two coordinate columns, and above by the row count and by the sum of the individual ranks.

Integration by parts, using $\varphi'=-t\varphi$ for the normal density, gives

$$
\begin{aligned}
\int_1^\infty Q(\sqrt2 t)\,dt &= e^{-1}/(2\sqrt\pi)-Q(\sqrt2),\\
\int_1^\infty Q(t)^2\,dt &= -Q(1)^2+2Q(1)\varphi(1)-Q(\sqrt2)/\sqrt\pi.
\end{aligned}
$$

[check_mixed.py](check_mixed.py) encloses the result by exact rational comparisons, $0.00342204035<I<0.00342204036$. It uses alternating series for the exponential and the integrals on a unit interval, Machin's formula for $\pi$, and integer square roots with outward rounding. In particular $I>1/300$ and $\sqrt{\log2}>4/5$, proving the claimed strict bound.

**Matched control.** Replacing parity by the independent bit $T$ gives join rank $1-(1-q)^3$ and triple meet rank $q^3$. The distributive defect is zero. Both integrated control scores equal $3\sigma/(2\sqrt\pi)$ by symmetry of independent Gaussians and the three-max identity. Each uncapped $H_i$ has this same centered integral, including the factor $\sigma$, since $\int_{\mathbb R}(q-q^2)\,dt=1/\sqrt\pi$ by the mean positive difference of two standard normals. Thus **each** parity score is smaller than its corresponding control by more than $L/750$. The pair tests agree at every threshold.

## Local consequences

Write $P_p,\Delta_{1,p},\Delta_{2,p}$ for the corresponding local measurements. The source gives $\Delta_p\le J$ for every system. For `v359527`, `M53721:19–20,34–36` supplies a local representation at every prime. Then `M12870:18–24` gives exact agreement for **unit pairs**, so

$$
P_p-\Delta_{1,p}-\Delta_{2,p}\ge P-J_1-J_2>L/375 .
$$

For the earlier `v827334` model, the singleton-prime case of `star` in `M64137:139–147,173–181` bounds the loss on a row of $m$ ones by $\log m/\log p$, since a probability row has entropy at most $\log m$ and the size term is zero. Thus $P-P_p\le3$ and **duration 1500** gives a gap greater than one at every prime even at this stage. At that duration the three-column control row loses at most $\log 3/\log 2<2$, while the global control–parity difference exceeds two. Hence the local control row also beats parity at every prime. Their local unit pairs agree by the move rule. These two conclusions use only the early assumptions and involve distinct assertions.

## Verification boundary

[MixedRank.lean](MixedRank.lean) checks the scalar identity, rank defect, rank bounds from the listed hypotheses and algebraic transfer inequalities in Std. [ParityMax.lean](ParityMax.lean) and [the binary comparison](ParityMax.md) address a different question, how much pair data alone leave undetermined. The source matching, convolution inclusions, Gaussian integrals and probabilistic interpretations are written proofs. The external projects were not imported. The obstruction does not refute the source claims, show that the half-entropy inequality itself fails, or exclude a model whose additional data depend on the matrix.
