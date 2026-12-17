# When two residues conflict in the abc construction

In the concrete residue model of [CommonFrame.md](CommonFrame.md), two shears whose difference is a unit give a large failure of distributivity. At depth zero it can exceed **49% of the rank of the whole common meet** $M$ for the rational abc parameters. The source's subsequent restriction erases the example. [The calculation after restriction](Quotient.md) identifies the distance that remains to be estimated.

These are written deductions from the stated properties of the model, with rank inequalities in [MixedRank.lean](MixedRank.lean). References are to `Arithmetic/project-11/src/P/` in the [source archive](https://math.mit.edu/~drew/alpoge-anon-claude/source/index.html). We construct test elements in the model. There is no assumption that all of them occur in the final finite transfer list.

## Three directions in one block

Fix a prime $p$ and a block $\beta$ of depth $h<n$. Use `w704127` from `M73559:21–34` with $\kappa=\sigma^2>0$, $\sigma>0$. Write $\tau=\sigma\sqrt{h+1}$, and let $H$ be the dimensional threshold `P.A`, equal to `s.A` times $\sigma$. The two original slots are $E_0,E_1$. For integers $a,b$ with $p\nmid b-a$ put

$$
W_a=E_0+aE_1,\qquad W_b=E_0+bE_1,\qquad V=E_1.
$$

For example take $a=0,b=1$ at any prime. Brackets such as $[W_a\ge c]$ denote a **filtration step** at level $h$ and threshold $c$. They are not inequalities on the residue ring.

Each pair among $W_a,W_b,V$ can be used as the two slots, keeping all other blocks unchanged. The two-by-two determinant is a unit modulo $p^n$. The transformation is a bijection of the whole finite output set, so locality and uniformity in `M27058:29` persist. Reapply `v307400.blocks` in `M30832:106–112` to each frame. The `sub` property in `M46990:44–45`, applied to a singleton slot, identifies the filtration of a given direction across frames. The same argument with the unaffected slots identifies their tests.

Consequently each pair has independent centered normal coordinates of variance $\tau^2$ in its own cell map, independent of the other blocks (`M16955:57–93,215–223`). The equal-weight step $D$ at threshold $2t\tau$ on the original two slots is the same step in the frames $(W_a,V)$ and $(W_b,V)$ by `M73559:309–315`. We do not need to identify $D$ in the frame $(W_a,W_b)$.

## Rank calculation

Take $t\ge 2$ with $2t\tau\ge H$. Let $M_*$ denote the meet imposing the original conditions on every other block. Put $m=d(M_*)>0$, with $m=1$ for an empty remainder. Define

$$
R=M_*\wedge D\wedge[V\ge0]\le M,\qquad
A=R\wedge[W_a\ge t\tau],\quad
B=R\wedge[V\ge t\tau],\quad
C=R\wedge[W_b\ge t\tau].
$$

Let $Q$ denote the standard normal upper tail, $q=Q(t)$ and $u=Q(\sqrt{2}t)$. Then

$$
\begin{aligned}
A\vee B=C\vee B&=R,\\
d(R)&=m(u-u^2/2),\\
d(C)=d(A)&=m(u+q^2-u^2)/2,\\
d(B\wedge C)&=m q^2,\qquad d(A\wedge C)\le m q^2 .
\end{aligned}
$$

Indeed, for two independent standard normals $X,Y$, the condition $X+Y\ge 2t$ implies at least one coordinate is $\ge t$. Both coordinates being $\ge t$ already implies the sum condition and $Y\ge0$. The [rotation calculation](CommonFrame.md#two-exact-ranks) gives probability $u-u^2/2$ for the sum condition with $Y\ge0$. Before imposing $Y\ge0$, symmetry and inclusion-exclusion give probability $(u+q^2)/2$ for the sum condition with $X\ge t$. Every excluded point with $Y<0$ has $X>2t$, so the same $u^2/2$ is removed. This uses the frames with $V$. Finally drop $D$ and $[V\ge0]$ to bound $d(A\wedge C)$ from above in the remaining frame $(W_a,W_b)$. No three-way Gaussian law has been used.

Write $\mathcal D$ for the rank difference

$$
d((A\vee B)\wedge C)-d((A\wedge C)\vee(B\wedge C)).
$$

The first term is $d(C)$. The second lies between $m q^2$ and $2m q^2$ by monotonicity and subadditivity. Thus

$$
\boxed{\quad
\frac{u-3q^2-u^2}{2u-u^2}
\ \le\ \frac{\mathcal D}{d(R)}\ \le\
\frac{u-q^2-u^2}{2u-u^2}<\frac12.
\quad}
$$

The strict upper bound follows by subtraction. The lower bound is positive. In a common probability space with meet and join interpreted as intersection and union the difference would vanish identically.

## Explicit constants and the full meet

For $x>0$, integration by parts gives $Q(x)=\varphi(x)/x-\int_x^\infty\varphi(y)/y^2\,dy$ for the standard normal density $\varphi$. Bounding the integral between zero and $Q(x)/x^2$ gives

$$
\frac{3q^2+u^2}{u}
<\frac{3(1+2t^2)}{2\sqrt\pi\,t^3}
+\frac{e^{-t^2}}{2\sqrt\pi\,t}.
$$

Both terms decrease. Using $\sqrt\pi>1.73$ and $e^{t^2}>\max(50,t^4/2)$ for $t\ge2$ gives the following conservative bounds. The exponential series through degree seven gives $e^4>50$.

| Threshold | Upper bound for $(3q^2+u^2)/u$ | Lower bound for $\mathcal D/d(R)$ |
|---|---:|---:|
| $t\ge2$ | 0.98 | 0.01 |
| $t\ge12$ | 0.16 | 0.42 |
| $t\ge97$ | 0.02 | 0.49 |

The ratio tends to $1/2$ as $t$ increases. At a fixed frame $R$ then shrinks. There is also a regime where **$R=M$**. Choose $t=H/(2\tau)$. In the parameter choice of `M77216:90–106` and `M67108:6`, `s.A` is $n a_*$ with $a_*=2\lfloor\sqrt{\lfloor\log_2(6cn)\rfloor+1}\rfloor+3\ge3$ for the positive size bound $c$. For $j\ge2$, the rational abc depth parameter $n=2^{4j-\lfloor j/11\rfloor-2}+1$ is at least 65. Hence

$$
t=\frac{n a_*}{2\sqrt{h+1}}\ge\frac32\sqrt n>12,
\qquad t\ge 97.5\ \text{if }h=0.
$$

This yields the 42% bound at every depth and 49% at depth zero, relative to $d(M)$. As $j$ grows the ratio tends to $1/2$ uniformly in the depth. The absolute rank of $M$ itself can be extremely small.

## What the next operation removes

Write $O$ for `v129527` and $N$ for `P.N`. In the interval $[O,M]$, a test $F\le M$ is replaced by $F\vee O$. The source keeps only the part where every second coordinate is nonnegative and their sum is $<N$ (`M04007:141–174`, `M89801:82–86`). Here $N=\sigma\,\text{s.}\varepsilon/\text{s.A}$ with $\text{s.}\varepsilon\le 1/8$ by `M77216:97–104`. Thus $H/2>N$. At $t=H/(2\tau)$ the second-slot test $B$ lies in $O$. The two cover identities now imply

$$
A\vee O=C\vee O=M,\qquad B\vee O=O .
$$

The defect **after replacing the three inputs** is exactly zero. This does not assume that adjoining $O$ preserves meets. See [Quotient.md](Quotient.md) for tests whose thresholds lie in the surviving range.

[MixedRank.lean](MixedRank.lean) proves `Rank.identity`, `Rank.cover_bounds` and the 1% implication `Rank.sector` under abstract order and rank hypotheses. In the latter substitute $b=m q^2,w=m u^2,z=m u$. [check_frame.py](check_frame.py) checks the rational estimates and 760 finite changes of frame. The Gaussian formulas, parameter substitution and application to the source model are written proofs.
