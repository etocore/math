# A simultaneous Gaussian calculation in the rational abc argument

The residue construction in the [MIT source archive](https://math.mit.edu/~drew/alpoge-anon-claude/source/index.html) uses a family of noncollinear filtrations with an explicit joint law. We compute the normalized rank of its common intersection $M$ below. References are to Lean modules in `Arithmetic/project-11/src/P/`. The final integral and counting arguments here are pen-and-paper deductions.

## From the abc variables to the blocks

In `M41697:15–24,107–108`, `w937576` indexes the two inputs $a,b$, three residual factors and $3r$ grouped factors. The two stages use $d=3r+5$ variables, three equations and $f=3r+2$ factor indices. `M38351:17–26` instantiates the prime-avoidance statement with $r=600j$, depth parameter $n=2^{4j-\lfloor j/11\rfloor-2}+1$ for $j\ge2$ (`M09223:24–31`).

- `M00169:23–27` uses the enlarged types in `M44798:8–10`. Their variable and equation counts are $d'=d+1+8f$ and $c'=3+4f$.
- `M86123:121–131,239–249` uses `w462499` from `M71072:92–103`. The disjoint sum `w988133` and depth function `w651953` in `M09895:48–59` give $D=3d'+c'+2f+1=99r+82$ coordinates. Exactly $2f$ have depth bound 1 and the rest have bound $n$. `M56765:46,125–134` modifies the rules while retaining these coordinates.
- The blocks are $\beta=(\ell,h)$ with $0\le h<\operatorname{dep}(\ell)$ (`M36453:11`, `M29448:17`). Thus $D$ blocks have $h=0$, and $D-2f$ have each depth $1\le h<n$. At $j=2$ this gives 118,882 depth-zero blocks and 7,266,274 blocks overall.

The prime transfer uses a single frame $E$, scale $\sigma>0$ and prime $p$ for a list of lattice expressions (`M39455:27–35`, `M64596:51–56`). `M24522:54–56,327–331` builds that list using `up`, which substitutes `S` for every atom (`M64596:20–21`). In `M38138:55–75` both branches of `S` contain the same meet $M$.

## Why the coordinates are independent

`M38138:15–28,43–46` assigns each block its own two slots $(\beta,\mathrm{false})$ and $(\beta,\mathrm{true})$, with weights $s_\beta,t_\beta$ at level $h$. For the atoms in $M$ the shear is zero. The distinguished origin stays zero after reduction by `M44363:14–23` and `M56484:72`.

The proof goes beyond a pairwise Gaussian law.

1. `M30832:106–112` supplies `v307400` with positive $\kappa=\sigma^2$, normality and a simultaneous block construction. `M77216:159–163` instantiates it. `M73559:57–62,118–131` constructs a common cell map $C$ for the coordinate thresholds.
2. `M16955:57–93` identifies the coordinate filtrations and proves normality of all nonnegative combinations and diagonal Gram entries $(h+1)\kappa$. With the common cell map, `M30217:140–155` (`w019764`) gives the product law. The resulting theorem `w704127.v008408` and `M31764:18–22` give independent pairs $(X_\beta,Y_\beta)$, each with **independent** centered normal coordinates of variance $(h+1)\sigma^2$.
3. `M73559:274` (`w855168`), packaged in `M16955:215–223`, identifies zero-shear steps with linear threshold cells. `M04007:126–151` specializes this to the two block atoms and the entire $M$. Meets of cells are intersections and normalized rank is probability (`M04007:20–43`, `M89801:65–67`).

Independence holds across **all** blocks here, even when $\ell$ repeats at another depth. The frame slot itself includes $h$. By contrast, using two levels $h,k$ of the *same slot* would give Gram entry $(1+\min(h,k))\kappa$ by `M68977:29–30` and `M46990:42–43`.

## Two exact ranks

Write $e_\beta$ for the indicator of one block. The atom with $(s,t)=(0,e_\beta)$ at threshold zero represents $Y_\beta\ge0$. The meet of any $m$ distinct such atoms has rank $2^{-m}$, in particular $1/8$ for three. Three distinct depth-zero filtrations have all mutual distances $\sqrt{2}\sigma$ by the diagonal Gram formula and `M70436:20–21`. They cannot lie on one geodesic.

The second atom in the same block has $(s,t)=(e_\beta,e_\beta)$ at threshold $A\sigma$, where $A$ is `s.A` in `M38138:62`. Thus $M$ imposes both $Y_\beta\ge0$ and $X_\beta+Y_\beta\ge A\sigma$ for every block. Within one block set

$$
B=\frac{X_\beta+Y_\beta}{\sigma\sqrt{2(h+1)}},\qquad
L=\frac{Y_\beta-X_\beta}{\sigma\sqrt{2(h+1)}}.
$$

This orthogonal change of standardized coordinates gives independent standard normals. The constraints are $B\ge b_h=A/\sqrt{2(h+1)}$ and $L\ge-B$. With $\Phi,\varphi$ the standard normal distribution function and density, the block probability is

$$
q_h(A)=\int_{b_h}^\infty \varphi(u)\Phi(u)\,du
=\frac{1-\Phi(b_h)^2}{2}.
$$

Consequently the depth-zero portion has rank $q_0(A)^D$, and the full common meet has rank

$$
\operatorname{rank}(M)=q_0(A)^D\prod_{h=1}^{n-1}q_h(A)^{D-2f}.
$$

As a check, the limiting block probability at $A=0$ is $3/8$. The application uses positive $A$.

## Several shears can still share one frame

The rank formula extends to more than one fixed shear. Here is a sufficient compatibility test for the **concrete** construction `w704127`. A shear vector $z$ changes the first slot of block $\beta$ by adding $z_\beta$ times the second. For an atom with nonnegative weights $(s,t)$ and coefficients $z$, call a block active when $s_\beta>t_\beta$. If its depth is $h_\beta$, record the residue

$$
z_\beta\bmod p^{h_\beta+1}
$$

only at active blocks. Consider a finite expression formed from atoms by meets and joins, possibly with the common intersection $M$ and the fixed auxiliary join inside $M$ from `M38138:69–75`.

**Claim.** If all recorded residues agree wherever two requests overlap, then the rank of the whole expression is exactly its zero-shear Gaussian probability. The same statement holds simultaneously for any list with compatible requests across the list.

**Proof of the local dependence.** In `M73559:55,162–185`, a single first-slot generator is indexed by the reduction of $z_\beta$ in $\mathbb Z/p^{h_\beta+1}$. A second-slot generator is independent of $z$. The weights combine additively by filtration convolution and scale by nonnegative scalars. For arbitrary weights split

$$
(s,t)=(\min(s,t),t)+((s-t)_+,0).
$$

The first term is unchanged for every shear by `M73559:309–315`. Decompose the second term into single first-slot generators using the same induction as `M73559:187–208`. Each is determined by its active residue. This proves that matching the recorded data suffices to preserve the whole filtration and every threshold step. The argument uses the concrete realization in `M16955:215–223`. The abstract `move` field alone would be insufficient.

**One transformation for the expression.** Choose $u_\beta$ representing the common residue at each requested block, and zero elsewhere. Every leaf can now use the same vector $u$. The source allows a vector on blocks, even if it does not arise from one original integer assignment across repeated depths. The order isomorphism in `M89801:46–63` for $u$ carries all zero-shear leaves to their requested values at once, fixes $M$ and the auxiliary element, and preserves rank. It commutes with each meet and join. In the zero-shear frame, evaluate the expression by intersections and unions of the linear threshold events and take its probability by `M89801:65–74`. No assumption of distributivity of the whole lattice is used.

For example at $p=2$ with depths $0,1$, take two tests active only on the first and second blocks respectively, with original vectors $(1,1)$ and $(2,2)$. They share the frame $(1,2)$. A third test active on both blocks with vector $(3,6)$ also fits. Using $(3,5)$ instead fails the test, since $5$ and $2$ differ modulo four. Failure only excludes a single vector satisfying these requests. It does not prove a rank discrepancy.

For the `.t` atoms of `M04007:176–187` the requests are precisely on the blocks over their selected coordinate set. Two such tests using the same coordinate $\ell$ at every available depth require agreement modulo $p^{\operatorname{dep}(\ell)}$ on that coordinate. The `.c` atoms have no active blocks. This identifies a precise remaining difficulty, the interaction of distinct required residues on overlapping active blocks.

[CommonShear.lean](CommonShear.lean) checks the abstract residue gluing and simultaneous transport of finite expressions, with locality and the rank-preserving maps as hypotheses. [check_frame.py](check_frame.py) compares the criterion with exhaustive search on 16,384 pairs and checks the Gaussian block formula numerically at twelve parameter choices.

The rank of the base meet and the compatible expressions do not supply prime selection, uniform approximation for the entire transfer list, or an unrestricted abc height bound.

For conflicting residues, [Sector.md](Sector.md) gives a strict discrepancy and shows how the subsequent restriction removes it. [Quotient.md](Quotient.md) treats displacements in the restricted interval and the cost of replacing several labels together.
