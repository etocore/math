# What survives a common threshold?

Let $p>3$, $n\ge1$, $h=p^{n-1}$. Consider the same three labels in the orders $(0,h,2h)$ and $(0,2h,h)$. They have distinct midpoint behavior but identical pairwise orders of differences. Two observations have different capabilities.

* **Restricted.** Take one common support and one common threshold in [Quotient](Quotient.md). No rank of any finite meet/join word in those three restricted inputs distinguishes the orders. This applies even if the threshold is chosen to maximize a distributive defect.
* **Ambient.** Retain the full level-$(n-1)$ filtrations, use one fresh independent slot and apply fixed, position-dependent transports. One resulting rank determines the order of the midpoint error. [MidpointTensor](MidpointTensor.md) realizes the same parameter in a finite tensor with its input retained.

The first statement relies on the pair symmetry in this project. The second uses the stronger concrete uniform-frame properties of [Project 11](https://github.com/Deicyde/alpoge-dec14/tree/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P). Neither result assumes a size estimate on the restricted pair distance.

## 1. A rank obstruction for every three-input word

Work in a modular lattice with a strictly increasing modular rank $d$. Take $X_1,X_2,X_3$ with equal ranks and with all three pair meets of equal rank. Write

$$
 L=\bigvee_{i<j}(X_i\wedge X_j),\qquad
 H=\bigwedge_{i<j}(X_i\vee X_j).
$$

Every pair meet is below every pair join, so $L\le H$. We show that the rank of every word in the three inputs is unchanged under permuting them.

### The top and bottom intervals

Put $P_i=X_i\vee H$. For distinct $i,j,k$, modularity gives

$$
 P_i\wedge(P_j\vee P_k)=H\vee(X_i\wedge(X_j\vee X_k))=H.
$$

The $P_i$ thus generate the joins of independent summands over $H$, including the empty join $H$. These joins intersect by intersecting the index sets. Indeed their ranks above $H$ are sums of individual ranks above $H$, so modularity gives equality with the evident lower bound for the meet. Each summand has rank $d(X_1\vee X_2\vee X_3)-d(X_j\vee X_k)$ above $H$, independent of $i$.

For any word $w$, the projection $w(X)\vee H$ equals $w(P)$. One inclusion follows by monotonicity. For the reverse, $w(P)$ is the join of the $P_i$ for which the Boolean word is true on the singleton $i$. If that happens, $w(X)\ge X_i$ by evaluating with the other two inputs set to bottom. This proves the projection identity, also when the summands vanish.

Consequently join with $H$ preserves meets on the generated lattice. Meet with $H$ then preserves joins there. To see this, apply
$d(x\wedge H)=d(x)+d(H)-d(x\vee H)$ to $x,y,x\vee y,x\wedge y$ and use modularity. The inclusion of the join of the meets into the meet of the join is an equality by ranks. The dual argument, with rank $-d$ on the opposite lattice, shows that meet and join with $L$ also preserve the two operations on this lattice. In particular the rank of $w(X)\wedge L$ is invariant under permutations by the dual summand calculation.

### The middle interval

The map $x\mapsto(x\wedge H)\vee L$ now preserves both operations. The three images have pairwise meet $L$ and pairwise join $H$. If $L=H$ they coincide. Otherwise each has rank $(d(L)+d(H))/2$ by modularity, and any permutation is a rank-preserving automorphism of these five elements. Finally, for $x=w(X)$,

$$
 d(x)=d(x\vee H)-d(H)+d((x\wedge H)\vee L)-d(L)+d(x\wedge L).
$$

This proves the assertion on the whole generated lattice. It applies to finite lists of rank queries and hence deterministic adaptive queries on the same three inputs. Constants equal to the interval endpoints can be simplified away.

### Application and precise limit

The [simultaneous affine action](Quotient.md#simultaneous-action) gives equal single ranks and equal pair ranks for the three stated residues at any common support and threshold, including after restriction. The theorem applies to any word length. It does not require that the three inputs themselves form a diamond.

A second consequence allows varied thresholds. If **each block sees at most two distinct labels** from the triple across an entire family of atoms, one can choose a translating and unit-scaling map on that block carrying both labels to the requested permutation. All pair differences have the same truncated valuation. This works simultaneously on every block and fixes the common endpoints and second-slot tests. Thus even mixed words in such a family have equal ranks under the permutation. Every fixed reference shear in a first-slot test has to be accounted for in this argument.

These results leave open words using several thresholds and all three labels on the same block, or auxiliary observations beyond the three inputs. [The follow-up calculation](TransferSymmetry.md) treats the whole prescribed list for a family of intermediate arithmetic inputs. An extra intersection with a named grid marker distinguishes them using the same transfer budget.

## 2. A measurement using the full flags

For odd $p$ let $R=\mathbb Z/p^n$. Use the concrete [uniform frame](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M30832.lean#L93-L112) with scale $\kappa>0$. Write $F_i(D)$ for the level-$(i-1)$ filtration on a uniform slot $D$, $F_0=0$, $F=F_n$. The symbol $\boxplus$ is the source's binary [filtration sum](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M99878.lean#L25-L31). Use independent uniform slots $E_1,E_2,E_3$ and form

$$
 U=E_1+aE_3,\quad V=E_2+cE_3,\quad Z=E_1+E_2+2bE_3,\quad
 D=(F(U)\boxplus F(V))\boxplus F(Z).
$$

Starting with three copies of the slope family $F(E_1+tE_3)$, use the identity at $a$, exchange the first two slots at $c$, and replace $E_1$ by $E_1+E_2$ and $E_3$ by $2E_3$ at $b$. These are fixed invertible changes of frame. The rank of the upper step of $D$ at $\sqrt{5n\kappa}$ is

$$
 M(a,b,c)=1-\Phi\left(\sqrt{\frac{5n}{3n+2r}}\right),\qquad
 r=\min(n,v_p(2b-a-c)).
$$

Here $\Phi$ is the standard normal distribution function and zero error has $r=n$. The rank uses the full ambient denominator. The order of the brackets matters in the proof.

### Reassociation with a passive slot

Set $W=U+V$. Both $(U,V,E_3)$ and $(U,W,E_3)$ are uniform tuples by invertibility. The [equal-weight change of slots](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M46990.lean#L37-L50) gives $F(U)\boxplus F(V)=F(U)\boxplus F(W)$. Write $Z=W+\delta E_3$ with $\delta=2b-a-c$.

For any finite meet/join expression $A$ in steps of $F(W),F(Z)$ and a step $P$ of $F(U)$ one has $d(A\wedge P)=d(A)d(P)$. For single steps this follows from the [product Gaussian law](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M16955.lean#L80-L93) in each separate uniform pair. To prove the upper bound in general, take $m$ fresh independent copies of the passive slot on the [product alphabet](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M64137.lean#L21-L44). They can be literal coordinates in the $(U,W,E_3)$ frame. Swapping passive coordinates preserves the active inputs. The passive steps $P_i$ have independent indicators in one event algebra, by grouping the fresh coordinates into pairs, padding as needed. Their count $Y$ has binomial parameters $m,d(P)$.

Sorting the $P_i$ by pairwise joins and meets increases or preserves the sum of $B\mapsto d(A\wedge B)$ by supermodularity. The sorted events are the level sets of $Y$. Thus

$$
 m d(A\wedge P)\le \sum_{i=1}^m\min(d(A),\Pr(Y\ge i))
 \le d(A)\lceil m d(P)\rceil+\mathbb E|Y-md(P)|.
$$

Divide by $m$ and use $\operatorname{Var}(Y)\le m/4$. Supermodularity in $A$ forces equality on the join and the meet of two expressions attaining equality since their bounds sum to the same total. Induction gives the claim. Equal ranks imply that meeting with $P$ distributes over joins of active expressions. Apply [the source's reassociation lemma](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M77897.lean#L28-L45) to $F(Z),F(W),F(U)$ in that order. Each finite staircase in the first two flags is active. Commutativity of the binary sum now yields

$$
 D=F(U)\boxplus(F(W)\boxplus F(Z)).
$$

### The two lines

In the level-$(n-1)$ block for $(W,E_3)$ the last two flags come from lines $L_0=Re_0$, $L_1=R(e_0+\delta e_1)$. Their sum is $Re_0+p^rRe_1$ and their intersection is $p^{n-r}Re_0$. Apply [module modularity](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M30832.lean#L62-L69) first to the two lines and then to the direct summands of their sum. The [block map preserves addition](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M75375.lean#L19-L25). By the [axis identifications](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M16955.lean#L33-L44),

$$
 F(W)\boxplus F(Z)=(F_n(W)\boxplus F_{n-r}(E_3))\boxplus F_r(W).
$$

All terms are now on the common tuple $(U,W,E_3)$. Lengths $i,j$ on one slot have Gram value $\min(i,j)\kappa$ and distinct slots are orthogonal, as in [the source calculation](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M16955.lean#L149-L156). Normality and addition of weights give a centered Gaussian with variance divided by $\kappa$ equal to $n+(n+r+2r)+(n-r)=3n+2r$. This proves the formula.

## 3. Quantitative consequence

At $n=65$ the two orderings give approximately $0.158655254$ and $0.157908431$. Their distance exceeds $0.00074682$. Every estimator using just the ranks in section 1 must therefore miss at least one ordering by more than $0.00037341$ on this ambient measurement. This is a loss of information even if its input ranks are exact.

The permutations of $R$ preserving all ambient scores are exactly $x\mapsto ux+v$ for units $u$. A permutation preserving the maximum preserves progressions, so applying it to $(x,x+1,x+2)$ gives constant successive differences. The converse follows because multiplication by a unit preserves order of divisibility.

[The offline checker](check_midpoint_frame.py) closes the simultaneous word evaluations under two generating transpositions for all 2,482 eligible triples up to order in the binary four-space. It encloses all 66 Gaussian values by rational bounds. These checks supplement the written proofs and do not verify the external Lean development.
