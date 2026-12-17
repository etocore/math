# Which midpoint information reaches the transfer list?

**At the intermediate prime-avoidance step, the fixed list loses information that the same transfer budget could retain.** At depth 65 there is a family with $2^{32420}$ different vectors of midpoint answers and one common vector of eight exact residue ranks. The example uses independent reflections of named coordinates. There is no renaming of the inputs. Conversely, adding one intersection rank per bit recovers every answer with room for the stated transfer error.

For one named base coordinate, read its values in three rows of the source table, in order. Take the grid row with constant entries zero, a stage row, and the grid row with constant entries two. The table below uses the [graph tensor with its input retained](MidpointTensor.md) on these three scalars. $B$ is the upper endpoint of the actual grid used in the join. Here $B\ge6$ and $p>2B$.

| Three entries in that column | Pairwise valuations | Order of $2x-2$, capped at 65 | Tensor anchor rank | Eight residue ranks |
|---|---|---:|---:|---|
| $(0,1,2)$ | $0,0,0$ | 65 | $p^{130}$ | same |
| $(0,B-1,2)$ | $0,0,0$ | 0 | $p^{195}$ | same |

The anchor is an external statistic of the labels. The list records ranks of lattice expressions. It never supplies a tensor as input. The conclusion concerns recovery **from those ranks**, even if the grid, frame parameters, equations, weights and the place values are known. Reading the raw stage labels would answer the question immediately.

The examples have the [dimensions at the first rational $abc$ index](CommonFrame.md#from-the-abc-variables-to-the-blocks). Their equations are chosen at a more general step. Section 5 explains the limit this puts on the result. Source links below refer to the same [Project 11 snapshot](https://github.com/Deicyde/alpoge-dec14/tree/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P). We use its hypotheses, including the grid interpolation and simultaneous frame properties, throughout.

## 1. What is actually measured

Use $K$ for the integer parameter of `w157367`, $R$ for the larger `T.k`, $\theta$ for `w004386`, and $\epsilon=1/(2K+2)^{20}$ for the two-stage threshold adjustment. All supports, weights and thresholds are kept in their prescribed positions. Let $S_i$ denote the stage test used in the list, $C_i$ its weighted second-slot test, $A_i$ the origin test at the selected place and $D_i$ the stage test at that place. Write $G_i$ for the join of the grid tests, $U$ for the origin test on the equation and unit columns. With one selected place in each stage, the recursion and list are

$$
 P_0^{\rm pre}=U,\quad P_i=P_i^{\rm pre}\wedge G_i\wedge U,\quad
 K_i=C_i\vee(P_i\wedge A_i),\quad P_{i+1}^{\rm pre}=P_i^{\rm pre}\wedge K_i,
$$

$$
 S_i,\qquad S_i\wedge K_i,\qquad S_i\wedge P_i,\qquad S_i\wedge D_i
 \quad(i=0,1).
$$

These are the **ordered** entries of [M24522:54–56](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M24522.lean#L54-L56), using [M71072:53–103](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M71072.lean#L53-L103) and [M56484:48–50](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L48-L50). The list uses the stage threshold from [M67705:59–69](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M67705.lean#L59-L69), which need not equal the threshold of $D_i$. Apply the adjustments in [M56765:13–26](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56765.lean#L13-L26) and `up` in [M64596:20–21](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M64596.lean#L20-L21) to all atoms as prescribed. On the residue side the Boolean tags drop out by [M64596:51–56](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M64596.lean#L51-L56). Each adjusted test is intersected with the common upper endpoint and joined with the common lower endpoint ([M38138:55–75](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M38138.lean#L55-L75)).

**Grid size.** Let $d$ be the number of base variables and $L=\lceil K/\theta\rceil$. The join uses the box $\{0,\ldots,B\}^d$ of [M71072:22–26](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M71072.lean#L22-L26) and [M71072:53–59](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M71072.lean#L53-L59). The ambient row type may be larger. The interpolation property `w600693` implies

$$
 B+1\ge L.
$$

Indeed, suppose $B+1<L$. Apply [M65210:14–22](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M65210.lean#L14-L22) at any prime greater than $B+1$ over an algebraic closure of its prime field. Use one column of depth one, the first variable as its parametrization, degree bound one, full singleton support, $N=B+1$, slack $(B+1)/L$ and target threshold zero. The polynomial $\prod_{t=0}^B(X-t)$ has degree $N$. At each grid point its translated constant coefficient is zero. All remaining terms have weight at least one, strictly above the slack. The conclusion forces vanishing also at $B+1$, contradicting $(B+1)!\ne0$. The depth-one weights and strict order condition are in [M36453:34–51](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M36453.lean#L34-L51) and [M36453:80–89](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M36453.lean#L80-L89).

This uses the interpolation premise in [M96034:196–205](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M96034.lean#L196-L205) and [M86123:220–242](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M86123.lean#L220-L242). An upper bound on a grid size alone would not suffice. Here $K\ge 32422$, so [M09895:16–38](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M09895.lean#L16-L38) gives $0<\theta<1/8$ and $B\ge6$. Moreover [M71072:31–40](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M71072.lean#L31-L40) gives $R\ge(K+2)^2((B+1)^d+5)>2B$. The residue prime is greater than $R$ ([M67108:77–81](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M67108.lean#L77-L81)).

## 2. A family with one set of eight ranks

Use the intermediate interface [M44363:25–36](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M44363.lean#L25-L36) with $d=32422$ variables, $14411$ equations, $3602$ places per stage, $s=2$ and $n=65$. Fix any sufficiently large source parameters in [M86123:220–242](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M86123.lean#L220-L242). Name two columns $H,U_1$ and the remaining $D=d-2$ columns $X_j$, $1\le j\le D$. Choose a single nonzero equation and pad with zero equations,

$$
 \rho=\sum_{j=1}^{D} j(X_j-1)(X_j-(B-1)).
$$

The different leading coefficients distinguish the columns. For each bit vector choose $y_j=1$ for bit zero and $y_j=B-1$ for bit one, all with exponent zero. Each summand vanishes separately. No $X_j$ is a place variable.

### Admissibility and order of choices

Fix the grid and source constants $J_0,Q$ before increasing the integer $t$. Put $M=2^t$, $J=8t\log 2$, $\tau=1/4$ everywhere, $\gamma=0$. Use the following data at both stages.

| Places | Variable | Value $w$ | Multiplicity $g$ |
|---|---|---:|---:|
| One distinguished place | $H$ | $M$ | 1 |
| Each other place | $U_1$ | 1 | 0 |

The values within a stage are pairwise coprime and divide $M$. The weighted sum of normalized log heights is $1/8\ge1/K$. The explicit rounding and selection in [M07410:235–238](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M07410.lean#L235-L238) retain exactly the distinguished place. Give $U_1$ value one and exponent zero. After the common $q$ is supplied, put $y_H=M$ and $e_H=\lfloor\log M/\log q\rfloor$. Then $e_H\log q\le J/8$ and the leftover height is below $\log q\le\log 2+10\log J$. Choose $t$ so $J\ge J_0$ and both $Q(\log 2+10\log J)$ and $Q\log(BD(D+1))$ are at most $J$. This covers every coefficient and remaining coordinate height in [M56484:13](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L13) and [M56484:88](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L88). The polynomial has degree two and vanishes at the rationally scaled point.

The row construction is in [M58491:13–34](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M58491.lean#L13-L34) and [M56978:48–59](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56978.lean#L48-L59). The prime $p$ avoids $qM$, so every lift has the same entries modulo $p^n$ as the corresponding $y/q^e$. In particular all $X_j$ remain unchanged. The grid labels use their original integer coordinates.

### One action on the whole calculation

To pass between two bit vectors, reflect precisely their differing coordinates by $x\mapsto B-x$. Use the same reflection on **every depth block and every stage copy** of each such coordinate. In the [simultaneous frame action](Quotient.md#simultaneous-action) this is

$$
 (E_0,E_1)\longmapsto(E_0+B E_1,-E_1).
$$

Thus a line $E_0+xE_1$ goes to $E_0+(B-x)E_1$. The action is one rank-preserving lattice automorphism, independent of the row. It fixes second-slot tests, equal-weight pair tests and both endpoints. Check the remaining supports using [M09895:64–83](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M09895.lean#L64-L83) and [M09895:89–103](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M09895.lean#L89-L103).

* Stage rows transform to the new rows on all supported columns. Later copies have weight zero.
* Every grid test moves to the test indexed by the reflected grid point. Each quadratic factor is invariant. Equation columns, place values and the unit stay unchanged. This reindexing is a bijection of the box. The separately supplied all-zero seed is redundant because the enumeration already includes zero. Its image is absorbed in the same join.
* The origin tests use only equation, unit and selected place columns. All are fixed. No origin test in the list singles out $X_j$.

The recursion in section 1 now transports term by term. It follows that **every rank of any finite meet/join word in the eight outputs** is the same, even with the fixed endpoints and second-slot tests adjoined. The named individual grid rows need not be fixed. The latter fact is precisely why looking inside the grid join changes the answer.

For the two triples in the table, every pair difference is a unit and $2x-2$ is zero or $2(B-2)$, a unit. The anchor formula is $p^{3n-r}$ with $r=\min(n,v_p(2x-2))$. Hence the vector of $D$ midpoint answers ranges over all bit strings. Any extra **binary** transcript distinguishing this entire family needs at least $D$ bits in the worst case, by counting. No such assertion is made for exact real-valued transcripts.

## 3. The missing intersection

There is a way to read each bit with **the existing full stage test**. Keep the final $S=S_1$. Pick a grid row $w$ and a column $\ell$. In the grid test for $w$, replace its support by $\{\ell\}$, keeping its threshold $2\theta$. Call the resulting test $H_{w,\ell}$. Append just the rank of $S\wedge H_{w,\ell}$ to the list. For the family above use the constant-one grid row for every column.

Write $\lambda$ for the global length in [M67108:37–51](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M67108.lean#L37-L51), $N$ for its polynomial cutoff, and $Y_v$ for the Witt cast of the integer row $y'_v$. Work before the threshold adjustment when specifying arguments to $\lambda$. For a stage row $z$, a support $T'$ containing $\ell$ of depth $h=\operatorname{dep}(\ell)$, and thresholds satisfying

$$
 3\epsilon\le a,\qquad a+2\epsilon\le c\le R,\qquad
 c+3\epsilon+1/N\le1,
$$

the following gap holds for **every** length satisfying those laws.

$$
 \lambda(t(z,T',a),t(w,\{\ell\},c))
 \begin{cases}
 \le 1/R & y'_z(\ell)\equiv y'_w(\ell)\pmod {p^h},\\
 \ge 1 & \text{otherwise}.
 \end{cases}
$$

The first line is [M67705:42–56](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M67705.lean#L42-L56). For the second let $j<h$ be the valuation of the difference. In the Witt cast of the difference, the first $j$ components vanish and component $j$ is nonzero. Indeed, modulo length $j+1$, the cast of $p^j$ is nonzero and that of $p^{j+1}$ vanishes. The remaining integer factor is a unit by Bézout. See [M44118:63–76](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M44118.lean#L63-L76) and the coefficient identities in [M39986:102–109](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M39986.lean#L102-L109).

The $(\ell,j)$ variable has weight $\omega=p^{j+1-h}\le1$. With $\tau$ denoting Witt translation set

$$
 b=\lfloor cN/\omega\rfloor+1,\qquad
 P=\tau_{-Y_w}(X_{\ell,j}^b).
$$

Translation back by $Y_w$ gives a pure power of weight $cN<b\omega\le cN+1$. Evaluation at $Y_z$ is nonzero. Translation does not increase weighted degree. These are [M36453:34–51](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M36453.lean#L34-L51), [M48219:37–47](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M48219.lean#L37-L47) and [M44118:242–256](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M44118.lean#L242-L256). For every multiplier $G$ of degree strictly below $3\epsilon N$, the product $PG$ has degree strictly below $N$ and still has singleton order strictly above $cN$ at $Y_w$ by [M28137:189–208](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M28137.lean#L189-L208). This is exactly the polynomial membership in [M35199:36–43](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M35199.lean#L36-L43). The right atom has size one and is valid by [M56484:20–22](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L20-L22). The lower law applies. In particular this argument works even for a discrepancy only at the last digit. One such query tests equality at the chosen depth. It does not locate an unknown first differing digit.

### From the length to an actual rank difference

Here $a=5\epsilon$ and $c=2\theta$. The final stage contains every base column. We have $\theta\ge12\epsilon$ by [M86123:121–127](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M86123.lean#L121-L127) and [M86123:238–242](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M86123.lean#L238-L242), $\theta<1/8$ and $N\ge R$. This gives all three inequalities. Use the concrete normalization from [M67108:54–61](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M67108.lean#L54-L61) and [M56765:104–147](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56765.lean#L104-L147), with $F$ as in [M67108:6–10](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M67108.lean#L6-L10). Then $m=(R+1)F^2$, $F\ge4$, $\sigma\ge m$ and $N=(1-\epsilon)s.N\,\sigma$. This normalization uses the global length theorem [M02305:28–31](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M02305.lean#L28-L31). Apply the map in [M67108:29–31](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M67108.lean#L29-L31) **once**. The physical thresholds are $4\epsilon-5\epsilon^2$ and $(1-\epsilon)2\theta-\epsilon$. With $d_{\rm rk}$ the original normalized rank, the length is

$$
 \lambda=F\big(d_{\rm rk}(S)-d_{\rm rk}(S\wedge H_{w,\ell})\big).
$$

There is no further division by the size of the restricted interval. For the constant-one marker this score is at most $1/R$ for bit zero and at least one for bit one.

## 4. All the extra tests fit

More generally let $w_u$ be the constant-$u$ grid row for $0\le u\le B$. For each of the $d$ base columns ask for $S\wedge H_{w_u,\ell}$ for all $u$. The results identify the unique grid representative of the stage residue modulo $p^n$, or report that it lies outside the grid. Uniqueness follows from $p>B$. This is a decoder for membership and values in the box. It gives no reconstruction of an arbitrary residue outside the box.

**Size.** The transfer theorem [M39455:39–41](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M39455.lean#L39-L41) and [M39455:131–136](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M39455.lean#L131-L136) accepts any list of valid expressions of total size at most $35m^3$. Size counts leaves ([M52671:14–19](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M52671.lean#L14-L19)). The original list uses at most $21m^2R$ by stopping at the sum in [M24522:93–100](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M24522.lean#L93-L100) and [M24522:123–130](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M24522.lean#L123-L130), where the sum of the unexpanded rule sizes is at most $R$ by [M56484:68–75](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L68-L75). Each extra meet costs at most $14m^2$ by the same $7m^2$ bound per lifted atom. The stage uses the true tag and the grid uses the false tag. Grid rows are small by [M71072:90–103](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M71072.lean#L90-L103). The singleton has nonempty support and an adjusted threshold in $[0,R]$. Its first-slot weights are indicators and its raw threshold has magnitude at most $nm+R\le2m^3$ by [M38138:59–60](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M38138.lean#L59-L60) and [M64596:14–15](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M64596.lean#L14-L15). The endpoint atoms already occur in $S$.

For $d\ge1$ and $B\ge1$, $d\le2^{d-1}\le(B+1)^{d-1}$. Thus

$$
 d(B+1)\le(B+1)^d\le R,\qquad
 21m^2 R+14m^2 d(B+1)\le35m^2R\le35m^3.
$$

This is a bound in the source parameters. Enumerating the box is computationally enormous.

**Error.** Let $\widehat d$ be the auxiliary lattice rank for an augmented transfer witness. The bound in [M39455:27–35](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M39455.lean#L27-L35) and [M64596:51–56](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M64596.lean#L51-L56) is the leaf count times $1/(1200m^6)$. The stage alone costs at most $7m^2$ and its extra intersection at most $14m^2$. Therefore

$$
 \left|F(\widehat d(S)-\widehat d(S\wedge H_{w,\ell}))-\lambda\right|
 \le \frac{21F}{1200m^4}<\frac1{32}.
$$

Since $R\ge4$, thresholding at $1/2$ separates the two cases. This is the rank subtraction used in [M24522:270–283](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M24522.lean#L270-L283). A witness for the original list alone need not approximate any of these extra entries.

### Why a common prime and frame are legitimate

There are two separate arguments for simultaneity.

**Fixed list.** The source chooses $q$ before the varying integer data. It permits $p$ and the frame to depend on those data. Fix a witness for one vector. Since $q$ is a unit modulo $p^n$, the conjugacy of section 2 gives the same eight residue ranks for every lift of every vector. In the auxiliary structure [M64596:23–49](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M64596.lean#L23-L49) the log-height table occurs only at selected places, which have not changed. Thus its data can be reused with the new height table and the same bounds. This yields common witnesses for the fixed list. The full raw log heights away from the places can differ.

**Augmented lists.** Even the separate arithmetic constructions can use one prime and frame here. In [M39455:52–71](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M39455.lean#L52-L71) choose $q$ and the object $V$ once. Its existence uses the common parameters. Apply [M98938:71–81](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M98938.lean#L71-L81) separately for each vector to get its own auxiliary evaluation. Concatenate the corresponding mapped augmented lists before the single application of [M99090:148–156](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M99090.lean#L148-L156). Mapping preserves size and validity is checked for each constituent exactly as in [M39455:62–69](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M39455.lean#L62-L69). The combined size is at most

$$
 2^D\,35m^2R\le35m^3<100m^3,
$$

since $F\ge2^D$ by [M67108:6–10](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M67108.lean#L6-L10) with column bound at least $d$ and $m=(R+1)F^2$. The last number is the actual combined limit there. Restrict back to each list and apply [M39455:96–129](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M39455.lean#L96-L129) to obtain the stated per-entry errors. The frame transformation only depends on the common parameters and $q$. This proves simultaneous availability, without equating the separately constructed auxiliary ranks. The global length functions must differ on the added queries.

## 5. Scope at the preceding arithmetic step

A second example shows that homogenization alone does not restore the information. Use the general input [M56484:90–101](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L90-L101) with $3605$ variables, three equations, $3602$ places, two stages and depth 65. Choose the original size bound $k\ge3605$, all weights $1/4$, $\gamma=0$, and $J=8t\log 2$ above the bounds in [M00169:23–45](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M00169.lean#L23-L45). Set the external integer to one. At each stage take one $u=X_H$ with $g=1$ and $z_H=2^t$, all other $u=1$ with $g=0$. The same weighted sum is $1/8$. On three separate original variables take $(2,1,0)$ or $(2,0,1)$, the symmetric equation $X_a+X_b+X_c-3=0$, two zero equations and set the remaining variables to one.

The exchange of $b,c$ preserves the weights, the equation and each place polynomial. By [M44798:28–52](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M44798.lean#L28-L52) and [M44798:59–85](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M44798.lean#L59-L85) the homogenization commutes with that exchange. All new variables and all place values are identical. The distinguished place remains selected because its new height ratio is $1/(32k)$ and the enlarged $R$ exceeds $32k$. The two original slots and their copies have identical weights and depths. Exchanging their full frame blocks reindexes the grid and preserves every listed rank by the same recursion. Even the full height table coincides because zero and one have equal log height. The original triple in the stage row has a common unit multiplier $v=q^{-e}$ modulo $p^n$, giving midpoint error zero versus $-3v$. A singleton marker at zero in column $b$ separates them. This second example uses **three columns in one row**, whereas section 2 uses **three rows in one column**.

The specialized rational $abc$ equations impose more structure. By [M41697:15–24](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M41697.lean#L15-L24) and [M41697:96–102](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M41697.lean#L96-L102), holding **all** numerical place values fixed determines the original tuple. Stage one gives $b,c$, hence $a=c-b$. Stage zero gives each positive grouped factor $Y_{v,j}$. The three equations recover the residual factors by dividing $a,b,c$ respectively by $\prod_jY_{v,j}^{j+1}$. This argument uses even those values omitted by the selection filter. Whether the **listed ranks alone** determine a midpoint statistic on that specialized family remains open.

## Verification boundary

[TransferSymmetry.lean](TransferSymmetry.lean) checks the exhaustive join with a duplicate seed, surjectivity of the masked reflections, the recursive transport and rank equalities **given atom transport**, and the scalar polynomial and modular tests. [The offline tests](check_transfer_symmetry.py) check small reflected row tables with copies, a deleted-point control, digit weight cutoffs and size/error inequalities. The application to the source, the interpolation bound, the Witt polynomial proof, simultaneity and the two example constructions are written arguments. No external kernel replay or priority claim is implied.
