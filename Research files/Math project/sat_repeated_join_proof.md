# Repeated joins of the paired SAT regions

**Result.** At the fixed sample $T=9$, computing the scalar of an arbitrarily wired network of the saved four-weight regions is #P-hard under polynomial-time Turing reductions. Two fixed region types suffice. The same hardness holds if an evaluator returns only the residue requested by the checkpoint's odd-integer interpolation schedule, including on connected networks. Bounded-width rings admit a polynomial algorithm. A separate support truncation gives a subexponential algorithm for sublinear precision on this family.

This is a result about the paired four-slot model, positive clauses, and the particular schedule below. It establishes a barrier to a uniform polynomial-time join algorithm. It provides no exponential time lower bound, and leaves open whether other layouts, interpolation across samples, or a subexponential algorithm could advance the ETH question.

## The evaluation problem

A region starts with a simple cubic graph. Subdivide every edge once and leave one external Boolean port on each subdividing vertex. Every vertex carries positive three-input OR. Each internal link sums its two incidence bits with the paired matrix $K$, oriented from the core to the subdivider. Join two previously exposed ports by summing their two bits with the same $K$, with a specified first and second endpoint. A closed network has every port paired. The wiring used in the reduction includes both orientations of this asymmetric link. No unary pins or externally supplied signatures are needed in the resulting oracle inputs.

$$
K=\begin{pmatrix}1&4122609921\\2623493601&13325476321\end{pmatrix},
\qquad H=\begin{pmatrix}-1&1\\0&1\end{pmatrix}.
$$

For a region on $G$, its transformed entry at subset $S$ is $F_G(S)=\prod_v w_{|S\cap\delta(v)|}$. Its physical table is $H^{\otimes |E(G)|}F_G$. Define $A$ with rows $h=(K_{00}+K_{10},\sum K)$ and $a=(K_{00},K_{00}+K_{01})$. Then $w_j=h_0^{3-j}h_1^j-a_0^{3-j}a_1^j$. Here $\sum K$ sums all four entries. A joined wire in transformed coordinates has matrix $J=H^TKH$. These are the weights of the earlier boundary calculation. [Boundary derivation and fixture definitions](https://chatgpt.com/library?file_id=libfile_80a2c6816198819194ebb0bba0778dbf&account_id=personal)

One practical contraction uses a binary selector at each core to choose the first or second term of $w$. Give selector 1 a minus sign. If the two ports being joined have endpoint core selectors $(i,j)$ and $(k,l)$, their contribution after summing both port labels is
$$
\sum_{u,v} A_{iu}A_{ju}J_{uv}A_{kv}A_{lv}.
$$
Thus each join produces a factor on at most four core variables. Conventional binary variable elimination computes the closed scalar. If the chosen order's maximum output scope is $w$, the arithmetic cost is polynomial in network size times $2^{w+1}$. On the saved 12-port join this formula recovered the full 2,054-bit integer. The chosen elimination emitted 1,791 entries in total and had maximum output scope nine.

## Two small regions realize a hard counting problem

Use only regions based on $K_4$ and $K_{3,3}$, with six and nine ports. Number the $K_4$ edges lexicographically on vertices 0 through 3, starting at index zero. Number the nine bipartite edges $3i+j$, with $i,j$ in 0 through 2. Join the six pairs in the table, with the bipartite port as the first endpoint.

| $K_4$ port | 0 | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| $K_{3,3}$ port | 2 | 7 | 1 | 3 | 5 | 6 |

The free ports are $0,4,8$ of $K_{3,3}$. Cycling indices 0,1,2 on both sides of the bipartite graph and on the three corresponding vertices of $K_4$ preserves the wiring. A binary ternary signature invariant under this cycle depends only on the number of one-bits. Write its four integer entries as $f_0,f_1,f_2,f_3$. The replay computes these entries from the four-weight tables and independently re-evaluates all eight physical assignments on the original graph of clauses.

Make a two-terminal component from two copies of $f$. Connect one wire in each direction, leaving one free port at each copy. Its physical table is symmetric and equals
$$
B_{ij}=\sum_{a,b,c,d} f_{i+a+b}f_{j+c+d}K_{ac}K_{db}.
$$
Symmetry follows by exchanging the copies and interchanging their two joined ports. If an external vertex gadget is the first endpoint on each of the two new connections into this component, the effective edge matrix is $W=KBK^T$.

For any cubic graph, place one copy of $f$ at each vertex and one such effective edge at each original edge. This uses a linear number of fixed-size regions. The expanded physical graph is simple even if a source graph has repeated edges or loops. Every new external link uses two distinct subdividers on different component copies, and each subdivider has only one external port. Connected source graphs give connected outputs.

**Reduction to a published dichotomy.** Write $D=f_0f_2-f_1^2$ and define
$$
s=(f_0f_3-f_1f_2)/D,\qquad p=(f_2^2-f_1f_3)/D,\qquad \Delta=s^2+4p.
$$
For $D\Delta\ne0$, the two distinct roots $r_0,r_1$ of $r^2=sr+p$ give $f_j=c_0 r_0^j+c_1 r_1^j$ for $j=0,1,2,3$. Solve for the coefficients using the first two entries and apply the recurrence to the last two. Both coefficients are nonzero since $D=c_0c_1(r_0-r_1)^2$. Expanding every vertex yields a sum over binary vertex spins. The interaction on each edge is $E_{ij}=(1,r_i)W(1,r_j)^T$. Put a fixed cube root of $c_i$ at every incident edge endpoint carrying spin $i$. Every cubic vertex recovers exactly $c_i$. The resulting symmetric edge matrix $g$ can be divided by its mixed entry $g_{01}$. The known overall factor is $g_{01}^{|E|}$. All these algebraic numbers are constants independent of the input, so the exact rescaling has polynomial bit cost.

Write the entries of $W$ in symmetric order as $u,v,w$. The mixed entry of $E$ is $t=u+vs-wp$. The normalized dichotomy parameter is the rational number
$$
X=\frac{g_{00}g_{11}}{g_{01}^2}
  =1+\frac{\det W\,\Delta}{t^2}.
$$
The second identity follows by taking the determinant of the two-vector change of basis. The table gives exact reductions of the integer inputs and rational invariants modulo 101. Every denominator used below is a unit at this prime.

| Quantity | Value modulo 101 |
| --- | --- |
| $f_0,f_1,f_2,f_3$ | 58, 38, 96, 93 |
| $W_{00},W_{01},W_{11}$ | 95, 16, 99 |
| $D,s,p$ | 84, 28, 46 |
| $\Delta,t,\det W$ | 59, 29, 59 |
| $X$ | **82** |

Thus $D,\Delta,t$ are nonzero over the rationals and $X$ is outside $\{0,1,-1\}$. A finite residue suffices to certify each inequality in characteristic zero. For the normalized symmetric binary edge function on general cubic graphs, every polynomial case of Kowalczyk and Cai's Theorem 1.1 has $X$ in that three-element set. Their dichotomy therefore gives #P-hardness. The normalized spin problem reduces to one joined scalar and a known rescaling. If the source graph has several connected components, compute and multiply their values, giving a polynomial-time Turing reduction using only connected queries. [Kowalczyk and Cai, STACS 2010, Theorem 1.1, p. 526](https://drops.dagstuhl.de/storage/00lipics/lipics-vol005-stacs2010/LIPIcs.STACS.2010.2482/LIPIcs.STACS.2010.2482.pdf)

A complete $K_4$ source instance expands into 32 regions, 400 OR clauses and 600 physical links. Direct elimination on the original clauses gave the same 20,532-bit integer as the composed $f,W$ calculation. At the splitting prime 113, direct enumeration over all 16 vertex-spin assignments also reproduced the residue after the known edge normalization. These checks test the wiring, orientations and algebraic conversion. Hardness comes from the arbitrary-graph reduction.

## Why the interpolation precision still suffices for hardness

For $m$ physical links the checkpoint uses degree $14m$ and $m+1$ output bits. The sample $T=9$ has odd-grid index 4 and is requested at
$$
P(m)=m+1+14m+v_2(4!)+v_2((14m-4)!)\ge15m+1.
$$
For the positive physical model the exact scalar satisfies $0<Z\le(\sum K)^m<2^{35m}$. This follows by removing all OR restrictions and summing each positive edge independently. One requested residue need not determine this integer directly. [Odd-integer grid and interpolation loss in the prior checkpoint](https://chatgpt.com/library?file_id=libfile_f880c69117548191a236c6f0ddcdd5ae&account_id=personal)

Replace one designated inter-region link $K$ by a connected chain with effective matrix $K(BK)^j$. The unpadded network is $j=0$. The three-port component has 36 internal links. A two-terminal component has $2\cdot36+2=74$, so insertion adds 75 links including the extra endpoint connection. The integer computations give $v_2(\det K)=8$ and $v_2(\det B)=85$. Thus $d=v_2(\det(BK))=93$.

With $C=BK$, the closed values satisfy $Z_{j+2}=\operatorname{tr}(C)Z_{j+1}-\det(C)Z_j$, by Cayley–Hamilton and linearity in the replaced matrix. One backward step loses at most 93 bits. Subtract the two known residues, divide the divisible numerator by $2^{93}$ and invert the odd part of the determinant at the reduced precision. Start with the two oracle answers for depths $r$ and $r+1$, where $r=\lceil m/50\rceil$. At the smaller of the two supplied precisions, run the recurrence backward $r$ times. At least
$$
15(m+75r)+1-93r=15m+1032r+1>35m
$$
bits remain. These determine the exact positive integer $Z$. Both queries stay connected and have size linear in the original network. Consequently the requested-precision evaluator is #P-hard under polynomial-time Turing reductions as well.

On the preceding 60-link control, the connected padded inputs had 210 and 285 links. Direct physical elimination at the scheduled 6,083 and 8,258 bits supplied the two residues. After the two backward steps, 5,897 bits remained and the result equaled the saved 2,054-bit integer.

## Two regimes with an efficient join

**A bounded interface.** Arrange $k$ identical $K_4$ regions in a ring with three wires to the next block. View a block as an $8\times8$ matrix $L$ in its physical coordinates. Then the closed scalar is $\operatorname{tr}((L K^{\otimes3})^k)$. Different block matrices can be multiplied successively as long as the three-wire interface persists. Identical ones also permit exponentiation by squaring. The measurements below exclude the fixed one-block setup and count general scalar modular multiplications in the dense transfer product.

| Regions | Joined wires | Physical links | Required bits at $T=9$ | Transfer matrix | Modular multiplications after setup |
| ---: | ---: | ---: | ---: | --- | ---: |
| 4 | 12 | 60 | 1,736 | $8\times8$ | 1,024 |
| 16 | 48 | 240 | 6,954 | $8\times8$ | 2,048 |
| 64 | 192 | 960 | 27,832 | $8\times8$ | 3,072 |
| 128 | 384 | 1,920 | 55,671 | $8\times8$ | 3,584 |

The replay checks repeated ordinary multiplication against repeated squaring at the scheduled precision for every size. Through eight regions it also compares with core-variable elimination. Through four it additionally compares with direct physical clause elimination. Increasing precision raises the cost per multiplication.

**Low precision on arbitrary wiring.** If $M$ wires join $2M$ boundary ports, the literal transformed expansion sums over subsets of those ports. Here $v_2(w_j)=j$ and $v_2(J_{xy})=x+y$. Selecting one port increases the sum of core valuations by two (one at each core endpoint) and the wire valuation by one. Consequently a term with $k$ active ports has exactly order $3k$. Only
$$
\sum_{k=0}^{\min(2M,\lfloor(P-1)/3\rfloor)}\binom{2M}{k}
$$
terms need evaluation modulo $2^P$. This is polynomial in $M$ at fixed $P$ and $2^{o(M)}$ times polynomial bit cost for $P=o(M)$. Each term can be evaluated in polynomial time from the local formula. In a closed network $m=5M$. The actual schedule at $T=9$ has $P\ge75M+1$, whereas every individual term has order at most $6M$. This particular termwise cutoff removes none at the scheduled precision. Other ways to sum or cancel terms can still save work. On the saved 12-wire control, the truncation visited 301, 12,951 and 190,051 terms at 7, 13 and 19 bits, agreeing with the exact integer each time.

## Implication for the ETH project

A polynomial-time algorithm for these arbitrary repeated joins, even just at the specified residue precision, would imply $\mathrm{FP}=\#\mathrm P$ in the usual counting-complexity shorthand. The theorem is specific to the chosen sample model and join permissions. A #P-hardness reduction alone supplies no $2^{\Omega(n)}$ lower bound and does not decide ETH. The possible advantages left to investigate include restrictions on the wiring and orientation produced by an actual recursive schedule, and joint evaluation of the interpolation functional without computing every hard sample as a separate answer.

## Replay

Use Python 3.10 or later and run the following command in the extracted directory with assertions enabled.

    python replay.py

The replay has no third-party dependencies. It reconstructs the two region tables, both gadget signatures, the modular certificates, the direct clause checks, the connected precision recovery and the transfer calculations. The bundle contains the saved 12-port control integer and the measured results. The reduction is a mathematical proof with executable arithmetic checks.
