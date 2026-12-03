# Where the repeated-join hardness enters the ETH manuscript

The manuscript's ordinary SAT input accepts the entire decorated cubic family from the previous construction. Counting satisfying assignments on that family remains #P-hard when every wire is ordinary Boolean equality. The source's interpolation also allows a reduction from these counts to its own noninteger root samples. The previous fixed four-slot interaction at \(T=9\) does not reappear by the same packet operation in a sufficiently large active call.

| Question | Finding |
| --- | --- |
| Can these wirings occur as SAT inputs? | Yes. Each physical link becomes one variable occurring in exactly two clauses. |
| Is exact counting hard after changing to Boolean equality? | Yes. The decorated subfamily itself passes a fresh cubic counting dichotomy certificate. |
| Does the manuscript have to apply the old four-slot \(T=9\) interaction? | Its large packets give a partial shift at that integer. The old three kernel entries all vanish. |
| How hard are its actual noninteger root samples? | A uniform evaluator for those scalars at the specified precisions can recover every count in the hard family using polynomially many calls. |
| Does a particular child inherit that hardness? | Open. Each sample is a sum of products of closed child contractions. The reduction recovers the root count from a collection of samples. |

## 1. An exact-counting certificate for the ordinary SAT root

Start with a cubic host graph. Replace each vertex by the same three-terminal gadget as in the repeated-join proof. To build it, subdivide every edge of a \(K_4\) and a \(K_{3,3}\) and give each subdivider one external port. Number the \(K_4\) edges in zero-based lexicographic order, and number the bipartite edges \(3i+j\). Join \(K_4\) ports \(0,1,2,3,4,5\) respectively to bipartite ports \(2,7,1,3,5,6\). The remaining terminals are \(0,4,8\). At each host edge, insert a bridge consisting of two three-terminal gadgets joined on their second and third terminals. Attach the bridge ends to the corresponding host vertex gadgets.

In the resulting physical graph, put a Boolean variable on each link and a positive three-literal OR clause at each vertex. A satisfying assignment is an edge cover, namely a choice of links meeting every vertex. All-ones always satisfies the formula. The complexity result concerns the number of satisfying assignments. [Previous construction](https://chatgpt.com/library?file_id=libfile_66f76b39ce2881919904ec97ba30c5a3&account_id=personal)

Counting internal assignments for each of the eight terminal settings gives a table depending only on the number \(j\) of ones. In order \(j=0,1,2,3\), it is

\[
 f=(3019456899,\ 3767100894,\ 4697940000,\ 5856339125).
\]

The bridge has \(B_{ij}=\sum_{a,b\in\{0,1\}} f_{i+a+b}f_{j+a+b}\). The replay counts the bridge again from its underlying clauses. The two computations agree.

To certify hardness, put \(D=f_0f_2-f_1^2\), \(s'=(f_0f_3-f_1f_2)/D\), \(p'=(f_2^2-f_1f_3)/D\), and \(\delta=(s')^2+4p'\). For \(B=\left(\begin{smallmatrix}b&c\\c&d\end{smallmatrix}\right)\), put \(v=b+cs'-dp'\). The exact rational dichotomy parameter is \(X=1+\det(B)\delta/v^2\).

| Quantity | Residue modulo 101 |
| --- | --- |
| \(f_0,f_1,f_2,f_3\) | 87, 66, 43, 70 |
| \(B_{00},B_{01},B_{11}\) | 51, 86, 26 |
| \(D,s',p',\delta\) | 92, 9, 61, 22 |
| \(v,\det B,X\) | 47, 91, **49** |

For completeness, the distinct roots \(r_i\) of \(r^2=s'r+p'\) give \(f_j=c_0r_0^j+c_1r_1^j\) by the recurrence on the four entries. Both coefficients are nonzero because \(D=c_0c_1(r_0-r_1)^2\). Expanding the gadgets therefore gives two vertex spins with interaction \(E_{ij}=(1,r_i)B(1,r_j)^T\). Distribute the cube root of each vertex coefficient over its three incident edges and normalize by the mixed edge entry, which is nonzero because \(E_{01}=v\). The normalized product of diagonal entries is \(E_{00}E_{11}/v^2=X\), using \(\det E=\det B\,\delta\). The fixed algebraic normalization costs polynomial time to undo. All tractable cases of the general cubic dichotomy require \(X\in\{0,1,-1\}\). The residue 49 excludes all three in characteristic zero. This proves #P-hardness under polynomial-time Turing reductions for the stated decorated family. [Kowalczyk and Cai, Theorem 1.1, p. 526](https://doi.org/10.4230/LIPIcs.STACS.2010.2482)

The manuscript puts an equality tensor at each degree-two variable and subdivides each clause incidence with an additional binary equality. Both operations preserve the count exactly. On a \(K_4\) host the fixture has 600 variables, 400 clauses, and 1,200 occurrences. The manuscript root therefore has 2,400 edges, 2,200 vertices, and precision 601 bits. The answer occupies **537 bits**. Direct clause elimination, vertex inclusion–exclusion for edge covers, and contraction using the \(f,B\) tables return the same integer. With \(s=1000\) the manuscript sets \(\lambda=10\) and \(u_0=0\), so this example falls in the finite direct-summation range. [SAT encoding and root precision](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L65-L100)

## 2. What becomes of the fixed sample \(T=9\)

In an active call let \(M\) be the number of contraction edges, \(L=2^a\) the packet size, \(S=\{-L,\ldots,L-1\}\), and \(\mathcal C(T)=\prod_{q\in S}(T-q)\). The entry for slot difference \(d=y-x\) is \(W_d(T)=\prod_{q\ne d}(T-q)/\mathcal C'(0)\). Sampling uses \(T=t+2L\zeta\), with \(t\in S\) and \(\zeta\) a binary-coordinate lift of a residue-field element. The source deforms every row port in the network. [Packing, kernel and definition of the deformation](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L114-L204)

At \(L=4\) the prior paired, clause-anchored model used the entries for \(d=0,2,-2\) at 9, producing the link matrix with rows \((1,4122609921)\) and \((2623493601,13325476321)\). At every \(L\ge16\), the integer 9 is itself a grid center. If sampled, it requires \(t=9,\zeta=0\). Only \(d=9\) can survive and each row has at most one surviving column. For \(L=16\) the four entries at \(d=0,2,-2,9\) are \(0,0,0,-37145/91\).

For a nonzero lift, every slot difference in a packet instead has a nonzero weight at the requested precision. Indeed the valuation is zero for \(d=t\) and \(a+1-v_2(t-d)\) otherwise, by the product in the next section. Packing at most \(3M/L\) packets forces some packet to contain at least \(\lceil L/3\rceil\) real columns. These local facts distinguish the actual operations. A more elaborate gadget or an algebraically equivalent scalar could still realize the old interaction. [Group locality at a grid center](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L386-L419)

## 3. Hardness transfers to the manuscript's noninteger root samples

**Claim.** A polynomial-time oracle for the sampled scalar \(F(t+2L\zeta)\bmod 2^{p_t}\), on valid packed roots of the decorated CNFs with noninteger binary-coordinate lifts \(\zeta\), suffices to count the family in polynomial time. This holds even if the manuscript's list of distinct lifts at each center has been fixed by a polynomial-time rule.

Write \(c_t=\mathcal C'(t)/\mathcal C'(0)\), a 2-adic unit. To see this, put \(k=t+L\). The absolute derivative there is \(k!(2L-1-k)!\), and every binomial coefficient in row \(2L-1\) is odd. Expanding around \(t\) gives

\[
 W_t(t+2Lz)=c_t\prod_{q\ne t}\left(1+\frac{2Lz}{t-q}\right),
 \qquad
 W_d(t+2Lz)=c_t\frac{2Lz}{t-d}
       \prod_{q\notin\{t,d\}}\left(1+\frac{2Lz}{t-q}\right)\quad(d\ne t).
\]

Every displayed linear coefficient is divisible by 2 in the 2-adic integers since \(0<|t-q|<2L\). In particular the coefficient of \(z^j\) in each entry is divisible by \(2^j\). This property survives sums, products, and both row-bit polynomials \(z'\) and \(1-z'\). The fixed lifted tensors are independent of \(z\). Hence the full local polynomial \(F(t+2Lz)\bmod 2^{p_t}\) has degree at most \(p_t-1\).

Put \(D_*=M(2L-1)\). The source requests \(D_*+1\) distinct lifts at each active center. At most two of them are rational integers, since the coefficient of each basis element in a binary lift is 0 or 1. At the root \(u=\lfloor\lceil\log_2s\rceil/131072\rfloor\), \(a=2u\), \(h=\lceil3M/u\rceil\), and \(D_t=L/2^{v_2(t)}\). For these CNFs \(p=n+1\le M\). Thus for sufficiently large active roots
\[
 p_t=p+8hD_t+8M(a+1)
 \le M+32ML/u+8M(2u+1)=o(ML)\le D_*-1.
\]
Consequently there are at least \(p_t\) noninteger lifts in the specified list. Interpolate the degree-\((p_t-1)\) bound from any \(p_t\) of them. Differences are units because residues are distinct. The manuscript's tapered Hermite recovery then reconstructs \(F(0)\bmod 2^{n+1}\), which uniquely specifies the integer count. All reductions, query lengths, and query counts are polynomial. Finitely many smaller sizes can be evaluated directly. The division by \(u\) in the precision estimate and the divisibility of the local coefficients allow both rational lifts to be discarded. [Local interpolation, precisions and Hermite recovery](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L250-L368)

A small separate control used two clauses, eight deformed ports, \(L=4\), and precision 11 in an extension with 64 residue elements. Interpolation at 11 noninteger lifts recovered all 64 directly computed values. They were all distinct. This exercises the local interpolation argument. The asymptotic reduction above uses the published packing and precision schedule.

## 4. What the first child can contain

For fixed center and lift, the sampled scalar is a sum over mode exponents \(\beta\) of products of 64 child scalars \(Z_{g,\beta}\). Each child puts old vertices from group \(g\) on one side, one vertex per packet on the other side, and has at most \(6M/64=3M/32\) edges. Its packet tensors are coefficients of row polynomials times prescribed powers of source forms. The number of mode tuples has a subexponential upper bound. This expansion supplies no polynomial reduction to a specified child. [Mode budget and child identity](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L449-L537)

There is a stronger literal graph restriction. In one child, any union of connected components of maximum degree at most three contains at most \(9M/L\) edges because they all end on at most \(3M/L\) packet vertices. For the manuscript's conditional-expectation packing, the whole child also has at least
\[
 (2M/r)(1-\sqrt{r/D_{\rm arr}}),\qquad r=64,\quad D_{\rm arr}=r^{2a}
\]
edges. To see this, on each parent side a given symbol in the grouping coordinate includes \(D_{\rm arr}/r\) label classes. Their total load differs from \(M/r\) by at most \(\sqrt{(D_{\rm arr}/r)2M\Delta}\) by Cauchy–Schwarz. Divide by \(M/r\) and apply \(M\ge2D_{\rm arr}^2\Delta\). Sum the two sides. Dividing by the packet count shows that the child's average packet-side degree exceeds three for sufficiently large \(L\). Thus the full raw child graph cannot be the earlier bounded-degree graph unchanged. Hardness after simplifying tensors, projecting a component, or encoding another problem inside a child remains open. [Packing load estimate](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L100-L171)

## 5. Consequence for the earlier weighted construction

The manuscript's general tensor theorem can also be applied directly to the old \(T=9\) weighted network. With \(m\) physical links, use one positive OR per vertex and the constant binary tensor \(K_9\) per link in a bipartite network with \(2m\) edges. Set \(s=m\), \(\ell=1\), and \(P_0=35m\). Dropping all OR restrictions gives \(0<Z_9\le(\sum_{ij}K_{ij})^m=20{,}071{,}579{,}844^m<2^{35m}\). The modulus thus preserves the entire answer. The theorem as stated supplies a polynomial-space \(2^{O(m/\sqrt{\log m})}\) bit-operation bound, absorbing polynomial factors in \(m\). Its running time and our #P-hardness result are compatible. This application does not independently certify the manuscript's full ETH argument. [Boolean tensor contraction theorem](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L26-L49)

## Replaying the checks

Use Python 3.10 or later in the unpacked directory. Run these commands individually. Each rewrites its matching JSON file with the computed result. The first also regenerates the DIMACS input.

~~~sh
python3 origin.py
python3 kernel_checks.py
python3 offcenter.py
~~~

The three JSON files record the full count, modular certificate, local-kernel checks on 1,288 center/offset pairs, and the small interpolation test. The source references in this report use commit `4eaee87548250b2682affda7d05d947c05554bae`.
