# Can the choice of packing avoid a hard first child?

**Yes at every integer center on the original read-twice family.** One legal deterministic packing makes every first child zero at every active nonzero grid center, for every group and mode tuple. The unmodified parent still has its original #P-hard exact count. On a second, replicated family whose parent counts are also #P-hard, a legal packing makes the zero-mode child zero at every interpolation lift. Every term that contributes at a noninteger lift must activate a growing number of different modes.

| Family and packing | Proven for the first recursive step |
| --- | --- |
| Original positive read-twice cubic CNFs | All integer-center child scalars vanish. A growing number of local coefficients vanish as well. |
| Replicated positive read-twice cubic CNFs | At every lift, every group child vanishes unless its tuple targets each of that group's designated clauses. Every potentially nonzero product needs at least \(q=64^a\) distinct modes. |
| A fixed noninteger lift, with enough modes active | Hardness of a particular child under every legal packing remains open. |

The result concerns families of inputs and efficient uniform packing rules. The earlier single-child construction supplied a hard branch for a particular permitted rule. This report considers the opposite choice. [Previous single-child proof](https://chatgpt.com/library?file_id=libfile_9a0facc8b9708191b2bbc20d540a6720&account_id=personal) · [Hardness certificate for the ordinary parent counts](https://chatgpt.com/library?file_id=libfile_efde1fa06a1c8191903f19fdb67ce48e&account_id=personal)

## The encoding and the zero test

Use a cubic graph with a Boolean variable on every link and a positive three-literal clause at every vertex. Write \(m\) for its number of clauses. Every variable occurs twice. The manuscript encoding places clause rows and binary variable-equality rows on one side. On the other side is one binary equality column for each clause incidence. There are \(M=6m\) contraction edges. At a large active root let \(r=64\), \(q=r^a\) be the number of full vertex labels, \(L=2^a\) the packet length, and \(\alpha=2L\). Coordinate \(i=v_2(t)<u\) groups the vertices at center \(t\). [SAT encoding](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L65-L98) · [Parameters and packing](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L76-L171)

At \(T=t\), row slot \(x\) has at most one surviving column, at \(x+t\) in its packet. A positive clause evaluated on row forms \(s_1,s_2,s_3\) contributes \(1-\prod_{j=1}^3(1-s_j)\). If all three forms vanish its contribution is zero. The group child extracts the specified mode coefficient of the packet factors and multiplies by source-mode powers. The target proof below keeps track of these factors as well as the column sums. [Kernel and row factors](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L176-L204) · [Modes and groups](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L386-L446) · [Child coefficient and product](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L484-L529)

## 1. One packing kills every integer-center child of the unmodified family

An independent set of at least \(m/4\) clauses can be found greedily: choosing one clause removes it and at most three clauses sharing a variable. Set
\[
 J=\left\lfloor\frac{m}{8q^2L}\right\rfloor
\]
for the asymptotic construction. More generally any \(J\) works if at least \(2Jq^2\) variable-disjoint clauses and at least \(3J\) packets of each diagonal label class are available. The displayed \(J\) tends to infinity, since \(a=2\lfloor\lceil\log_2s\rceil/131072\rfloor\) and \(s=\Theta(m)\). The source's common padded class size \(H_{\rm pad}\) is at least \(M/q^2\), giving \(H_{\rm pad}/L\ge3J\) diagonal packets.

Select \(2Jq^2\) variable-disjoint clauses. Assign their rows in batches containing one of each full label \(A\). When no columns have yet been assigned, distinct selected clauses have disjoint column neighborhoods. The candidate-dependent collision cost is proportional to the existing load at the candidate row label. Each batch takes a least-loaded label and restores balance.

For each fixed \(A\), arrange its selected rows into \(2J\) blocks of \(q\). For each of the three ports in turn, assign the corresponding columns of a block every label \(C\) once, in the same order across ports. The other endpoint of each such column belongs to an unassigned variable row. These other rows are distinct across the entire selected set. For a candidate column with fixed clause label \(A\), agreement of its two row ends with those of a previously assigned column with clause label \(A'\) has total expected count \(\mathbf 1_{A=A'}+3/q\). The candidate-dependent cost at color \(C\) is therefore
\[
 N_{A,C}+(3/q)N_{\bullet,C},
\]
where \(N\) counts previously assigned columns by clause label and column label. Each fresh label in a batch minimizes that cost. Unassigned columns add only a candidate-independent term. Complete all remaining vertex labels by greedy conditional expectation. This is an actual sequence of minimizers of the source's objective.

For each \(A\), there are now \(2J\) selected clauses whose three edges all have ordered label pair \((A,A)\). Packets for this pair contain no other class. Put the three ports of each of \(J\) such clauses in slot zero of three different packets, using distinct slots across clauses. Put the other \(J\) triples in last slots. Fill the other slots in the ordinary way. One can use both ends of the same packet. This respects the source's exact rounding of \(H_{\rm pad}\) and needs no change in its orientation convention.

Take a negative active \(t\). At slot zero the required column \(x+t\) lies outside the packet. For positive \(t\), use the last slot instead. For any grouping coordinate, all vertices of an \((A,A)\) packet have the same group, so it contains **no crossing modes**. Its designated row factors are independent of every exponent choice, including exponents in other packets. Summing the three bits of the old OR clause produces zero before any other sums. Each group contains \(q/r\) full labels and hence at least \(Jq/r\) such clauses. This proves the all-center, all-group, all-tuple assertion for a single packing.

**Local order and precision.** In a designated boundary row, each slot difference \(d\) differs from \(t\). The kernel \(W_d(t+2Lz)\) is in \(2z\,\mathbb Z_{(2)}[z]\): its expansion has a leading \(2Lz/(t-d)\) times a 2-adic unit and factors \(1+2Lz/(t-v)\). All displayed linear coefficients are even since the nonzero differences have absolute value less than \(2L\). The center derivative normalization is a unit, as all binomial coefficients in row \(2L-1\) are odd. The clause factor is therefore divisible by \(2z\). For the full polynomial, \(F(t+2Lz)\) is divisible by \((2z)^{Jq}\). At any integral lift, every individual group child is divisible by \(2^{Jq/r}\): its protected clause factors are independent of mode extraction, and the remaining factors are integral at that lift. These estimates do not assert vanishing at the full noninteger precision \(p_t\). [Local polynomial expansion and recovery](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L206-L269)

The center result also admits a count-preserving extension to general fixed-width sparse CNF with \(M=\Omega(s)\). Append \(\lceil s^{1/100}\rceil\) positive unit clauses on distinct fresh variables, each forced to one. These supply more than \(2q^2\) disjoint designated rows at the enlarged root for sufficiently large \(s\), since \(q^2=D_{\rm arr}\le s_{\rm new}^{1/1000}\). Apply the same batching proof with one port per designated clause and \(J=1\). The ordinary count is unchanged and all first children at all integer centers vanish. The earlier cubic result uses no extra clauses.

## 2. A hard parent whose zero-mode children vanish even off center

Start with any member \(G\) of the hard cubic parent family. Let the current base CNF have size \(s_0=n_0+m_0\) and \(M_0=6m_0\) contraction edges. We form \(q^2\) disjoint copies, indexed by ordered labels \((A,C)\). To satisfy the actual root schedule without circular parameters, set
\[
 \lambda_0=\lceil\log_2s_0\rceil,\quad
 u=\left\lfloor\frac{\lambda_0}{131072-24}\right\rfloor,\quad
 a=2u,\quad q=64^a,\quad L=2^a .
\]
Then \(\lceil\log_2(q^2s_0)\rceil=\lambda_0+24u\), whose quotient by 131072 has floor \(u\). The copy count and construction time are polynomial in the base size. Work at sufficiently large sizes with \(L\ge32\).

We need \(H_{\rm pad}-M_0\ge3\), where \(H_{\rm pad}=L\lceil M_0/L\rceil\). If the gap is \(0,1,\) or \(2\), adjoin one disjoint \(K_4\) component to the base and recompute its parameters. This adds 24 contraction edges and exactly 41 choices for its edge cover. Modulo the old \(L\), the new load is between 22 and 24. The new \(L\) is a multiple of the old one, so the gap is at least eight. If the original count is \(Z\), the final count is \((41^\epsilon Z)^{q^2}\), where \(\epsilon\) records whether the component was used. An integer root and one exact division recover \(Z\) in polynomial time. Thus the replicated ordinary parent counts remain #P-hard.

In sheet \((A,C)\) label every clause row \(A\), every variable row \(\phi(A)\), and every column \(C\), where \(\phi\) increments coordinate zero cyclically. Label clause rows first, through full-label batches across sheets. Distinct clause rows have disjoint column neighbors. Next label the variable rows, again in batches. They have degree two, share no column with another variable row, and both their adjacent clause labels are \(A\). Choosing \(\phi(A)\) attains the minimum row-port load and avoids the penalty for matching a shared-column neighbor. Finally, with \(A\) and the base incidence fixed, assign all \(q\) column labels once. Their two fixed row labels are \(A,\phi(A)\); assigning a new column to \(C\) costs proportionally to the sum of the current incidence loads in \((A,C)\) and \((\phi(A),C)\). Each unused label minimizes it within that batch. Every finished ordered class has exactly \(M_0\) real incidences. These choices all attain the greedy objective.

For each \(A\), let \(C=A+\mathbf1\bmod r\), incrementing **every** coordinate. Choose one clause in sheet \((A,C)\). The unordered symbol pairs \(\{A_i,A_i+1\}\) determine \(A_i\) uniquely for \(r\ge3\), so distinct \(A\)'s give different packet types. Every coordinate differs, hence every packet of this type has one slot for each of its \(L\) orientation classes. Use three packets, each containing just one of the designated clause's incidences in class \((A,C)\). Every other class spends three of its dummy slots, which are available by the gap above. Fill all other slots normally. This construction has exactly \(q\) designated clauses, each in its own set of three packets.

For every active \(t\), its coordinate \(i\) separates the row from the **only** column in each of these packets. Thus there is no local column bit in the designated row's form, even at a noninteger lift. That row has only targeted modes. After summing the three Boolean row bits the clause is \(1-\prod_j(1-s_j)\), with zero constant coefficient. A potentially nonzero tuple has to assign a positive exponent to a mode in at least one of these three packets. No mode can serve two designated clauses. It follows that:

- Within any group, the child is zero unless the tuple hits all \(q/r\) designated clauses in that group. This includes the zero-mode child at every lift.
- In the product of all group children, at least \(q\) **distinct** mode variables must be active, and the total mode weight must be at least \(q\). These bounds hold at the full precision.
- At the integer center the crossing coefficients themselves vanish. A positive target exponent gives zero there, and its absence forces the clause's zero constant coefficient. All group children vanish.

The number \(q=64^a\) grows with the input. Consequently any fixed-support cutoff that keeps the other reconstruction rules and discards all larger-support tuples returns zero samples on the entire sufficiently large family, although its exact parent counts are positive. The full manuscript allows larger supports. Combining its reconstruction with the parent reduction locates #P-hardness in the *collection of sampled sums with these surviving terms*. Complexity of a single surviving term is a separate question. [Precision, weighted budget and recursive sum](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L338-L367) · [Source modes and term budget](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L414-L472) · [Child product](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L500-L529)

## 3. Why the number of modes alone gives no runtime lower bound

At a nonzero binary-coordinate lift \(\zeta\), write \(T=t+2L\zeta\) and \(i=v_2(t)\). Consider the tile containing the real column in a designated packet. Its position equals the real row position \(x\). The leading mode coefficient, with \(b=0\), is
\[
 c_x=\frac{\mathcal C(T)}{\mathcal C'(0)(T-y_0+x)},\qquad
 y_0=x\bmod 2^{i+1}.
\]
The numerator divided by \(\mathcal C'(0)\) has valuation \(a+1\), since \(\zeta\) is a unit and the other local factors are units. The denominator has valuation \(i\). Hence \(v_2(c_x)=a+1-i\).

Keep only this leading mode on each of the three designated ports. Each nonempty subset of ports gives one distinct squarefree monomial with coefficient equal, up to sign, to the product of its selected \(c_x\)'s. For the product of the \(q\) clauses this gives \(7^q\) distinct monomials nonzero even at the requested precision: each valuation is at most \(3q(a+1-i)<p_t\), since \(M\ge q\) and \(p_t>8M(a+1)\). This count applies **before** contracting the rest of the network. After summing each singleton's geometric series the row simply reads \(W_0(T)X\); here the subscript denotes slot difference zero. The whole product of designated clauses then has an \(O(q)\)-factor description. Its expanded monomial count cannot, by itself, bound the running time of a more efficient method.

## Exact replay

The finite controls intentionally use reduced parameters. The preceding constructions use radix 64 and the manuscript's full asymptotic schedule. The 400-clause instances would enter the direct-summation fallback under the unmodified small-size parameters.

| Control | Result |
| --- | --- |
| Original saved 400-clause, 600-variable instance | Positive 537-bit parent count. All six coordinate-compatible nonzero shifts killed every group child. Both groups contained at least four clauses with all three inputs zero at each shift. |
| 100 disjoint \(K_4\)'s, same clause and variable counts | Parent count \(41^{100}\), 536 bits. The same greedy rule again killed every group at every tested shift. |
| 729 copies of the \(K_{3,3}\) CNF | Positive 5,869-bit parent count \(265^{729}\). The construction produced 27 designated clauses, 81 singleton packets and nine designated clauses per group at each of three coordinates. |

For each 400-clause input, a second implementation enumerated conditional collision contributions and checked the minimizing choice at **all 2,200 vertex assignments**. For the replicated control the generator checked all 24,057 greedy assignments, verified the singleton packets and tested 1,134 exact rational leading-mode valuations. A separate replay at a noninteger quadratic lift checked 112 geometric resummations, 896 raw Boolean clause evaluations and 784 nonconstant coefficients. It uses an auxiliary extension to test the identity; the proof covers each binary-coordinate lift in the manuscript's ring.

With Python 3.10 or later, unpack the companion archive and run:

~~~sh
python3 adverse_packing.py
python3 singleton_check.py
~~~

The archive contains the original DIMACS input, its assigned labels and slot-by-slot packing, both replay scripts, and their outputs. A positive lower bound against **every** packing for an individual noninteger, nonzero-mode child remains unestablished. No time lower bound or conclusion about ETH follows from the vanishing results. Manuscript references are pinned to commit **4eaee87548250b2682affda7d05d947c05554bae**.
