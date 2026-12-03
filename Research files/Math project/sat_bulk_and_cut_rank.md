# Summing the SAT witness in bulk, and a sharp limit on separation across groups

**Two results.** The exponential collection of nonzero products in the previous witness can be summed in bulk. In fact one can compute the *entire* sampled contraction on that family faster than the previous term count, with all mode choices included. There is also a sharp obstruction to one generalization: at a noninteger lift of any odd center, the **open packet kernel**, viewed as a table across any balanced cut of the 64 groups, has separable rank \(2^{\Theta(M/\sqrt u)}\) for every labeling produced by the manuscript's conditional-expectation packing. The upper bound comes from its modes. The lower bound permits arbitrary functions on either side of the cut. A variant retains this rank after including the old SAT tensors.

These statements measure different things. The first concerns a closed scalar on a particular family of labeled inputs. The second measures the size of an exact separated representation of a table with its bits still free. A high-rank table can have a compact arithmetic circuit and an easy contraction with particular data. [Previous total-cost proof](https://chatgpt.com/library?file_id=libfile_75021db77a9081918de1ee2507e4b06f&account_id=personal) · [Open kernel and row interpolation](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L176-L204) · [Separated mode expansion](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L386-L479)

## 1. Bulk contraction of the previously certified products

Use the previous construction at \(t=-1\). In each active packet, \(k\) positive clause rows must each take one crossing mode from the even tile. Exactly \(k\) distinct indices are chosen from \(\mathcal B=\{2,4,\ldots,4k\}\). All other exponents are zero. The source bits in that tile are \(X_j\), with \(j\) the index within the tile. Put \(L_b(X)=\sum_j j^bX_j\), and let \(c_{xb}\) be the source's crossing coefficient for target row \(x\) and mode index \(b\). Conditional on the Boolean column bits, the sum over *all* allowed choices in that packet is
\[
 H(X)=\sum_{\pi:\,[k]\hookrightarrow\mathcal B}
                \prod_{x=1}^k c_{x,\pi(x)} L_{\pi(x)}(X).
\]
Indeed extracting a squarefree \(k\)-mode coefficient assigns the chosen indices bijectively to the \(k\) rows. The unary all-ones rows cancel exactly. No other row can use a selected mode. Every combination of packet choices in this subfamily fits the original precision budget.

For each assignment to its source bits, initialize \(d[\varnothing]=1\) and all other entries zero. When processing \(b\), retain the old table and add \(d[S]c_{xb}L_b(X)\) to entry \(S\cup\{x\}\) for every \(x\notin S\), always reading the previous table. The final entry \(d[[k]]\) is \(H(X)\). This takes \(O(k^2 2^k)\) ring operations per source assignment, using \(2^k\) table entries. It is the ordinary injection or rectangular-permanent dynamic program applied to these particular coefficients.

Replace the source-side factors in each active packet by \(H(X)\), remove its consumed target rows, and retain all other local factors as specified. All dependence on the global choice of mode indices has been eliminated. The remaining Boolean sum still respects equality constraints across packets and is contracted once. In the 512-variable control this remaining elimination had maximum output scope seven. The resulting integer-extension residue is the exact subtotal of \(20^{32}\) complete products modulo \(2^{3072}\). At the noninteger lift \(U\) it has valuation **1,056**. The unrestricted sample, computed separately with every crossing restored, has valuation **124**. These are two different scalars. [Crossing coefficients and source powers](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L414-L445) · [Child coefficient identity](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L484-L529)

## 2. The complete sample also splits on the previous mixed hard family

Previous notation: \(a=2u,\ L=2^a,\ q=64^a=L^6\). There are \(q^2\) sheets indexed by full labels \((A,C)\). In a sheet, all clause rows have label \(A\), all private unaries and cubic variable rows have label \(\phi(A)\), and all columns have label \(C\). The permutation \(\phi\) changes coordinate zero only. Let \(s_0\) be the base cubic CNF size, \(B=\Theta(s_0)\) the number of private units per sheet, and \(s=q^2(s_0+2B)\) the mixed input size.

To each sheet associate the signature
\[
 \bigl(\{A_i,C_i\}\bigr)_{1\le i<a}.
\]
Every port of the sheet has this same signature, whether its row label is \(A\) or \(\phi(A)\). A packet fixes these unordered pairs, so it cannot couple two different signatures at **any** value of \(T\). This partitions the full deformed network, prior to mode expansion and without inspecting the values of the clauses. A signature contains at most \(64^2\,2^{a-1}\) sheets. In each sheet the number of equality-column bits is \(O(B+s_0)\).

For each signature, enumerate its equality bits once, evaluate the row forms using the complete Cauchy kernel, and contract each bounded-degree old row on its own ports. Multiply the independent answers. For all polynomially many scheduled root samples, the total bit cost is bounded by
\[
 \operatorname{poly}(s)\,2^{O(64^2 L(B+s_0))}
       =\operatorname{poly}(s)\,2^{O(s/L^{11})}.
\]
The algorithm uses polynomial space by streaming assignments. This is an upper bound for the *full sampled scalars*, including both the unit and cubic components, at the prescribed precision. Since \(L=\Theta(s^{2/131072})\), its exponent is \(O(s^{1-11/65536})=o(s/\sqrt{\log s})\) asymptotically. The improvement is family-specific and the exponent difference is small. At the undeformed origin, the even simpler identity \(F(0)=Z(G)^{q^2}\) was already known.

For the previous unit packet ordering, an additional partition uses \(\lfloor j/L\rfloor\) for the within-sheet copy index \(j\). A pair of packets consumes exactly \(L/2^{a'}\) successive copies of each used role and class, with \(a'\) the number of unequal coordinates. This divides \(L\). The clause and unary ends of an equality have the same copy index. Thus each unit sector contains at most \(64^2 2^{a-1}L\) variables even when \(B\) is much larger. The code checks both partitions against the actual slots.

The labeled sheets in this construction are disjoint in the original CNF. For a connected parent, its original endpoints share each edge's real packet, so its vertices remain connected through packet vertices in the full unsimplified network. The sheet argument alone gives no analogous overall speedup for arbitrary connected inputs. [Packet orientation and common real slots](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L114-L171) · [Direct formula for the full sample](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L185-L204)

## 3. A rank lower bound that allows arbitrary separated functions

At an active root with \(\ell=1\), work over \(R=\mathcal O/(2^{p_t})\), the manuscript's unramified coefficient ring. Choose any odd active center \(t\) and any nonzero binary-coordinate lift \(\zeta\); write \(T=t+2L\zeta\). Split the 64 symbols in coordinate zero into two sets of size 32. Assign every row bit and column bit to the side containing its vertex's symbol. The **open kernel** is the table
\[
 \mathcal K(Y,X)=\prod_{\text{row slots }x}
             l_{Y_x}\!\left(\sum_y W_{xy}(T)X_y\right).
\]
Its separable rank across this cut is the least \(h\) such that \(\mathcal K=\sum_{\nu=1}^h f_\nu(\text{left bits})g_\nu(\text{right bits})\) over \(R\). Both functions may be arbitrary. This definition keeps the bits open and has no restrictions on how either function is evaluated.

**Theorem.** At sufficiently large active roots using the source's conditional-expectation labeling and its packet bounds,
\[
             \operatorname{rank}_{\rm sep}(\mathcal K)=2^{\Theta(M/\sqrt u)}
\]
for every such balanced symbol cut. For the lower bound the only packing hypotheses needed below are the edge-load second-moment bound, at most \(3M/L\) packets, and the orientation/common-slot rule. A packing that satisfies only the three conclusions of the packing lemma need not satisfy the second-moment hypothesis. The upper bound follows before summing over Boolean bits: each retained mode tuple already factors by group, and hence by either union of groups. [Source ring and valuation](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L10-L55) · [Load objective](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L129-L152) · [Coefficient divisibility and tuple count](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L444-L479)

### Finding many short windows of real slots

Put \(q=64^a\). Exactly \(q^2/4\) ordered full-label classes have row on the left and column on the right. Their total load is at least \(M/4-\sqrt{q^2\,2M\Delta}\ge M/4-M/q\), by Cauchy–Schwarz and \(M\ge2q^4\Delta\). In particular there are at least \(M/5\) such **real** slots for sufficiently large \(s\). Discard packets with fewer than \(L/32\) such slots; at most \(3M/32\) of the counted slots are lost. Choose \(P=\lfloor M/(32L)\rfloor\) of the remaining packets.

Set \(k=\lfloor L/(256\sqrt u)\rfloor\). Partition the slot interval in each chosen packet into windows of length at most \(256k\). For sufficiently large parameters there are at most \(2L/(256k)\) windows. If each held fewer than \(2k-1\) desired slots their total would be less than \(L/32\). Choose \(2k-1\) real row positions in one window and choose \(k\) real column positions there, for instance from those same slots. Their row labels are left and their column labels right. The within-packet orientation puts all these positions at the same parity. Pin all other columns to zero.

### Recovering all Boolean monomials without ever repeating a row

In one packet write \(\eta=\mathcal C(T)/\mathcal C'(0)\). Its valuation is \(a+1\) because \(\zeta\) is a unit: at \(t\) the derivative ratio is an odd rational and the remaining local factors have the form \(1+2L\zeta/(t-v)\), which are units. For the \(k\) chosen columns \(y_j\) define
\[
 D(v)=\prod_{j=1}^k(T+v-y_j),\qquad
 h(v)=\sum_{j=1}^k X_j\!\!\prod_{\ell\ne j}(T+v-y_\ell).
\]
If \(s_x=\sum_j W_{x,y_j}(T)X_j\), then \(h(x)=D(x)s_x/\eta\), and \(h\) has degree at most \(k-1\). At \(v=y_j-T\) one has
\[
 h(y_j-T)=X_j\prod_{\ell\ne j}(y_j-y_\ell).
\]
Products \(\prod_{x\in A}s_x\) for **distinct** selected rows are available by fixing those \(Y_x=1\) and summing all other \(Y\)'s. The identity \(l_0+l_1=1\) holds exactly. These operations, and column pinning, are linear maps applied separately on the two sides of the cut.

For a subset of \(d\le k\) columns, expand its product of \(h(y_j-T)\)'s by Lagrange interpolation one argument at a time. At each step use any \(k\) row nodes not yet used by that branch of the expansion. The pool has \(2k-1\) nodes, so even the \(k\)-th step has enough. This produces only moments with distinct rows. The choice of nodes can depend on earlier node indices, but is independent of the bit pattern \(X\).

Control the powers of two *before* reducing to \(R\). For a row or column index \(v\) in a window of width \(w\le256k\), the valuation of any product of distinct-index differences from \(v\) is at most \(w\). On the two sides of \(v\) the absolute differences divide the corresponding factorial products, and the two lengths sum to at most \(w\). One interpolation step divides by one Lagrange denominator, one column normalization product, and \(\eta\). Its valuation loss is at most \(a+1+512k\). All numerator factors are integral. The identities can thus be formed in the fraction field and multiplied by a common power of two to give **integral** row operations.

Perform this in every selected packet and take products. With \(K=Pk=\Omega(M/\sqrt u)\), all \(2^K\) right-side Boolean monomials can be recovered, multiplied by the same \(2^E\), where
\[
 E=Pk(a+1+512k)<p_t.
\]
Indeed for odd \(t\) the source gives \(p_t>8M(a+1)+24ML/u\), and the definitions of \(P,k\) leave ample room. All variables outside the selected windows have been fixed or summed. The Boolean monomial evaluation matrix on \(K\) bits is unitriangular under subset order. Its inverse over the integers recovers every pattern indicator by inclusion–exclusion. We have constructed integral maps \(U,V\) with
\[
                   U\mathcal K V=2^E I_{2^K}\pmod{2^{p_t}} .
\]

The scaled identity still needs \(2^K\) separated summands. If it factored through a smaller dimension, lift both factors to \(\mathcal O\). Their product divided by \(2^E\) would equal the identity modulo two because \(p_t>E\). This matrix has full rank over the fraction field, contradicting the inner dimension. This step avoids drawing conclusions from a determinant that can vanish at the requested precision. [Interpolation precision](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L250-L269)

## 4. The obstruction can persist after the original SAT tensors are included

For an explicit ordinary SAT example, keep the earlier mixed family and labeling. Make every private unit clause negative, and allocate packets in same-type pairs, one holding only clause ends and one only all-ones unary ends. Every ordered class contains \(B\) ends of each role in the unit component, so this is a legal pairing with the original greedy labels and rounding. Retain the separate all-negative cubic sector. Each unit still has one satisfying assignment, so the family of parent counts remains #P-hard by the previous reduction.

Take an odd center and a **noninteger** binary lift, whose residue lies outside \(\mathbb F_2\). A constant fraction of the unit packets are full unary packets crossing the chosen balanced cut. Use the lower-bound construction in those packets. The Boolean bit of a selected equality column appears once in a unary packet and once in a clause-only packet. Its clause occurrence is on the same column vertex, hence the same side, and can be tied to the selected right bit by choosing a column assignment consistent with equality. Its second occurrence does not enter another selected moment. Set other unit columns to zero, keep clause rows fixed at zero, and sum unnecessary unary row bits. Set all cubic row and column bits to zero; its all-negative clauses and equalities then have weight one. The selected monomial data are multiplied by a common column weight \(G(X)=\prod_{\rm unit\ clauses}(1-s_x)\).

This weight cannot hide the patterns at the working precision. When the center shift does not land on a real bit set to one, \(s_x\equiv0\bmod2\), so the factor is a unit. Otherwise put \(c_t=\mathcal C'(t)/\mathcal C'(0)\). The shifted entry is \(c_t(1+2\zeta)\bmod4\): only the grid difference of absolute value \(L\) contributes at order one in the corresponding unit product. Every other real column in that packet differs from the real shifted column by less than \(L\), so its off-shift contribution is divisible by four. Consequently
\[
 (1-s_x)/2\equiv(1-c_t)/2-c_t\zeta \pmod2,
\]
which is nonzero since the first residue is in \(\mathbb F_2\) and \(\bar\zeta\notin\mathbb F_2\). Thus \(v_2(G(X))\le N\), where \(N\le M\) is the unit-clause count. Right-side scaling by \(2^N/G(X)\) is integral for each bit pattern. The decoder with this extra loss still has \(E+N<p_t\). The old-tensor-weighted, pre-summation SAT table therefore has the same exponential cut-rank scale on this legal packing. The complete scalar on this variant also obeys the sector upper bound in Section 2.

The universal quantifier in Section 3 applies to the **open kernel** under the stated packing hypotheses. This weighted SAT construction establishes existence for a specified family and layout. Neither result proves a general lower bound on computing a single scalar. A circuit can reuse intermediate expressions and a contraction order can use several different cuts.

## Exact checks

The archive includes scripts, saved residues and their hashes. Ring coefficients in the bulk results are hexadecimal integers in ascending powers of \(U\). The field polynomial is \(U^{28}+U^3+1\); the scripts check its irreducibility modulo two. The small numerical layouts use reduced parameters. The proofs above use the manuscript parameters.

| Check | Exact result |
| --- | --- |
| Original 64-unit control, 256 certified terms | Dynamic subtotal agrees with explicit evaluation of all 256 at 220 bits. At 520 bits its valuation is 70 and the unrestricted unit sample has valuation 30. |
| Small mixed control, same noninteger lift | Selected mixed subtotal has valuation 82. Complete mixed sample has valuation 42. Independent contraction with the cubic rows expanded directly agrees at 96 bits. |
| 512-unit control | Bulk subtotal over \(20^{32}=429496729600000000000000000000000000000000\) choices has valuation 1,056. Full unit sample has valuation 124, both computed modulo \(2^{3072}\). |
| Open interface with four source bits | All 16 independent patterns survive at 24-bit precision. The 16 Smith valuations range from 0 to 23. Explicit interpolation also reconstructed every monomial. |
| Weighted three-bit SAT interface | Smith valuations \(0,6,8,12,13,14,18,19\). All eight patterns survive at 20-bit precision. The local unit-clause bound was checked on 16,384 row, shift and assignment combinations. |

From the unpacked directory use Python 3.11 or later and the package **python-flint** for the bulk computations. Run the following commands separately:

~~~sh
python3 decoder.py
python3 weighted.py
python3 bulk.py small
python3 bulk.py large
python3 validate.py
~~~

The manuscript source is pinned to commit **4eaee87548250b2682affda7d05d947c05554bae**. The results identify an algorithm that saves work on the witness and a class of representations that cannot yield a worst-case improvement on their own. The optimal time for exact counting and the full ETH claim remain outside these conclusions.
