# A hard single child in the ETH manuscript's recursion

**Result.** There is a deterministic choice of the manuscript's packing and interpolation conventions for which computing a *specified first child* is #P-hard. The group is always the first symbol, the center is always \(t=-1\), and every mode exponent is zero. At the center one child value suffices to recover a cubic spin partition function known to be #P-hard. If the interpolation list omits the center, polynomially many noninteger evaluations of the same group and zero-mode child suffice. A different deterministic packing makes the center child easy on the **same parent formulas**. These are existential results about the allowed implementations.

The previous audit located hardness in a collection of root samples from the decorated edge-cover family. This construction changes the input family to isolate hardness in one child. Each parent clause uses three private variables, so the satisfying-assignment count of a parent with \(P\) clauses is simply \(7^P\). This also shows why child hardness gives no lower bound for solving these parent formulas. [Previous audit](https://chatgpt.com/library?file_id=libfile_efde1fa06a1c8191903f19fdb67ce48e&account_id=personal)

## 1. The scalar at the chosen center

Use the manuscript's standard CNF encoding, with all original clause and variable vertices on the row side. Every variable occurs once. Each of the three branches of a clause therefore consists of a clause port and a unary row tensor \((1,1)\) incident to opposite ports of a binary equality column. A positive clause has Boolean table OR. A clause with three negative literals has Boolean table \(1-Y_1Y_2Y_3\). [CNF encoding](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L65-L98)

Take the active center \(t=-1\), lift \(\zeta=0\), and group \(g=0\), using zero-based symbols. Since \(v_2(-1)=0\), the grouping coordinate is bit zero. In a packet of length \(L\), the only surviving kernel entry in row \(x\) is at column \(x-1\), when \(x>0\). Its value is exactly \(-1\), since \(\mathcal C'(-1)/\mathcal C'(0)=-1\) by reflection of the grid \([-L,L-1]\). The surviving column always belongs to the row's group. Set every mode exponent to zero. The packet tensor is the product of the local row interpolation factors, and each equality column identifies its two bits. After summing the row variables:

| Old vertex | Contribution |
| --- | --- |
| Unary row | \(1\) |
| Positive clause row | \(f(x_1,x_2,x_3)=1-\prod_i(1+x_i)\) |
| All-negative clause row | \(1+x_1x_2x_3\) |

Here \(x_i\) is the Boolean bit from the preceding column slot, with zero substituted if the row has no predecessor. In particular \(f\) has symmetric entries \((0,-1,-3,-7)\). This derivation evaluates the literal child tensor, including its packet vertices. [Grid kernel and row interpolation](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L176-L204) · [Locality and child definition](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L386-L406) · [Zero-mode coefficient and product](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L484-L529)

## 2. The cubic problem encoded in that child

For a cubic host \(H\), let \(Z_f(H)\) sum over one bit per edge and multiply \(f\) over its vertices. Write \(f=(1,1)^{\otimes 3}-(1,2)^{\otimes 3}\). Expanding each vertex yields two spins with vertex activities \(1,-1\) and edge interaction \(\left(\begin{smallmatrix}2&3\\3&5\end{smallmatrix}\right)\), the Gram matrix of these two vectors. Place a factor \(-1\) at every edge end with spin one. Cubicity restores the vertex activity and the resulting matrix is \(\left(\begin{smallmatrix}2&-3\\-3&5\end{smallmatrix}\right)\). Normalize by \(-3\) to obtain the edge signature \([-2/3,1,-5/3]\). Its diagonal product is \(10/9\). Every tractable case of the general cubic dichotomy requires the diagonal product to be \(0\), \(1\), or \(-1\). Computing \(Z_f(H)\) is therefore #P-hard under the reductions of that theorem, with an explicit known scale \((-3)^{|E(H)|}\) between the partition functions. Our reduction from \(Z_f\) to the center child uses **one** query. [Kowalczyk and Cai, Theorem 1.1](https://doi.org/10.4230/LIPIcs.STACS.2010.2482)

## 3. A packing attained by greedy conditional expectation

Let \(n=|V(H)|\), which is even. Choose \(P=2^k\) parent clauses, \(s=4P\), and \(M=6P\) contraction edges. Take \(k=2\lceil\log_2(n+2)\rceil+O(1)\) for sufficiently large \(n\). At the root set \(u=\lfloor\lceil\log_2s\rceil/131072\rfloor,\ a=2u,\ L=2^a,\ r=64,\ q=r^a,\ B=P/q^2\). Then \(B\) is an integer multiple of \(L\) and \(B\ge n/2\), since \(q^2=2^{24u}\). The source's active-call conditions hold asymptotically. Finite smaller sizes can be handled directly. All arrays in the reduction have polynomial size. [Parameter bounds](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L76-L112)

Index the clauses by \((A,C,j)\), where \(A,C\) range over \(q\) full labels and \(0\le j<B\). Interpret full labels as base-\(r\) strings with coordinate zero least significant. Initially label the clause row \(A\), its three unary rows \(\phi(A)\), and its three equality columns \(C\). The permutation \(\phi\) increments only coordinate zero cyclically. Give the three branches layer indices \(0,1,2\). The final rearrangement below preserves the label of every endpoint of each numbered incidence. Some selected clauses acquire a mixture of column labels.

These assignments can be made by **minimizing the manuscript's conditional-expectation objective at every step**. The objective differs by a constant from the sum of squared label-pair loads.

1. Assign all clause rows in batches containing one of each full label. Previously assigned clauses share no column. Among labels having the smallest assigned row-port load, any is a minimizer. Every completed batch restores equal loads.
2. Assign the unary rows in batches containing one of each \(\phi(A)\). For a new unary, encounters with already labeled rows in different columns contribute in proportion to label load. Its one shared-column neighbor, the clause row, adds a nonnegative penalty for matching that neighbor's label. The plan picks a least-loaded label and avoids that match. This also follows directly by counting ordered edge-pair agreements: a distinct pair of unsampled columns agrees with probability \(1/q\), and a shared column agrees with probability one.
3. Assign the columns in batches with fixed row-label pair \(A,\phi(A)\), giving each column label once per batch. If \(N_{b,c}\) counts already assigned incidences of label pair \((b,c)\), the candidate-dependent cost is proportional to \(N_{A,c}+N_{\phi(A),c}\). Unassigned columns contribute the same for every candidate. Each fresh column label minimizes this sum until the batch finishes, at which point both affected rows of the load array are flat again.

At completion every label pair has exactly \(6B\) incidences. In each of the three layers it has \(2B\). Apply the source's packet orientation rule separately in each layer, using the identical ordering in all three. This is an allowed partition of the common class size \(6B\), already a multiple of \(L\). When a coordinate pair differs, put its smaller symbol on the row side at bit one. In each class order the incidence ends by private-variable identifiers, with clause ends first, except in class \((2,0)\) where unary ends come first. In particular, the two classes of a packet whose full labels differ *only* at coordinate zero occupy alternating odd and even positions in stream order. The symbol convention is fixed across packets. [Packing and the derandomization objective](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L114-L171)

## 4. Routing any cubic host

Write \(A=0,\ U=1,\ V=2\) as full labels, with all higher coordinates zero. In each layer select \(n/2\) equality columns of label \(A\) whose original clause has label \(U\), taking the first \(n/2\) indices \(j\). Each column has a clause incidence in class \((U,A)\) and a unary incidence in \((V,A)\). Both lie in even slots. In the matching odd slots directly above them at \(x=y+1\) are the clause ends in \((A,U)\) and \((A,V)\) with the same indices \(j\). This follows from the within-class ordering just specified. The two packet types have no other differing coordinates.

Across three layers this selects \(3n/2\) columns and \(n\) clause vertices, each with three selected ports. Each selected column bit is used by exactly two selected rows' ports and no other port. Associate the columns with host edges. For the column representing \(\{v,w\}\), assign its two succeeding original clause ports to host clause vertices \(v,w\). Equivalently, repartition the \(3n\) numbered private-variable branches among the selected clause vertices. Cubicity gives exactly three per clause. Loops use two separate ports. The parents are still ordinary three-literal clauses on distinct, globally private variables.

All reassigned clause rows have full label \(A\). Every individual numbered branch keeps its old column, unary, and row-end label. The greedy proof and the slot order therefore still hold on the completed input. Numbered private variables can carry their template indices, so one deterministic packer can recover the template and run the same tie choices and sort on every promised input. Its choices use the numbered root tensors. The host is encoded in the grouping of the numbered variables into clauses. Off the promise one can test the template preconditions and fall back to any of the manuscript's greedy choices. This gives a fixed rule, as well as an explicit legal packing certificate.

Give the selected clauses all positive literals and every remaining clause all negative literals. The selected factors inside child \(g=0\) now contract to exactly \(Z_f(H)\).

## 5. Removing the background using ordinary integer division

The three identical packet layers are important. Every unselected clause in the child reads either three copies of the same local slot pattern or three missing predecessors. For real predecessors, its three bits belong to one triple of corresponding equality columns. Each triple can feed at most two clause factors, since a column has two incidence ends and each slot feeds at most one succeeding row. The three-port rearrangement changed only selected clause vertices, and the planted triples of columns are exhausted by their hosts. All other triples contribute independently. Their scalar is obtained by enumerating eight assignments per triple, including any unused bits. Missing inputs and rows whose factors are constant are handled directly. The product \(B_{\rm rest}\) is a positive integer, since every unselected factor is \(1+x_1x_2x_3\). Thus
\[
              Z_{0,\mathbf 0}(-1)=B_{\rm rest}\,Z_f(H).
\]

There are at most \(M\) equality bits and at most \(M\) clause factors. Each has absolute value at most 7 after the row sum, giving absolute value at most \(2^M7^M<2^{4M}\). The source requests \(p_{-1}=p+8\lceil3M/u\rceil L+8M(a+1)>4M+1\) bits. The signed integer is recovered uniquely from the residue. Ordinary exact division by \(B_{\rm rest}\) works even when the background is even. For the smallest replay this divisor is 4,608. [Precision schedule](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L250-L269)

## 6. Dependence on choices and extensions to noninteger samples

**A second legal packing on the identical named CNF.** Keep each clause's three branches aligned in three copies of the packing, using a fresh template ordering of its private variables. The formulas obtained before and after the selected ports were repartitioned are isomorphic by a permutation of private branches that fixes every clause and its signs. Transport the aligned packing under this isomorphism to the original named input. Its greedy choices are still minimizers. Every clause in the chosen child then sees at most one triple of equality bits. The complete scalar is computable with eight assignments per triple. In particular, on the baseline selected pairs the two clauses are joined by three parallel bits and each pair contributes \(0^2+3(-1)^2+3(-3)^2+(-7)^2=79\). Hardness therefore depends on which allowed packing is used.

**If all available lifts are noninteger.** Fix \(t=-1\), \(g=0\), and zero exponents. At lift \(z\), the zero-mode coefficient uses only same-group row forms. Each kernel entry expanded at \(t+2Lz\) has its degree-\(j\) coefficient divisible by \(2^j\). Indeed its factors, after removing the center unit, are \(1+2Lz/(t-q')\), with one optional leading \(2Lz/(t-d)\) for an off-shift entry. Each linear coefficient is even because \(0<|t-q'|<2L\). Sums, products and the two Boolean row interpolation factors preserve the divisibility. The *child scalar itself* is therefore a polynomial of degree at most \(p_{-1}-1\) modulo \(2^{p_{-1}}\).

The parent schedules \(D+1=M(2L-1)+1\) distinct lifts. At most two are rational integers. Since \(p_{-1}=O(ML/u+Ma)=o(ML)\) along these roots, there are at least \(p_{-1}\) noninteger lifts for all sufficiently large sizes. Their pairwise differences are units, so interpolation from any \(p_{-1}\) values of this single group/mode recovers its center residue. This is a polynomial-query reduction; one specified noninteger lift remains open. If a legal schedule includes lift zero, the center reduction above requires only one child value. [Interpolation schedule](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L337-L368)

## Checks and scope

The code uses smaller radices and packet lengths to check cases exhaustively. The parameter and routing arguments above cover the manuscript's radix 64 at asymptotically active sizes.

| Cubic host | Independently computed \(Z_f\) |
| --- | ---: |
| \(K_4\) | 6,185 |
| \(K_{3,3}\) | 486,565 |
| Triangular prism | 486,511 |
| Petersen graph | 3,009,926,518 |
| Two vertices each carrying a loop and joined by an edge | 73 |

In the 18-clause \(K_4\) control, direct elimination on the *raw packet tensors* gives **28,500,480**. The aligned packing on the identical named formula gives **28,758,528**. All 126 label choices in **each** packing attain the minimum of the independently enumerated conditional objective. At 27-bit precision, interpolation from 27 noninteger points in an extension with 512 residue elements recovers the first scalar, with direct checks at six further points. The positive parent count is \(7^{18}\) under either packing. These are finite checks, separate from the proof of hardness.

To replay with Python 3.11 or later, unpack the archive and run the two commands below. Both programs use the standard library and write their results next to the scripts.

~~~sh
python3 single_child.py
python3 field_replay.py
~~~

The theorem concerns a uniform polynomial evaluator across permitted children, or the one deterministic routing rule exhibited here. It gives no lower bound against the manuscript's subexponential runtime. A packing-independent obstruction on the previous decorated family and hardness at a single prescribed noninteger lift both remain open. The manuscript links use commit **4eaee87548250b2682affda7d05d947c05554bae**.
