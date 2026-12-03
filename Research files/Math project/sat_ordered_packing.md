# Following a connected SAT graph through greedy packet packing

The previous shortcut summed complete deformed root samples on replicated inputs by separating the copies. Here a legal packing gives an exact contraction algorithm for connected inputs with a supplied order of small cutwidth. The input may have arbitrary clause signs. The result applies at every scheduled root sample, with all interactions present. Packing is a choice in the manuscript. Changing it generally changes a nonzero-parameter sample. Every choice still has the same ordinary count at the origin.

## Width of the packed network

Let \(G\) be the original bipartite Boolean tensor network, with \(M\) edges and actual maximum degree \(\delta\), and give its vertices an order \(\pi\). Its width \(w\) is the largest number of edges joining a prefix of that order to the remaining vertices. In the manuscript's root packing write \(q=r^a\), \(D=q^2\), and \(L=2^a\). A *class* is one of the \(D\) ordered pairs of full vertex labels. Run the manuscript's conditional-expectation greedy algorithm in the order \(\pi\). Ties can be settled arbitrarily.

**Theorem.** There is a polynomial-time choice of slots under those very labels, following the manuscript's orientation rule and common padding, such that the complete packed network admits an order with binary-wire width at most

\[
W=5w+2\sqrt{2DM\delta}+2DL+\delta.
\]

The original vertex order is preserved. The claim covers all root samples, with every original row and column constraint retained. The construction makes no assumption on their truth tables. The matching elementary lower bound for any packing and any extension of \(\pi\) is \(w\). If the original order is also optimized, the minimum original cutwidth is a lower bound on the packed cutwidth.

The complete packed network used here has a vertex for every old row or column tensor and one for each packet. Each real slot gives two binary wires, one to each of its original endpoints. At a packet its tensor value on the incident bits is the product of all its row interpolation factors. Summing this network gives exactly the sampled scalar in the source. Evaluating a specified entry of this packet tensor takes polynomial time in the size and arithmetic precision. [Greedy objective and packet construction](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L114-L171) · [Cauchy kernel and contraction](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L176-L204)

### 1. Class balance holds throughout the labeling

At a prefix of the labeling order, let \(I\) count edges whose endpoints have both been exposed and \(J\) count edges with exactly one endpoint exposed. Then \(J\le w\). Write \(N_\gamma\) for the number of the \(I\) internal edges assigned class \(\gamma\). If the remaining vertex labels were drawn uniformly and independently, let \(\mu_\gamma\) denote the conditional expected *final* class load. Initially the expected sum of squared deviations of final loads from \(M/D\) is at most \(2M\delta\), by the source's pair-of-edges argument using the actual maximum degree. Every greedy step weakly decreases that conditional expectation. Jensen's inequality gives, at **every prefix**,

\[
\sum_\gamma(\mu_\gamma-M/D)^2\le 2M\delta.
\]

The completely unexposed edges are uniform over classes. The crossing edges contribute a nonnegative vector \(C\) with total mass \(J\). Therefore \(\mu_\gamma=N_\gamma+C_\gamma+(M-I-J)/D\). Cauchy–Schwarz and \(\sum_\gamma|C_\gamma-J/D|\le2J\) give

\[
\sum_\gamma|N_\gamma-I/D|\le \sqrt{2DM\delta}+2J. \tag{1}
\]

An arbitrary labeling balanced only at its final step need not have this prefix property.

### 2. Sorting each class turns the balance into a layout

Sort the real edges in each class by the position of their *later* endpoint in \(\pi\). Put the padding after them. Within each unordered packet type consume the sorted classes in order. A packet whose labels disagree in \(a'\) coordinates draws \(L/2^{a'}\) consecutive slots from each compatible ordered class. This ordering leaves the slot-bit convention unchanged. At a prefix of \(\pi\), the first \(N_\gamma\) real entries in class \(\gamma\) are exactly its internal edges.

To bound the boundary at that prefix, provisionally mark processed all packets through the first \(b=L\lfloor I/(DL)\rfloor\) slots of each class. This is a collection of whole packets because \(b\) is a multiple of \(L\). Relative to an ideal marking that includes exactly the internal edges, the number of real slots on the wrong side is at most
\[
\sum_\gamma |N_\gamma-b|
   \ \le\ \sqrt{2DM\delta}+2J+DL.
\]
Clipping to a class's real length can only decrease the mismatch. The ideal marking gives \(J\) crossing wires, one for each original crossing edge. Each misplaced real slot changes the boundary size by at most two. Thus the provisional marking has at most \(5J+2\sqrt{2DM\delta}+2DL\) crossing wires.

A single actual order achieves this bound, up to \(\delta\), at all times. For a packet with \(m\) real slots, let \(d\) of its \(2m\) incident old endpoints lie in the current prefix, counted with multiplicity. An unprocessed packet contributes \(d\) open wires. A processed one contributes \(2m-d\). Place it immediately after its \(m\)-th old endpoint, the lower median. Ignore empty packets. At each completed old-vertex step the contribution is exactly \(\min(d,2m-d)\) for each packet, hence at most the total for any provisional marking. When the next old vertex arrives it can add at most \(\delta\) wires. Inserting all packets whose median just arrived can only decrease the current width. This proves the upper bound.

For the lower bound, every original edge is represented by its own two-wire path through a packet. These paths are edge-disjoint even when they share a packet vertex. Whenever an original edge crosses a prefix cut, at least one wire of its path crosses any extension of that cut to the packets. Summing over the original crossing edges proves the claim.

### 3. Consequences for time and space

A prefix computation stores one value per assignment to its open wires. Introducing a vertex enumerates the assignments to its newly opened wires and then sums over the consumed ones. If its degree is \(d\), the temporary union of the incoming and outgoing boundary has size at most \(W+d\). In this network \(d\le\max(\delta,2L)=O(W)\). Tensor entries and ring arithmetic have polynomial bit cost at the manuscript's root precisions. All polynomially many complete samples therefore take \(\operatorname{poly}(s)2^{O(W)}\) time and at most \(\operatorname{poly}(s)2^{O(W)}\) space for ordinary bounded-width SAT input size \(s\). Hermite recovery then gives the ordinary count. The time for finding a good initial order is outside the statement. Any supplied order can be checked in polynomial time. [Sample precisions and recovery schedule](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L250-L368) · [Background on width-based tensor contraction](https://arxiv.org/abs/quant-ph/0511069)

There is also a polynomial-space version. Bisect the vertex order. Enumerate and fix the wires between the two halves, evaluate each half recursively under these fixed assignments, multiply the results and sum. At every recursive split the newly fixed wires are a subset of the crossing wires at one cut of the original packed order. There are at most \(W\). Wires already fixed by ancestor splits simply parameterize local entries. With \(O(\log s)\) levels, storing one branch and its running sums costs polynomial space; the total time is \(\operatorname{poly}(s)2^{O((W+1)\log s)}\).

For bounded degree and \(M=\Theta(s)\), the manuscript sets \(a=2\lfloor\lceil\log_2s\rceil/131072\rfloor\) and \(r=64\) at the active root. Thus \(D=L^{12}=O(s^{12/65536})\). The bound simplifies to
\[
 W=O\bigl(w+s^{1/2+6/65536}\bigr).
\]
For instance, whenever the supplied order has \(w=O(s^{1-\eta})\) for fixed \(\eta>0\), even the polynomial-space variant takes \(2^{o(s/\sqrt{\log s})}\) time on this family. The result proved here is that the *full off-center samples themselves* admit that improvement under a legal packing. Ordinary dynamic programming already gives a subexponential count in this regime. The theorem assumes the order is supplied and establishes no improvement over that baseline for deciding SAT. On linear-minimum-cutwidth families this explicit wire-table method still has linear width. Sparsification controls clause density and leaves those inputs in the ETH problem.

If the original network has linear minimum cutwidth, the edge-disjoint path argument forces linear width for this raw binary-wire method. This concerns the explicit layout. Algebraic compression of the values on that boundary could still save work. In particular, neither this lower bound nor the earlier open-table cut-rank bound is a lower bound on all algorithms for the scalar or for SAT decision. [Preceding cut-rank and bulk-summation results](https://chatgpt.com/library?file_id=libfile_0d1bdc7025988191a402c994c570c16c&account_id=personal)

## Computational checks

The 400-clause connected fixture has 600 variables, 2,400 edges in its original bipartite encoding, and width 34 in the tested vertex order. For each reduced parameter setting below, both layouts used exactly the same greedy labels. The shuffles independently reordered the real edges *within* each ordered class, using seeds 807, 808 and 809. Every layout got the median placement for its own packets. The numbers are maximum live binary wires in the tested order.

| Symbols \(r\) | Slot bits \(a\) | Slots \(L\) | Measured sorted width | Theorem upper bound | Three shuffled layouts |
|---:|---:|---:|---:|---:|---|
| 2 | 1 | 2 | 37 | 669 | 1,229 / 1,249 / 1,194 |
| 4 | 1 | 2 | 47 | 1,197 | 1,290 / 1,176 / 1,222 |
| 2 | 2 | 4 | 52 | 1,261 | 1,566 / 1,458 / 1,536 |

Substituting the tested order’s width 34, actual maximum degree 3, and 2,400 edges gives the upper bounds above. They exceed the measured sorted widths by 632, 1,150, and 1,209 wires. This is a low-width fixture. The shuffles compare layouts under the same old-vertex order. The optimal order and runtime of each shuffled network were not determined. No full off-center scalar was computed for the 400-clause fixture here. The finite examples use reduced packing parameters; at these sizes the manuscript would use its direct base case.

For exact scalar checks the replay used \((\mathbb Z/2^{128})[U]/(U^2+U+1)\). A connected 64-variable chain of 63 implications, \((\neg x_i\lor x_{i+1})\), had original width three and packed width five with \(r=2,a=1\). The packet-by-packet contraction agreed with independent elimination of the occurrence bits at the origin and both noninteger samples \(T=-1+4U\) and \(T=1+4(1+U)\). The origin count was 65, as every satisfying assignment is a string of zeros followed by ones. Both noninteger samples were nonzero. The attached JSON contains their complete coordinates.

The satisfiable control has three clauses and the unsatisfiable control has four. They test correctness at the selected points and give no scaling evidence. Both were checked at five samples each against exhaustive occurrence-bit enumeration. The original replay used one equality tensor per SAT variable. In that representation one control consists of all four sign patterns for a two-literal clause over two variables. It gives zero at the origin and
\[
3559970260265090765118968436832+
10186909106167198564869103354064\,U\quad\bmod 2^{128}
\]
at \(T=-1+4U\). A separate symbolic sum over the 256 occurrence assignments in Wolfram Language gave the same pair of residues. This is also a check on the distinction between deciding SAT and inspecting an isolated off-center sample.

The manuscript expands each four-occurrence equality in the unsatisfiable control into two trivalent equalities. The corrected root has 20 wires and packed width 8. At the same negative-center sample the scalar becomes
\[
56808745629996350953315814485080+126621896641930982599139054559288\,U\pmod {2^{128}}.
\]
Independent occurrence-bit enumeration and streaming contraction agree at all five sample points in **tree_controls.json**. Run **python3 tree_control.py** to reproduce them. The chain, three-clause control and 400-clause fixture have maximum degree three or less. [Manuscript SAT encoding](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L65-L98)

From the unpacked archive, run **python3 replay.py** with Python 3.10 or later. It regenerates **results.json** using the standard library. The archive contains the signed controls in the script, the original 400-clause DIMACS fixture, the greedy scorer, and the independent Wolfram check.

