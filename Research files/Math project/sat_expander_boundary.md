# What survives after the interior of an expander SAT formula is summed?

We constructed an ordinary signed, bounded-occurrence CNF on a cubic expander. Summing all its interacting hidden variables leaves a boundary table with an exact rank formula modulo two. A finite-precision interpolation argument transfers an exponential lower bound to a scheduled noninteger sample for each fixed balanced split and every legal root packing. The same family also gives an algorithm for computing the ordinary closed scalar modulo a fixed power of two. The two statements concern different computational tasks.

## 1. A connected hidden system that can be summed exactly

Let \(G=(V,E)\) be a simple cubic graph on \(n\) vertices. Introduce a visible Boolean variable \(x_v\) at each vertex and a hidden variable \(z_e\) on each edge. For \(e=uv\) impose \((\neg z_e\lor x_u)\) and \((\neg z_e\lor x_v)\). For every pair \(e,f\) sharing a vertex impose \((\neg z_e\lor\neg z_f)\). There are \(5n/2\) variables and \(6n\) two-literal clauses. A hidden variable appears six times. Its conflicts with other hidden variables form the line graph of \(G\).

For a fixed visible assignment, write \(S=\{v:x_v=1\}\). The edges with \(z_e=1\) form an arbitrary matching in \(G[S]\). Every such matching specifies exactly one hidden assignment. Consequently the conditional count and total count are
\[
 B_0(S)=\#\{\text{matchings in }G[S]\},\qquad
 Z=\sum_k m_k(G)\,2^{n-2k},
\]
where \(m_k(G)\) counts matchings of cardinality \(k\). The factor \(2^{n-2k}\) counts free visible choices after fixing a matching. This includes the empty matching. All these formulas admit the all-zero assignment, so their SAT decision answer is immediate.

A bounded-degree expander base produces a connected bounded-degree incidence network with large balanced cuts. To see the correspondence, cluster each \(x_v\) with its three endpoint clauses. Assign the whole constant-size equality tree for each \(z_e\) to one endpoint's cluster, where it touches one of those clauses. Assign each conflict clause to a cluster containing one of its \(z\)'s. These connected clusters have bounded size, and at least one distinct intercluster edge represents each base edge. The manuscript's extra incidence subdivisions preserve this property by adding the subdivision vertices to adjacent clusters. A balanced cut that splits linearly many clusters crosses linearly many edges. If the number split is sufficiently small compared to \(n\), each side has linearly many intact clusters, and the base expansion gives linearly many crossings even after subtracting the at most three base edges per split cluster. Infinite cubic expander bases exist. [Marcus, Spielman and Srivastava](https://annals.math.princeton.edu/2015/182-1/p07)

## 2. Exact boundary rank at the ordinary count

Partition the visible vertices into \(A,B\). Form the matrix with row \(X\subseteq A\), column \(Y\subseteq B\) and entry \(B_0(X\cup Y)\). Let \(C\) be the zero-one adjacency matrix of the edges crossing from \(A\) to \(B\), and let \(\rho=\operatorname{rank}_{\mathbb F_2} C\). Then
\[
 \boxed{\operatorname{rank}_{\mathbb F_2} B_0=2^\rho.}
\]

In fact there is an integral row and column change of basis that works at every precision. After this change, entries are zero for \(|X|\ne|Y|\); for \(|X|=|Y|\) the entry is \(\operatorname{per} C[X,Y]\), including the empty permanent one. This gives an exact smaller-block specification of the Smith invariants as well.

**Proof.** Subset Möbius inversion on the row and column bits changes the entries from counts of matchings supported *inside* \(X\cup Y\) to counts of matchings covering *exactly* \(X\cup Y\). Equivalently these are perfect matching counts on that induced graph. Now decompose any matching into its crossing edges, edges within \(A\), and edges within \(B\). If its crossing edges cover \(I\subseteq X\), \(J\subseteq Y\), their count is \(\operatorname{per}C[I,J]\) for equal sizes and zero otherwise. The remaining choices have counts \(\operatorname{pm}(G[X\setminus I])\) and \(\operatorname{pm}(G[Y\setminus J])\). Each within-side factor defines a triangular change of basis, with ones on the diagonal because the empty graph has one perfect matching. Inverting these two integral matrices gives the claimed blocks.

In characteristic two permanents equal determinants. The size-\(k\) block is therefore the matrix of the \(k\)-th exterior power of \(C\), with all \(k\)-row, \(k\)-column minors as entries. Invertible row and column operations on \(C\) induce invertible operations on this block. Reducing \(C\) to a rank-\(\rho\) diagonal form proves the block has rank \(\binom{\rho}{k}\), with zero for \(k>\rho\). Summing over \(k\) gives \(2^\rho\).

There is a direct expansion bound. Each row and column of \(C\) contains at most \(d=3\) ones. A row basis of size \(\rho\) meets every nonzero column using at most \(d\rho\) column positions. Those columns cover at most \(d^2\rho\) crossing edges. Thus \(\rho\ge|E(A,B)|/d^2\). When \(|A|,|B|\ge n/3\) on a family with uniform positive edge expansion, the logical boundary table has rank \(2^{\Omega(n)}\) across **every** such split. This bound holds after all hidden assignments and all clauses have been incorporated. Related expander-CNF lower bounds use balanced graph cuts in other representation models. [Bova and Slivovsky](https://link.springer.com/article/10.1007/s00224-016-9715-z)

## 3. Transferring a boundary-rank lower bound to actual samples

Fix any legal root packing. At a visible variable's old equality tensor, use its all-zero term or its all-one term as specified by the boundary bit. The tensor sum over that bit restores the original equality. Keep all hidden variable equalities, occurrence columns, and clauses unchanged. Write \(B(T)\) for the resulting matrix after summing all internal port bits. Each entry is the source's root polynomial for a particular choice of pinned equality tensors. Every entry uses identical graph, packing, precisions, and interpolation nodes. Its value at \(T=0\) is the boundary count in Section 2. Flatten the *logical pins* across the chosen \(A,B\) throughout. [Source definition of the deformed scalar](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L176-L204)

**Rank transfer.** At a sufficiently large active root, let \(h_j\) be the least inner dimension of a factorization of sample matrix \(B(T_j)\) at its prescribed finite precision \(p_j\). One can choose a polynomial-size list of *scheduled noninteger samples* such that
\[
 \operatorname{rank}_{\mathbb F_2} B(0)\ \le\ \sum_j h_j.
\]
In particular for each balanced split of the expander family and for every legal packing, some scheduled noninteger sample has \(h_j\ge 2^\rho/\operatorname{poly}(n)=2^{\Omega(n)}\). The sample may depend on the split and the packing.

**Why the precision and linearity suffice.** Use \(L=2^a,\alpha=2L\) and the manuscript's unramified ring \(\mathcal O\) with fraction field \(K\). At a center \(t\), the coefficient of \(z^j\) in each \(W_d(t+\alpha z)\) is divisible by \(2^j\). Indeed the centered factors, after factoring out \(t-v\) for grid points \(v\ne t\), have the form \(1+\alpha z/(t-v)\) with even linear coefficient. The off-shift entry also has a prefactor \(\alpha z/(t-d)\) with even linear coefficient; the derivative ratio is a unit. Products, the row factors \(w,1-w\), and sums preserve this property. The pinned tensors are integral constants, so the local degree of each entry modulo \(2^{p_j}\) is at most \(p_j-1\).

The scheduled list at each active center has \(M(2L-1)+1\) distinct binary lifts. At most two are rational integers. Here \(M=33n\) because each of the \(3n/2\) hidden degree-six equalities adds three internal tree edges to the \(12n\) external incidences before all edges are subdivided, the root precision is \(5n/2+1\), and the source's \(p_j=p+8\lceil3M/u\rceil L/2^{v_2(t)}+8M(a+1)\) is \(o(ML)\) uniformly at the active root, where \(a=2u\) and \(u\) tends to infinity. Thus we can choose \(p_j\) noninteger lifts from each scheduled list. A nonconstant binary-coordinate lift is nonrational by linear independence of the integral basis. Differences of the chosen lifts are units. Local polynomial interpolation at those lifts followed by the source's tapered Hermite recovery is a common **linear combination over \(K\)**. Local interpolation is integral. Hermite recovery bounds the loss at each node so that arbitrary entrywise changes divisible by \(2^{p_j}\) change the recovered value only by \(2^p\mathcal O\). The degree truncation is justified modulo \(2^{p_j}\); exact lifts of this truncated interpolation may differ from the true higher coefficients by multiples of that modulus. [Local interpolation and recovery](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L206-L368)

Lift each finite-precision factorization to matrices over \(\mathcal O\) and use the product of the lifted factors as the representative of that sample. Its rank over \(K\) is at most \(h_j\). Applying the common linear combination gives a matrix of field rank at most \(\sum h_j\). It is integral and agrees with \(B(0)\) modulo \(2^p\). Any nonsingular binary minor of \(B(0)\) remains nonsingular over the residue extension, so its lift has unit determinant. This proves the inequality without inferring rank from a determinant that vanished modulo the working precision.

The argument uses a fixed split of visible logical variables. A per-center algorithm can change its split or operate on the closed scalar directly. At the origin the result holds already at one bit; the transferred bound uses the source's sample precisions and gives no one-bit lower bound at the noninteger samples.

## 4. A compact computation that survives high boundary rank

At the origin the parity of any one conditional count is \(\det(I+A_{G[S]})\bmod2\). In the determinant expansion, reverse the first permutation cycle of length at least three in a specified ordering to pair its contribution with another equal one. The remaining permutations consist entirely of disjoint transpositions and fixed points and count the matchings. The same argument with zero diagonal gives perfect-matching parity. For the closed count \(Z\), only perfect matchings can contribute an odd summand.

There is a fixed-precision algorithm for the whole count. For a graph \(H\) on \(m\) vertices (use \(H=G[S]\) for a conditional entry), form a second copy of its vertices. Keep the original edges with weight one, join each original to its twin with weight one, and make the twins a clique with edge weight \(t\). The hafnian of the symmetric weighted adjacency matrix counts weighted perfect matchings in this doubled graph. Its polynomial is
\[
 \sum_{k\ge0}(2k-1)!!\,m_k(H)\,t^k.
\]
After choosing \(k\) original edges, each unmatched original must use its twin edge. The \(2k\) free twins can pair in \((2k-1)!!\) ways, each contributing \(t^k\). Use \((-1)!!=1\). Every factor is odd and invertible modulo \(2^P\). Hirai and Namba's polynomial-matrix hafnian algorithm consequently gives \(m^{O(P)}\) time for all cardinality counts modulo \(2^P\), and therefore for one conditional entry or the closed scalar using Section 1. In particular fixed \(P\) costs polynomial time despite exponential boundary rank at one bit. The exponent depends on \(P\). This shortcut applies directly at the undeformed count. [Hirai and Namba, Theorem 2.1](https://arxiv.org/pdf/1603.08073)

## 5. Full tables at two noninteger samples

The Petersen graph control has 10 visible variables, 15 hidden variables and 60 clauses. We enumerated every graph subset up to size five. Minimum numbers of edges leaving subsets of sizes one through five were \(3,4,5,6,5\). Its edge expansion is exactly one. The ordinary formula count was 12,350. The numbers of matchings of sizes zero through five were \(1,15,75,145,90,6\), independently verified in Wolfram Language.

### Manuscript equality-tree encoding

The original numerical replay collapsed each hidden degree-six equality to one tensor. This preserves the ordinary count. The source instead expands it into four trivalent tensors before packing. Off-center samples depend on that choice. Here are the results on the literal tree encoding. [Manuscript SAT encoding](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L65-L98)

The new Petersen control has 330 root wires. We used reduced parameters \(r=64,a=1,L=2\), columns first in the greedy order, sorted slots and 320-bit precision. Two independent contractions agree on each of the 1,024 pin assignments. Direct unpinned contraction also reproduces their sum. The origin count is 12,350. At both shifted samples all 126 balanced cuts have rank zero at 128 bits and rank 32 at 320 bits.

| Sample | First precision giving rank 32 on every cut | Common valuation | Correct low scalar bits retaining up to pairs | First changed bit dropping only the order-ten term |
|---|---:|---:|---:|---:|
| \(T=-1+4U\) | 239 | 159 | 173 | 244 |
| \(T=1+4(1+U)\) | 237 | 155 | 169 | 240 |

Bit positions start at zero. Direct low-precision Smith eliminations checked each rank threshold and the preceding precision. The new experiment changed the packing as well as the encoding. The numerical differences between replays therefore do not isolate a single cause. These finite calculations use reduced parameters on a graph small enough for the manuscript’s direct base case. Run **python3 tree_replay.py** and **python3 tree_precision.py** for the corrected controls.

### Earlier control with collapsed equalities

The remaining numerical tables in this section refer to the collapsed-equality network. Its numerical packing used \(r=32,a=1,L=2\), the previous greedy order, sorted class slots, and the ring \((\mathbb Z/2^{320})[U]/(U^2+U+1)\). These are reduced parameters. The manuscript would use its direct base case at this small input size. We computed the exact table of 1,024 entries at each of three points in **two ways**. One eliminated packet and selector bits together. The other first summed connected clusters of occurrence columns by enumeration, then eliminated the remaining hidden selectors. All entries matched. At the origin a third count tested the signed clauses on all \(2^{15}\) hidden assignments and accumulated compatible visible assignments. A matching recurrence and a parity determinant also agreed on every origin entry.

For each of the 126 unordered five-versus-five splits we computed the complete list of nonzero Smith valuations over the truncated unramified ring. The number below a precision \(P'\) gives the inner rank at \(P'\). A pivot of minimum valuation divides every remaining entry, so invertible row and column eliminations diagonalize the matrix; lifting a factorization of the surviving diagonal block and dividing each row by its diagonal power of two proves that many columns necessary over the fraction field.

| Sample | Rank modulo 2 | Rank at 128 bits | Rank at 160 and 320 bits |
|---|---:|---:|---:|
| \(T=0\) | 16 on 90 cuts, 32 on 36 | 16 on 60, 24 on 30, 32 on 36 | Same as at 128 bits |
| \(T=-1+4U\) | 0 on all cuts | 14–22 | 32 on all 126 |
| \(T=1+4(1+U)\) | 0 on all cuts | 10–17 | 32 on all 126 |

All 126 cuts reach full rank beginning at 157 bits for the negative-center sample and 160 bits for the positive-center sample. We also reduced all 1,024 entries to 160 bits and repeated the Smith eliminations directly. A separate four-vertex control and all per-cut Smith lists are in the replay. The two noninteger samples in this small control work simultaneously across all cuts. The asymptotic existence proof in Section 3 allows a different witness sample for each cut.

### Higher-order interactions in the collapsed-equality control

Write \(g\) for the minimum valuation of an entry. In each test, \(B(\varnothing)\) also attained \(g\), so dividing out \(2^g\) and its remaining unit yields a normalized table \(m(S)=B(S)/B(\varnothing)\) at \(320-g\) bits. Define the connected coefficients uniquely by
\[
 m(S)=\sum_{\pi\ {\rm a\ set\ partition\ of}\ S}\ \prod_{D\in\pi}\kappa(D).
\]
They are computable without division by enumerating the block containing the least vertex. The replay also recomposes the table independently using multiplication over disjoint subsets. At the origin only singleton and edge-pair coefficients survive, exactly reproducing the matching description. At both noninteger samples **every nonempty support**, including the set of all ten vertices, had a nonzero coefficient. This rules out simply reweighting monomers and dimers, even with dimers allowed on every vertex pair, for these normalized tables at the tested precision.

| Sample | Common valuation \(g\) | Minimum normalized valuation at orders 1 through 10 |
|---|---:|---|
| \(T=-1+4U\) | 97 | 1, 6, 13, 18, 23, 28, 35, 40, 46, 56 |
| \(T=1+4(1+U)\) | 106 | 1, 6, 10, 14, 18, 23, 28, 35, 41, 46 |

For each cap on block size we reconstructed the entire truncated table, restored its original scale, and summed over the logical boundary. The following are **absolute** numbers of low bits of agreement with the exact closed scalar, meaning the difference is divisible by \(2^b\) and fails divisibility by \(2^{b+1}\) for each reported \(b<320\).

| Largest retained block | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Negative center | 103 | 110 | 115 | 120 | 125 | 132 | 137 | 143 | 153 | all 320 |
| Positive center | 113 | 116 | 120 | 124 | 129 | 134 | 141 | 147 | 152 | all 320 |

We also contracted the original unpinned tensors directly without materializing the boundary table. This independent scalar calculation had elimination width 17 and agreed at all 320 bits. The pair approximation gives 13 and 10 additional correct scalar bits beyond the common power of two. Dropping just the order-ten coefficient changes the complete scalar at zero-indexed bit 153 or 152. The measurements give a reason to investigate valuation growth with interaction order. A general speedup would require a precision bound and a way to obtain the contributing coefficients without first constructing the exponential table. The proof and tests here do not establish either for arbitrary SAT.

## Replay

The archive includes this proof, full table coordinates and per-cut ranks, all normalized coefficients, code for the algebraic identities, and the independent Wolfram check. Coordinates are listed as \((a,b)\) for \(a+bU\). Use Python 3.10 or later and NumPy. Run **python3 run.py**, **python3 identities.py**, **python3 cumulants.py**, and **python3 closed.py** in the unpacked directory. The first command computes both sets of deformed tables and may use several gigabytes of memory. The other scripts verify the integral basis change, the doubled-graph hafnian, the truncated closed scalars, and the direct unpinned evaluation. The matching construction is a chosen test family and the transfer theorem is conditional on the pinned manuscript's root interpolation identities. No complexity lower bound for a single closed sample or for SAT decision follows.

