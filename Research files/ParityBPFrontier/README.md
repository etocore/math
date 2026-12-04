# Parity branching programs: selector-pruned hybrid rank frontier

Research note, 2026-12-04. Draft mathematical derivations and finite regression tests; no claimed new asymptotic lower bound, Lean certificate, or historical priority.

## Live target and correction

Volk, *A Lower Bound for Read-Once Parity Branching Programs*, arXiv:2607.05944 (v1, July 7, 2026), https://arxiv.org/abs/2607.05944, Definition 2.3, Claim 2.6, Theorem 4.1, Section 5: a nearly quadratic lower bound and an explicit cubic milestone for read-once parity BPs, with superpolynomial lower bounds as the major target. Model size is edge count; a syntactically multilinear ABP has affine single-variable or constant edge labels and no repeated variable along any source-to-sink path. The existing 123 audited declarations for existentially accepting branching programs do NOT establish these parity lower bounds.

Fabris–Limaye–Srinivasan–Yehudayoff, *Multilinear Algebraic Branching Programs and the Min-Partition Rank Method*, CCC 2026, https://drops.dagstuhl.de/storage/00lipics/lipics-vol383-ccc2026/html/LIPIcs.CCC.2026.22/LIPIcs.CCC.2026.22.html, Definitions 2 and 5, Theorem 3, Section 1.3: balanced-chain set systems characterize much of the potential of the min-partition rank method. Their quasi-polynomial upper bound and near-quadratic lower bound leave a gap. Kush, arXiv:2604.00746, was WITHDRAWN May 11, 2026 due to a conditional probability gap; its proposed polynomial bound is not established by that paper. Volk's cubic circuit construction is a real barrier to proving supercubic circuit bounds solely from full rank, but is not a polynomial ABP construction.

## 1. Coefficient extraction by local pruning (all partial restrictions)

Normalize affine labels into parallel monomial edges, increasing edge count by at most two. Over F2 each nonzero monomial edge is labeled 1 or a variable. Trim the acyclic graph to vertices on source-to-sink paths, preserving polynomial and size. More generally over any field, keep scalar weights on monomial edges. Let U(v) be the union of variables on all source-to-v paths. For any edge v -> w, U(v) is contained in U(w); the variable label, if present, lies in U(w) minus U(v). All variables on any v-to-sink path lie outside U(v): otherwise concatenate a prefix witnessing that variable with the suffix, contradicting syntactic multilinearity. This remains true for inconsistent Boolean paths.

Let I and O be disjoint sets of variables forced present and absent as monomial factors. Define H = [z_I](F restricted by z_O=0), leaving the other variables symbolic. This coefficient operator removes precisely the factors z_I. If I is not contained in U(sink), H=0. Otherwise, on a normalized edge e=(v,w), let L(e) be its singleton variable set or the empty set. Keep the edge exactly when:

  L(e) intersect O = empty,
  I intersect (U(w) minus U(v)) = I intersect L(e).

Replace each kept edge labeled by a variable in I with 1 (preserving any scalar weight). This is an exact same-graph coefficient extraction.

Proof: A path containing all I and none of O must read each required variable at the edge where that variable first enters the union of prefix supports U. It cannot have read it earlier, and cannot read it later because every suffix after that edge avoids U(w). Conversely, along any kept path the newly introduced obligations telescope from I intersect U(source)=empty to I intersect U(sink)=I; every one has been read, and no O variable was used. Thus surviving paths correspond bijectively to the selected original paths, with exactly the prescribed monomial factors removed. The equality holds even for exact path multiplicities before reducing modulo two. A mere substitution z_I=1, z_O=0 would generally retain unwanted lower-degree monomials. The pruning rule is stronger than substitution and works without a degree-counter state blow-up.

## 2. Restriction-aware separator inequality

Let Z be the surviving variables and let Z=L disjoint-union R be an equipartition. For any vertex separator C in the pruned graph, decompose H as sum over v in C of p_v q_v by assigning every path to its first hit of C. Prefixes counted in p_v have not hit C earlier; q_v counts all suffixes. Supports lie in U(v) and its complement, respectively, even if the actual pruned prefix support is smaller. Their coefficient-matrix product is a Kronecker product, up to row/column ordering and zero padding. If d_v=|L intersect U(v)|-|R intersect U(v)|, then

  rank M_L(p_v q_v) <= 2^(|L|-|d_v|).

This follows by multiplying the elementary rectangular rank ceilings for the two disjoint sets of variables. Rank subadditivity yields

  sum_(v in C) 2^(-|d_v|) >= rank M_L(H)/2^|L|.

In particular, all separator cuts of the pruned graph satisfy this capacity lower bound. Equivalently, with vertex capacities 2^(-|d_v|) and unbounded edge capacities, its source-sink max flow is at least the normalized target rank (using vertex splitting). If the bound is rho>0 and N is the normalized program's number of vertices, take an integer D with N*2^(-D)<rho. Otherwise the vertices with |d_v|>=D form a violating separator. Therefore some compatible path has |d_v|<D throughout. Unlike label-blind balanced-chain constraints, these paths must contain all forced-in selector labels and no forced-out labels. This is not yet a lower bound on the minimum size of such a shared labeled graph.

## 3. Exact hybrid restriction hierarchy for Volk's polynomial

Let n=2m data variables x_0,...,x_(n-1), with one selector y_i per site. Let F_n=sum_(|B|=m) y_B f_B(x), with f_B the product of x_i+x_j over the directed adjacent-cancellation matching of B on the cycle. Removing an available B-to-complement adjacent pair commutes with removing any other available pair: two distinct available pairs cannot overlap and each remains adjacent after the other is removed. Induction on remaining sites then proves order independence of the matching.

Fix any directed partial matching E obtained by repeatedly peeling a consecutive ordered pair (i,j) in the current cycle. Let I consist of its first endpoints and O of its second endpoints. For every selector set B containing I and avoiding O, the matching can begin by removing exactly that sequence of pairs; order independence implies these pairs occur in the canonical matching. The remaining matching is exactly the same construction on the unpeeled cycle. With k=|E|, r=m-k, and residual sites W, the exact coefficient restriction is therefore

  H_(I,O) = product_((i,j) in E) (x_i+x_j) * F_(2r)(x_W,y_W).

When the cycle is empty F_0=1. There are no degree or coefficient cancellations in this factorization: admissible B correspond bijectively to size-r selector subsets on W.

For the residual polynomial, flattening across all x_W versus all y_W has rank Cat(r)=binom(2r,r)/(r+1). Its columns are the matching polynomials for the various selector choices, with duplicate columns when different selectors induce the same undirected matching. Every induced matching is noncrossing, and every noncrossing perfect matching arises by choosing its opening endpoints as B (adjacent cancellation is the usual parentheses matching). There are Cat(r) noncrossing matchings. Under a lex order favoring smaller site indices, each polynomial's leading monomial is the product of its smaller endpoints. These endpoint sets determine their noncrossing matching uniquely via parentheses, so the leading monomials are distinct and the matching polynomials are linearly independent over any field. This is the familiar two-row noncrossing matching/Specht basis phenomenon, not claimed novel; see also the related basis discussion in *Matching algebras and their Dunkl subalgebras*, https://arxiv.org/abs/2609.34260.

Choose a hybrid equipartition of surviving variables: put residual data on one shore and residual selectors on the other, and split each of the k peeled pairs' data endpoints arbitrarily across the shores. There are k+2r variables on each shore. Tensor-product rank gives the exact value

  rank M_L(H_(I,O)) = 2^k Cat(r).

Combining Sections 2 and 3 gives a hierarchy of exact necessary inequalities on the same ABP, for ALL partial peel patterns, ALL pair orientations, and ALL separators in the corresponding pruned graph:

  sum_(v in C) 2^(-|d_v|) >= Cat(r)/4^r.

The extremes r=0 and k=0 are the selector-specific matching cuts (normalized rank one) and the joint data-selector cut (Catalan normalized rank). For intermediate r the lower bound is inverse-polynomial rather than exponentially small. In particular Cat(r)/4^r >= 1/((2r+1)(r+1)), using the largest binomial coefficient in the binomial sum. Thus all these restrictions force compatible logarithmic-discrepancy paths for a polynomial-size candidate program.

For any original separator C, discard vertices no longer on a source-sink path in the pruned graph; the remaining vertices still separate. One can consequently average these inequalities over restrictions and orientations, counting active vertices only. A useful exact special case with r=0 is the capacity expectation at a vertex whose data prefix support splits c matching pairs:

  Phi(c) = 2^(-c) sum_(j=0)^c binom(c,j)*2^(-|2j-c|).

Each intact pair contributes zero to imbalance, while each split pair contributes an independent sign. For a fixed pruned graph, every separator then has total expected capacity at least one. This is a weighted path obstruction, not yet a superpolynomial bound.

## 4. Next obstruction to attack

The precise task is to bound the size of a single shared syntactically multilinear labeled DAG that simultaneously satisfies these restriction-dependent cut constraints, with support monotonicity and selector-compatible edges. The label-free balanced-chain lower bound alone cannot certify that this task is solved. Optional selector edges and a site-interleaved skeleton may satisfy many necessary constraints; label feasibility is not sufficient to prove the graph computes F. We need either a lower bound for these simultaneous constraints (ideally cubic edge count) or a small labeled counterexample showing that the invariant is too weak. If structural capacities are insufficient, account for which prefix/suffix coefficient factors survive with nonzero parity and for common row/column spaces across restrictions. Do not replace a lower-bound proof by the existence of many restrictions or multiply bounds valid on different cuts.

Prior art: the selector-coefficient closure may be a standard fact about syntactically multilinear ABPs, and the Catalan independence argument is standard representation-theoretic mathematics. No novelty is asserted for those components. The proposed investigation is the combined restriction-specific path and rank constraints, compared with FLSY balanced chains. A targeted literature search did not establish historical priority. This note does not claim a cubic result, a breakthrough, or a P vs NP implication.

## 5. Exact tests

Run `node verify_selector_rank.js`. Deterministic finite checks over 360 generated syntactically multilinear monomial DAGs compare exact BigInt path multiplicities for all disjoint forced-in/forced-out selector sets. Separately enumerate all distinct partial directed peel configurations for n=2,4,6,8,10 and every orientation of the peeled pairs, checking the full restricted polynomial and binary coefficient-matrix rank. The small Catalan values and capacity sums used in these tests are exactly representable integers. The graph tests use a fixed pseudo-random seed, not independent sampling or an exhaustive graph enumeration.

Observed results are recorded in results.json. No Lean module or existing verified lower-bound code is changed. A passing finite test is not a kernel proof or asymptotic lower bound.

## Follow-up: three-shore spectral transfer

See [THREE_SHORE_SPECTRAL_AUDIT.md](THREE_SHORE_SPECTRAL_AUDIT.md) for the audited connection to the November 24 matrix-multiplication paper, three-party separator inequality, and a strict separation from all ordinary support-only bipartition rank tests. This is a local necessary-condition separation, not a global asymptotic BP bound. The external spectral point and new proof are not yet Lean-audited in this project.

## Follow-up: global spectral paths and a support-test barrier

[GLOBAL_THREE_SHORE.md](GLOBAL_THREE_SHORE.md) proves a robust interval midpoint lower bound, separates the entire binary separator hierarchy from the triple test on a common selector-prunable topology, and establishes a quadratic-size topology covering all nondegenerate triple tests with the matching/hybrid spectral ceiling. This is a research draft conditional on the external symmetric spectral point, not an unrestricted cubic lower bound. The next frontier is joint actual coefficient factors.
