# Exact monotone circuit complexity for the incidence graph of every finite simple graph

Let H be a finite simple graph with m≥1 edges. Write S(H) for the bipartite graph with one original vertex for each vertex of H and one subdivision vertex for each edge. The subdivision vertex is adjacent precisely to its two endpoints. For an arbitrary graph G write F_G for the Boolean function which is one exactly when both endpoints of at least one edge are selected, τ(G) for its minimum vertex-cover size, and M(G) for the least number of binary monotone AND/OR gates computing F_G. Input wires are free and may be shared. Each physical gate is counted once, with arbitrary fan-out.

**Theorem.** For every such H,

$$ M(S(H))=2m+\tau(S(H))-1. $$

Equivalently, if a connected component H_i has v_i vertices and m_i edges, the right-hand side is 2m + Σ_i min(v_i,m_i) − 1. Isolated base vertices contribute zero.

This is a mathematical proof. The project has Lean-checked forest, cycle and gate-elimination theorems used below. The complete composition and the guard exchange are not claimed here to have been formalized. The result concerns a specific two-input monotone circuit model.

## 1. Covers and an upper circuit

For any nonempty G with a minimum vertex cover, assign each edge to one of its endpoints in the cover. Each cover vertex receives at least one edge, because otherwise the remaining vertices would still cover the graph. Form one term for each cover vertex by ANDing its input with the OR of the inputs of the neighbors assigned to it. OR together the terms. The resulting binary tree has |E(G)|+τ(G) input occurrences and hence |E(G)|+τ(G)−1 gates. Here |E(S(H))|=2m.

For a connected cyclic component with v vertices, a matching in its incidence graph saturates the v original vertices. Match each vertex of a chosen cycle to the preceding cycle edge. Grow a spanning forest outward from the cycle, matching every newly reached vertex to its parent edge. The matching and the cover by all original vertices give τ=v. In a tree root the tree and match each edge to its child, giving a matching of size m and a cover of size m by all edge vertices. These arguments yield τ(S(H_i))=min(v_i,m_i), including the one-vertex tree. Minimum cover sizes add on disjoint components by restriction and union of covers.

Isolated inputs do not affect circuit size. They can be ignored when constructing a circuit. Conversely they can be set to zero and constant operations simplified in a circuit computing a nonconstant edge function.

## 2. A guard exchange for a selected shore

Let X induce an arbitrary finite simple graph B. Let Y be an independent set disjoint from X, with |Y|≥2, distinct nonempty neighborhoods N_y in X, and no further inputs. Suppose every maximal independent set of B meets every N_y. The edge function is

$$ F=F_B(X)\lor\bigvee_{y\in Y}\bigl(y\land \bigvee_{u\in N_y}u\bigr). $$

If each F|_{y=0} requires at least k monotone gates, then F requires at least k+2.

Each y is essential, as seen by selecting a single member of N_y on X. Its zero cofactor is nonconstant because another member of Y is still essential. In a minimum circuit all gates reach the output and identities can be deleted. Fixing any y to zero removes at least one gate. Hence a circuit of size ≤k+1 would be minimum and have exactly k+1 gates. In every circuit of this size computing F, each y has a single direct reader which is an OR. Two distinct readers would both simplify at zero; a sole AND reader would become constant and simplify at least one of its readers as well. A sole AND reader cannot itself be the final output, since the zero cofactor is nonconstant. The same reasoning removes unary identities and repeated-operand gates in a minimum circuit.

Maintain, in a topological gate order, a trailing chain of OR gates. Each combines the preceding output with a guard computed solely from X, with no syntactic path from Y. Initially this chain is empty. All Y-dependence passes through the one nonguard wire at the bottom of the chain. Since at least two Y variables are essential, there is a Y-reader strictly before the chain.

At the earliest Y-reader, two Y inputs are impossible. Their global use only at the same symmetric OR would make them interchangeable. A single X input in the symmetric difference of their neighborhoods distinguishes them. The reader must be y OR h with h computed from X alone. For any maximal independent X-set I of B, fixing X to I and all other Y inputs to zero makes the output change when y changes: I has no internal edge and meets N_y. Hence h(I)=0. Every independent set is contained in such an I, so h implies F_B on all assignments.

Remove this OR and route its consumers directly from y. Append a new final OR with its previously available X-only guard h. If h=0 the original computation is unchanged; if h=1 the correct answer is one and the final guard supplies it. The old guard operands stay X-only and are unaffected. The new circuit still has at most k+1 gates; if any gate becomes redundant, the zero-cofactor lower bound is already contradicted. We may therefore reapply the same direct-reader conclusion to the new size-k+1 circuit. The number of gates before the trailing guard chain has fallen by one. Yet as long as the circuit computes F there must be a Y-reader before that chain. This strict descent proves the surcharge of two gates.

## 3. Forest and disjoint-cycle cases

For forests the required lower bound follows from the project's checked L-meta-104 in the AND/OR/NOT basis, which also lower-bounds monotone circuits.

There is also a shorter sufficient base for the monotone incidence theorem alone. The existing thetaLowerWithinOne lemma inside L-meta-615 applies to every four-cycle-free graph of minimum degree at least two and gives M(G) ≥ |V(G)|+τ(G)−1. On a disjoint union of cycles |V(G)|=|E(G)|, giving the needed monotone lower bound directly after dropping isolates. The following independent derivation further allows NOT gates.

For a disjoint union of cycles of any lengths k_i≥5, the exact AND/OR/NOT size is T=Σ_i(k_i+ceil(k_i/2))−1. The monotone cover upper bound attains this value. For one cycle this is the checked L-meta-106. For at least two cycles use induction on their number. On fixing a vertex of a cycle of length k, let c be the exact AND/OR/NOT size of the nonconstant function on the other cycles. Then T=c+k+ceil(k/2).

* At zero the affected component becomes the path on k−1 vertices, with k−2 edges and cover number floor((k−1)/2)=ceil(k/2)−1. Its OR with the other cycles has exact size T−3 by checked L-meta-468, the forest passenger theorem.
* At one the two neighbors become independent OR literals, and the internal path has k−3 vertices, k−4 edges and cover number floor((k−3)/2)=ceil(k/2)−2. L-meta-468 gives T−4, including the two extra literals.

All variables are essential, and both restrictions remain nonconstant because the other cycles remain. For any two distinct variables p,q there is a neighbor u of p distinct from q and nonadjacent to q. On one cycle this follows from degree two, the absence of triangles and the absence of four-cycles; across components either neighbor works. With only u set to one outside p,q, the truth table on p,q is exactly p. Consequently no three of the four p,q restrictions can define the same function, as required by checked L-meta-107. That theorem guarantees that some zero restriction saves at least three gates, or some one restriction saves at least four. The two residual lower bounds yield T gates either way. This proves the disjoint-cycle base without presuming that arbitrary monotone functions have an additive circuit cost on disjoint inputs. The applications to S(H) have even cycle lengths at least six.

## 4. Pendant base edges

Suppose a nonempty graph G gains a path u–p–v with p,v new, allowing u to have been isolated. Its minimum cover number increases by one: every cover must still cover G and meet p–v, and adding p to a minimum cover of G suffices. The monotone circuit cost increases by at least three. On v=0 the residual is G with the extra edge u–p; on v=1 it is F_G OR p. In both residuals p is essential, and p=0 gives F_G, so each costs at least M(G)+1. In a minimum circuit one of the two fixings of v saves at least two gates. If v has two or more readers, fixing it simplifies two of them. If it has just one reader, choose the value making that gate constant. Both cofactors are nonconstant, so that gate cannot be the output and at least one further gate is eliminated. This proves the increase of three.

## 5. Induction on the base edge count

Ignore isolated base vertices. If H is a forest, use Section 3. If H has a leaf and some component contains a cycle, delete that leaf and its incident edge. The remaining incidence graph is nonempty and covered by induction. Restoring the deleted base edge attaches a two-edge pendant path, handled by Section 4. This applies to leaves in a separate tree as well, including a base component consisting of a single edge.

Now every active component has minimum degree at least two. If all these components are simple cycles, use the disjoint-cycle case. Otherwise choose ONE connected component K which is not a simple cycle. It has v vertices and at least v+1 edges by the degree sum.

Take Y to be the subdivision variables of the edges of K only. Take X to be all other variables, including every variable belonging to other components and all original vertices of K. The latter original vertices are isolated in the graph B induced on X. Every maximal independent set of B contains every isolated vertex. It therefore meets every N_y (in fact contains both its members), regardless of the other components. The N_y are the distinct unordered endpoint pairs of the edges of the simple graph K. All hypotheses of the guard lemma hold.

Deleting any edge e of K leaves the incidence cover number unchanged. For a nonbridge, K−e remains connected and has at least v edges, so it still contains a cycle and its incidence cover number is v. For a bridge, both residual components contain cycles. Only the endpoint at the cut could have degree less than two on either side; a nonsingleton tree would have at least two leaves, and a singleton would have had degree one in K. The two cyclic pieces together still have v original vertices, so their incidence cover numbers sum to v. Unaffected components make the same contribution to the cover before and after deletion.

The restriction y_e=0 is the edge function of S(H−e), with an irrelevant input if one retains the original labels. By induction its minimum cost is 2(m−1)+τ(S(H−e))−1. Substituting the unchanged cover number gives

$$2m+\tau(S(H))-3.$$

All e in K have this lower bound. Section 2 adds two gates and proves 2m+τ(S(H))−1. The cover construction establishes equality. Its AND gates have no AND ancestors, and on each two-endpoint positive input exactly the star assigned that edge fires. Each center of a minimum cover has a private edge to a vertex outside the cover. This gives the required nonempty star ownership for every AND.

## Scope and references

The result includes disconnected graphs, arbitrary numbers of triangles in the original base, arbitrary degrees, and arbitrary numbers of cycles. It concerns bipartite incidence graphs of simple graphs, a subclass of the C4-free bipartite graphs. No restriction on gate sharing or mixed ORs is used. It does not assert a lower bound on arbitrary Boolean circuits or resolve the full live C4-free circuit statement.

The checked project results used are L-meta-104 (forest lower bound), L-meta-106 (cycle size), L-meta-107 (restriction saving three or four gates in the absence of a pair funnel), and L-meta-468 (forest plus a function on disjoint variables). The deduction given here, including the guard lemma and this induction, is a mathematical argument.

## Finite checks

The companion code evaluated the recurrence, including component selection, on all 2,097,151 nonempty labelled simple base graphs on seven vertices. The recurrence matched the cover upper bound on all of them. For example the incidence graph of K7 has 42 edges and a minimum cover of seven, giving 48 binary monotone gates. This is a check of the recurrence, not a search over all 47-gate circuits. The companion Lean bundle separately verifies the bipartite shore lemma and the exact K4 instance.
