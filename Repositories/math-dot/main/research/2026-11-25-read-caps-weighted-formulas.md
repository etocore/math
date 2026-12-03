# Read caps and weighted Boolean formulas

**Status:** Paper proof derived and checked against exhaustive small instances. Not Lean-formalized. No priority claim.

## Main result

Given a simple bipartite graph of maximum degree three with no 4-cycle, let its edge predicate accept exactly the vertex subsets containing an edge. For monotone AND/OR **formula trees** computing this predicate, deciding whether there is a formula satisfying both per-input occurrence caps and a bound on weighted leaf count is NP-complete. The reduction uses caps just 2 and 3, and two positive integer prices.

The earlier paired-incidence work solved two problems separately on this graph class: read-cap feasibility by matching, and weighted leaf minimization by a cut. It did not combine them. This result identifies why a joint polynomial optimizer is not a straightforward extension.

## Proof

Use the prior coordinatewise star-normal-form lemma: for full edge predicates on graphs with no triangles or 4-cycles, any monotone AND/OR formula can be replaced by an edge partition into stars, one per active center, without increasing any input's occurrence count. If a vertex of degree d owns t edges, its star formula uses it d - t + [t > 0] times. Because weights are positive, the lemma preserves feasibility and does not increase weighted cost. An ownership assignment is a polynomial-size certificate, proving membership in NP.

Reduce Vertex Cover on simple graphs H of maximum degree three, with m >= 1 edges. Construct a bipartite graph G with a left vertex for each edge of H. Its neighbors on the right are the two original endpoints and a private dummy. Thus G has 3m edges, maximum degree three, and no 4-cycle: two distinct edges of H share at most one endpoint, and dummies are private.

Give the left vertices cap 2 and price 1. Their degree is three, so each must own at least two edges. Give each right vertex cap 3 and price W = m+1. The cap on the right is nonbinding. Let A be the number of edges owned on the right, and C the number of distinct active right centers. The leaf cost is

    cost = 3mW + m + W(C-A) + A.

Each reassignment from left to right replaces a right leaf of price W with a left leaf of price 1, and each active right center adds one right leaf of price W. Every left center stays active. At most one reassignment per left vertex is allowed, so 0 <= A <= m.

Complete any assignment to A=m by choosing one right neighbor for each missing left vertex: each added assignment opens at most one center, so C-A cannot increase. At A=m, the minimum C equals the vertex cover number tau(H). A cover supplies a right neighbor for every left vertex. Conversely, replacing each selected dummy with an original endpoint gives a cover of at most the same size. Therefore min(C-A) = tau(H) - m.

Because 0 <= A <= m < W, the residual A cannot obscure the leading integer W(C-A). Thus

    tau(H) = m + floor((OPT - 3mW - m)/W).

Equivalently, a cover of size at most K exists iff the formula instance has cost at most 3mW + m + W(K-m) + m. The construction is polynomial. For the starting hardness result, see [Garey, Johnson and Stockmeyer, Some simplified NP-complete graph problems](https://doi.org/10.1016/0304-3975(76)90059-1).

## Cross-checks and boundary

The included Python replay exhaustively compared original vertex-cover sizes against all feasible star ownerships on 808 small source graphs. It computed costs directly from literal counts and checked the cost identity separately. This tests the reduction; it is not a machine-checked proof of the star-normal-form lemma. The theorem does not cover circuits with gate sharing, establish any SAT speedup, or address P vs NP itself. Constant prices or a uniform cap at the same degree bound remain unverified.

Related background: [Three ways to cover a graph](https://arxiv.org/abs/1205.1627) gives orientation and local star-arboricity tools, and [Chain Graphs Have Unbounded Readability](https://arxiv.org/abs/math/0610456) frames the readability problem. The specific joint hardness conclusion was not located in this initial comparison; literature review remains open.
