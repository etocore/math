# How many matching histories can merge?

## The experiment

Take a matching of m edges. Its left endpoint bits are x, its right endpoint bits are y, and a one selects an endpoint for a proposed vertex cover. The predicate is the conjunction of x_i OR y_i. A nondeterministic signed branching program accepts when some source-to-sink path has all its literals satisfied. It must reject every invalid input. Free transitions are allowed.

The 2^m inputs (x, complement x) cover each edge exactly once. I call these the diagonal inputs. The hybrid (z, complement x) is accepted by the predicate exactly when x is a subset of z, identifying bit strings with their supports.

## One-sided cut

Choose one accepting path for each diagonal under consideration. At a common state v suppose its chosen prefix reads left bits only, and its chosen suffix reads at most r distinct left bits. The suffix can read arbitrary right bits, and may choose its left names and query signs separately on each path. Let F_v be the left strings assigned to v. Write V(m,r) for the sum of binomial(m,j) from j=0 through min(m,r).

**Claim.** The largest possible size of F_v is V(m,r). Consequently, if all diagonals admit such cuts among W states, W is at least the ceiling of 2^m/V(m,r). The states may be on different layers. With only D eligible diagonals, the numerator is D.

**Proof.** For x in F_v let R_x be the set of left names on its chosen suffix. If z in F_v agrees with x on R_x, run the prefix chosen for z followed by the suffix chosen for x. The hybrid (z, complement x) satisfies every query of the two fragments. The state v joins them into an accepting path, even when other nondeterministic branches reject. Soundness forces x to be a subset of z.

Give x the polynomial p_x(T) that multiplies T_i over i in R_x with x_i=1, and (1−T_i) over i in R_x with x_i=0. Its values are exactly the indicators of agreement. The matrix with entries p_x(z) has diagonal one. In increasing order of support size, with common arbitrary tie-breaking for rows and columns, entries in a row can occur only at or to the right of its diagonal. Hence its rank equals |F_v|. All rows lie in the span of the evaluations of squarefree monomials of degree at most r, which has at most V(m,r) generators. This proves the bound.

**Attainment at one state.** Choose the family of all x of weight at most r. A left scan routes exactly these inputs to v. After v, scan the right names, requiring left bit i to be one whenever the right bit i is zero. Reject before querying more than r such names. This accepts all valid inputs with a light left side and no invalid inputs. Additional branches can handle all other left inputs, e.g. store the full left string in prefix states. Thus the claimed local maximum occurs inside a program for the whole predicate. A separate covering-code construction in SelectorShells.md approaches the global state lower bound to within a polynomial factor.

If the prefix has read every left selector, all suffix probes of left names are rereads. Without this assumption first-time suffix probes count toward r as well. Bounding only repeated names on a free-order path gives no such bound on r.

## Both sides of the cut can probe across it

Use the same fixed matching and partition, but permit the prefix on diagonal z to query up to a distinct right names A_z and the suffix on diagonal x to query up to b distinct left names B_x. Unbounded queries on the local side are allowed. Fix one such path per diagonal assigned to state v.

**Claim.** |F_v| ≤ min(2^m,V(m,a)V(m,b)). In particular, the same splice argument has content for imperfect separation. The product bound is an upper estimate on capacity. Sharpness for positive a and b is open in this note.

**Proof.** Use rows z and columns x. In the hybrid, the prefix transfers iff z and x agree on A_z, and the suffix transfers iff they agree on B_x. Form M_zx as the product of these agreement indicators. M has diagonal one and M_zx nonzero implies x ⊆ z, so it is triangular in a common cardinality order. Each row-specific first indicator as a function of x has an expansion Σ_I c_zI x^I with |I|≤a. Each column-specific second indicator as a function of z has an expansion Σ_J d_xJ z^J with |J|≤b. Their product is the sum over (I,J) of (c_zI z^J)(d_xJ x^I). Each term has rank at most one, giving the claimed bound. The accompanying script checks this expansion on path-dependent sample masks. The argument is over the rationals and holds for signed queries.

## What remains for the clique family

A free-order matching checker can query x_i then y_i for each edge and forget both answers. It needs O(m) states and zero rereads. After half of these pairs it has queried right bits on half the edges and still needs left bits on the others if it scans both endpoints. Thus an ordinary bound on repeated selectors does not imply a useful cut in a prescribed left/right partition. On the other hand, if an induced matching in a source graph is fixed, setting all other vertex bits to one restricts the cover question exactly to this matching. To obtain a lower bound for a free-order hard family one must still find compatible cuts and control how many different matching layouts or records are needed. A matching chosen independently on every witness does not justify adding capacities measured on different sets of inputs. The prior signed polynomial upper bound for the project's 90% regime continues to apply.

## Priority and relevance of 9/4

Samei, Semukhin, Yang and Zilles (2014) establish the same binomial-volume bound for concept classes of recursive teaching dimension at most r. Remove the sets in decreasing order of cardinality here. When x is reached it has no proper superset remaining, so R_x distinguishes it from every other remaining set. Thus the abstract one-sided bound is a direct corollary of that paper. The polynomial proof above is given for transparency. Razgon's prior work connects matchings, splicing and branching programs. We make no priority claim for these branching-program consequences or the two-sided formulation. The argument borrows a question about preserving independent choices under compression. It uses no matrix multiplication theorem and derives no arithmetic exponent.

* Samei et al., Algebraic methods proving Sauer's bound for teaching complexity (2014), https://doi.org/10.1016/j.tcs.2014.09.024
* Razgon, On the read-once property of branching programs and CNFs of bounded treewidth, https://arxiv.org/abs/1411.0264
* OpenAI, The matrix multiplication exponent is nine fourths, November 24, 2026, https://github.com/openai/math/tree/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026

## A consequence beyond matching

The covering-code construction applies to any predicate that already has an s-state checker reading the pairs (x_i,y_i) in index order. In its second phase, simulate that checker using each reconstructed left bit and the actual right bit, retaining the distance counters as well as the checker state. Only finish accepting after the distance count is verified. The resulting left-first program has size poly(m) s 2^m/V(m,r). This also explains the matching lower bound as a worst-case cost of forcing an initially paired scan into this phase order. A program allowed to choose a good order can avoid the cost.

## Exact finite test

For m=3 and r=1 the volume bound allows four diagonals per state. Nevertheless the minimum is three states. Suppose two states suffice. They partition the eight diagonals into two admissible classes of four. In the class containing 111, its certificate must be a single coordinate, say the first. All three other members of this class must have first bit zero. The other class therefore contains 100, 110 and 101, together with a remaining left word w starting with zero. For 110, distinguishing 100 forces the second coordinate as its certificate, and w must have that coordinate zero. For 101, distinguishing 100 likewise forces the last coordinate and makes it zero in w. This gives w=000. Back in the first class, 011 must then distinguish both 001 and 010, which no single coordinate can do. The three-class partition {000,001,011,100}, {010,101}, {110,111} attains the bound. Each class is implemented by recognizing class membership in the prefix, guessing a member x in the suffix, testing its certificate, and requiring every right bit outside x to be one. This construction accepts exactly the required pairs. It concerns the number of states at the boundary, with arbitrary internal state counts.

The general one-sided width theorem and two-sided per-state theorem have Lean proofs, as do both three-edge finite certificate tests. The covering-code upper bound and its asymptotics have written proofs and finite tests. Run verify.sh in the extracted folder with Lean 4.36.0 via elan, git and Python 3.10+. The script uses the pinned Mathlib and its public cache. The included logs record kernel replay in the project environment.
