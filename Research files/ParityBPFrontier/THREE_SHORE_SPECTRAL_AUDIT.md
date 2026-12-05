# Three-shore spectral separator inequalities: matrix multiplication audit and transfer

Research draft, 2026-12-04. Depends on the symmetric extremal spectral point established in the cited OpenAI preprint. The new separator statements below are written proofs, not kernel-checked Lean theorems. No global superpolynomial lower bound is claimed.

## Source and scope audit

Inspected source revision 3344da59991ed94f9ba711217b29c1d760badfa6 of openai/math:

- [README and theorem scope](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/README.md)
- [Tensor prices and transport](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/background.tex)
- [Extremal symmetric price, final corollary](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/contact.tex)
- [Exact exponent Lean statements](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/OAI/LinearAlgebra/SpectralBooks/ExactExponent.lean)
- [Formalization scope](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/107.md)

The paper's Theorem square gives omega=9/4 over every field, and its corollary extremal-price supplies a scale-one spectral point whose three wire rates equal 3/4. The latter, not merely an analogy with fast multiplication, is the mathematical input to this note. The Lean square and rectangular exponent statements concern formal division-free arithmetic programs. We have inspected their statements, not independently replayed the source kernel or audited every imported dependency.

The proof architecture uses price extensions (including joint closures), valued lifts and synchronization, fermionic fusion and sphere prices, incidence expansion, sorting, local concentration, and batched tensor-network compression. In particular, synchronization, sphere-cap saturation, sorting, and the shaving theorem have the strict hypothesis omega<9/4. One must not invoke these conditional steps as unconditional compression algorithms after accepting omega=9/4. The unconditional extremal-price corollary has no such hypothesis. Its precise content is a multiplicative, restriction-monotone, direct-sum additive invariant, not a generic norm on Boolean functions. Its subadditivity under ordinary tensor addition follows by local block addition. The graph/spectral geometry in these manuscripts is not the same as binary adjacency rank in our earlier existential branching-program lower bound.

## 1. Separator inequality

Let P be a syntactically multilinear algebraic branching program over F2, or more generally over a field where the cited symmetric spectral point exists. The polynomial is a sum of path products. At a first-hit vertex separator C, write f=sum_{v in C} P_v Q_v, where P_v counts prefixes whose first hit is v, and Q_v counts all suffixes. Set U_v to the union of variables on all original source-to-v paths. Every variable in a suffix lies outside U_v, by syntactic multilinearity and concatenation. This remains valid on any of the selector-pruned subgraphs in README.md.

Partition the surviving variables into three disjoint groups G_1,G_2,G_3. Let p_i(v)=|G_i intersect U_v| and q_i(v)=|G_i minus U_v|. The multilinear coefficient tensor of a polynomial uses the basis (1,x) at each variable, and groups those binary factors into three parties. For the factors P_v,Q_v, their local dimensions are at most 2^{p_i},2^{q_i}, respectively, with unused variables padded by the vector for the constant term. These embeddings preserve spectral value by local projection and inclusion. Because their variable supports are disjoint, their product tensor is exactly their tensor product grouped at each party (up to local permutations).

Let phi be the cited symmetric spectral point: an identity wire of dimension d between any two parties has value d^{3/4}. For a tensor with local dimensions at most 2^{b_i}, prepare its full coefficient vector at one party and apply it to the two wires sending indices to the other parties. This is a local restriction of the product of the two wires, giving phi(T)<=2^{(3/4)(sum_i b_i-max_i b_i)} by choosing the party with largest b_i. This argument requires no unproved central-site placement or extension. For the zero tensor the same inequality holds.

Consequently

    phi(f) <= sum_{v in C} 2^{(3/4)L_v},
    L_v = sum_i(p_i(v)+q_i(v))-max_i p_i(v)-max_i q_i(v).

For a matching polynomial f=product_{ij in M}(x_i+x_j), each split pair is a dimension-two wire: its two-by-two coefficient matrix is an invertible anti-diagonal matrix. Each pair internal to a group is a nonzero local vector, of value one. Thus if a,b,c pairs cross the three respective pairs of groups, phi(f)=2^{(3/4)(a+b+c)}. The displayed separator inequality is necessary for all three-shore placements and all first-hit separators, including those of exact selector coefficient restrictions. In the hybrid peeling hierarchy from README.md, assign every peeled pair across different parties and all residual data variables to one party and residual selectors to another. The residual coefficient matrix has rank Cat(r) by that note's Catalan basis argument; it is locally equivalent to a wire of dimension Cat(r). Thus for k peeled pairs the exact spectral value is (2^k Cat(r))^{3/4}, independent of how the peeled crossing pairs are distributed. The resulting three-shore capacity bound is

    sum_{v in C} 2^{(3/4)L_v} >= (2^k Cat(r))^{3/4}.

This is a multiway extension of the earlier hybrid-rank necessary condition, not a multiplication of lower bounds from separate cuts.

## 2. Strict separation from ALL ordinary support-only bipartition tests

For each integer a>=1, take three groups A,B,C, each of size 2a, with a matching having a edges between every pair of groups. Its coefficient tensor is locally equivalent to T_{2^a} (the square matrix multiplication tensor). Its symmetric spectral value is 2^{9a/4}. Such a matching can also be obtained by fully peeling a noncrossing matching of 3a pairs and then assigning each pair's endpoints to the prescribed two groups. The group assignment is external to the original cyclic ordering.

Fix a linear order within each group. Take a separator support family consisting of one full group and a prefix of a different group (all six ordered choices, all prefix lengths 0 through 2a). The family has at most B_a=6(2a+1) supports.

**Every ordinary bipartition rank capacity test passes.** Color the variables by +1 on one shore and -1 on the other, with total signed sum D (not necessarily zero). Let d(U) be the signed sum on U. The full two-shore rank capacity of a product on disjoint supports U and its complement is

    2^{(6a-|d(U)|-|D-d(U)|)/2}.

It equals the maximum possible rank 2^{(6a-|D|)/2} exactly when d(U) lies in the interval joining 0 to D. By exchanging the signs, assume D>=0. If any whole group has sum in [0,D], it is already a suitable U. Otherwise, all group sums are strictly negative or strictly above D, and both signs occur (since their sum is D). Choose two groups of opposite sign, using the group of smaller absolute sum as the whole group. As the prefix of the other group grows, its signed sum changes by steps of size one from zero to that group's total. It must pass through the negative of the whole group's sum. This yields d(U)=0. Therefore at least one term attains the full rank capacity for every bipartition. Since the target polynomial's rank cannot exceed that capacity, every sum-of-support-capacities bipartition inequality holds, regardless of the actual matrix rank of the target. This does not assert that arbitrary coefficient factors of the indicated supports can realize the target.

**The three-shore test fails exponentially.** For each support U, one group lies entirely in U, another entirely outside U, and the last is split. Hence max_i p_i=max_i q_i=2a and L_v=6a-4a=2a. Every term has spectral value at most 2^{3a/2}. To reach the target spectral value 2^{9a/4}, a separator with only supports of this form needs at least 2^{3a/4} terms (including repeats). But the family has only O(a) supports. The inequality B_a<2^{3a/4} holds at a=10 and thereafter: after taking fourth powers it is the integer inequality [6(2a+1)]^4<2^{3a}; the successive ratio on the left is ((2a+3)/(2a+1))^4<8 for a>=10.

These supports are realizable as a separator in a syntactically multilinear DAG: use parallel disjoint paths, each processing U followed by its complement, with a separator state at that boundary. This does not make that DAG compute the target matching polynomial. The conclusion is precisely nonimplication of the new inequality by the old support-only rank inequalities on a separator. It is not a general lower bound on matching polynomials (which in fact have small read-once ABPs processing paired variables consecutively).

## 3. Cross-audit with the earlier project

- The selected-minor theorem and ordinary rectangle bounds use binary matrix rank; the symmetric spectral invariant operates on a three-party coefficient tensor. It extends the parity/ABP frontier, not automatically the existential NBP argument or its survival probabilities.
- A three-way price is additive on tensor products and subadditive on sums; a product of three ordinary flattening ranks is not known to satisfy the latter. This is why the new test is legitimate.
- The earlier claim in the supplied localization notes that every pair of large shores in a unique-neighbor expander has linear cross-rank needs an additional hypothesis on the particular shores. For any maximum-degree-d graph and small enough delta, choose I of size delta*n and J outside I and its neighborhood; e.g. when (d+2)delta<1, both shores can have size delta*n and their cross matrix is zero. Unique-neighbor expansion into the entire opposite vertex set alone does not rule this out. This observation does not invalidate the verified balanced-cut rank theorem, which has a different mixing hypothesis.
- The other 123 audited declarations in Formal/BranchingProgramCore are unchanged. Neither the three-shore lemma nor its external spectral premise is presently kernel-verified here.
- A global breakthrough would need to prove a common small syntactically multilinear DAG cannot satisfy these new constraints across many selector restrictions, orientations, and separators. A single matching remains easy, and different separators cannot be multiplied as if their costs were independent. Historical priority of the specific support-test separation is not established. The next concrete target is a simultaneous constraint analysis on shared supports, including actual nonzero coefficient factors, rather than merely testing individual separators.

## 4. Reproducible finite checks

Run node verify_three_shore.js. This performs exhaustive tests for a=1,2,3 (266,304 bipartitions, including unbalanced ones), 4,000 deterministic pseudo-random larger bipartitions, 61,200 support-dimension checks, and exact integer separation certificates. No floating-point arithmetic is used for the separation certificate. Tests corroborate the combinatorial proof; they do not validate the external spectral theorem.
