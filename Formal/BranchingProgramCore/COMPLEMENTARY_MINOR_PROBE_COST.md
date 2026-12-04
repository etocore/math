# Complementary-minor accounting for signed single-cut exceptions

Status: written theorem and independent exact finite tests, not a Lean verification. This note does not add to the 53 named kernel-audited theorems on main.

## Source and scope

Holtz, The Riemann Hypothesis for humans (30 November 2026), Proposition 5.1, compares the height of a selected image subspace with a sum of relative local exterior-pairing costs. Its arithmetic estimate (A) is not established by that exposition. The following inspected declarations of the Alpöge–Claude compact/readable formal proof at commit 72fead102f663d5c7a407964a13dc0cf9d977207 are relevant:

- [one_determinant](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Heights/OneDeterminant.lean): a height bound for ratios of Gram volumes.
- [HeightLe.nonneg](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Heights/Heights.lean): the product-formula obstruction.
- [det_compressedGramOp](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Rows/LiftVolumeHeight.lean): a compressed Gram determinant identity.
- [weightMinors_neg](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/Lib/General/LinearAlgebra/MinorProducts.lean): complementary minors via Jacobi's identity.

These declarations were read, not imported or rebuilt. The transferable idea is accounting for losses on a selected nondegenerate minor. No p-adic divisibility, RH, or unrestricted complexity theorem is assumed below.

## 1. Exact mask-dependent count

Let f be the parity-guarded zero predicate of a homogeneous binary quadratic form on n variables, with uniform accepted set A. Use the structural signed NBP model in StructuralPaths.lean, quota k=1 and h exceptions on **every structural accepting walk**, including inconsistent walks. Let S be its state count.

Choose consistent accepting paths and balanced cut states as in SingleCut and PositiveException. For one nonempty cut-state class C, choose an anchor giving shores L,R with |L|=m. Let M be the F2 cross-interaction matrix with rows L and columns R. For each input in C, the two cross-probe masks A' subset R and B' subset L have sizes <=h. Fixing both masks and their signed answers gives a hybrid-closed class. Fixing those coordinates removes them from the free rectangle; shore-local terms may change, but the cross matrix becomes M[L\B',R\A']. Thus, using the already verified bilinear rectangle bound, that class has at most

    2^(n-|A'|-|B'|-rank(M[L\B',R\A']))

members. Summing over at most 2^(|A'|+|B'|) assignments cancels the assignment cost. Summing over masks gives

    |C| <= 2^n sum_{|A'|,|B'|<=h} 2^(-rank(M[L\B',R\A'])).

This first conditioning step was already in the project's order-free signed cut research note. The refinement below charges only deletions inside a selected minor, and then accounts for inverse-minor recovery. Unlike the earlier worst-case rank-deficit bound, it preserves the dependence of the loss on the actual masks.

## 2. Complementary-minor rank identity

Let N=M[I,J] be an invertible r by r minor, with I subset L, J subset R (r may be any guaranteed cut-rank lower bound). For fixed masks put D=B' intersect I and E=A' intersect J. Then

    rank(N[I\D,J\E]) = r-|D|-|E|+rank(N^(-1)[E,D]).

Proof: identify the kernel of the retained submatrix with vectors x supported on J\E for which y=Nx is supported on D. The map x -> y is a bijection onto the kernel of the map N^(-1)[E,D] on F2^D. Its dimension is |D|-rank(N^(-1)[E,D]). Rank-nullity on the r-|E| retained columns gives the identity.

Since the retained minor is a submatrix of the actual remaining cross matrix,

    rank(M[L\B',R\A']) >= r-|D|-|E|+rank(N^(-1)[E,D]).

The inverse term recovers double-counted loss. It is classical complementary-rank/nullity linear algebra, not a novel identity.

## 3. A reusable weighted-mask bound

Define

    W(m,h,r) = sum_{a+b<=h} binom(r,a) binom(m-r,b) 2^a,

where binomial coefficients outside their usual ranges are zero. Equivalently, sum 2^|K intersect I| over masks K of size <=h on an m-element shore with r marked coordinates.

Dropping the nonnegative inverse-credit term gives

    |C| <= 2^(n-r) W(m,h,r) W(n-m,h,r).

Retaining it gives the stronger upper bound

    |C| <= 2^(n-r) sum_{A',B'} 2^(|D|+|E|-rank(N^(-1)[E,D])).

If every m-cut has rank >=r, choose an r by r minor separately for each state. The bound is uniform, so summing over states yields

    S >= |A| / [2^(n-r) W(m,h,r) W(n-m,h,r)]
      >= 2^(r-3) / [W(m,h,r) W(n-m,h,r)].

The last step uses the written one-eighth parity-guarded quadratic acceptance density. That density's Lean proof is not yet accepted in PR #6.

The new cost is never larger than the old signed cost V(m,h)V(n-m,h), where V(m,h)=sum_{i<=h} binom(m,i)2^i. It can be strictly smaller. For M=diag(1,0,0), h=1, the ordinary signed factor is 49, the pivot-weighted factor 25, and the actual deletion-rank (equivalently inverse-credit) factor 23.

There is no assumption that the same minor works on every state or that the same mask occurs on every path.

## 4. Exact degree-six parameter improvement

As in CENTERED_CUT_RANK.md, centered mixing plus the sparse row-basis support argument gives binary rank >=n/42 for every balanced cut of a six-regular Ramanujan graph (absolute nontrivial eigenvalue <=2 sqrt(5)). These graph estimates remain written rather than kernel checked.

Use r=floor(n/42). For integer z>=1, the binomial theorem with evaluation at 1/z gives

    W(m,h,r) <= z^h (1+2/z)^r (1+1/z)^(m-r).

For two shores, bound the cost by

    z^(2h) (1+2/z)^(2r) (1+1/z)^(n-2r).

This increases with h and r, so if h<=n/875 and r<=n/42, take z=460 and the exact integer comparison

    460^12 * 462^250 * 461^5000 < 2^124 * 460^5250.

Raising this comparison to the positive power n/5250 gives cost <2^(124n/5250). Since r>=n/42-1,

    S >= 2^(n/5250-4)  whenever h<=n/875.

For h<=n/1000, use z=524 and

    524^42 * 526^1000 * 525^20000 < 2^440 * 524^21000.

Then

    S >= 2^(n/350-4)  whenever h<=n/1000.

Compare the previous written target S>=2^(17n/21000-26) for the same degree-six rank estimate and 0.1% budget. The new written exponent is 60/21000 rather than 17/21000 (about 3.53 times larger). The larger budget 1/875 is about 0.1143% of variables, a 14.3% relative increase over 1/1000. These are improvements to this particular parameter target, not best-known replication lower bounds overall. No clique-gap read-four transfer follows directly.

## 5. Next research and priority

The inverse-credit sum is a matrix rank-generating function. It could be improved using a family of minors: if there is a distribution on invertible r-minors, the rank loss for a given mask is at most the minimum loss over those minors, hence at most its expected loss. This leads to per-coordinate inclusion weights rather than a single marked set. A nontrivial graph-specific packing or distribution of minors would need its own proof; none is asserted.

Classical antecedents: Jukna, Expanders and time-restricted branching programs (ECCC TR05-079, 2005), establishes replication lower bounds via quadratic functions of Ramanujan graphs; Borodin–Razborov–Smolensky (1993) establishes syntactic nondeterministic read-k lower bounds; J. P. S. Kung, A Tutte decomposition for matrices and bimatroids (J. Combin. Theory B, 2006, DOI 10.1016/j.jctb.2005.06.009) treats matrix rank-generating polynomials. The complementary-rank identity is classical. Neither historical novelty of the combined bound nor an improvement over the full prior literature is established.

The companion verify_minor_transfer.py enumerates all 682 binary matrices with 1–3 rows and 1–3 columns, checks 37,448 deletion-mask identities/inequalities and 10,056 aggregated weighted bounds, and verifies both integer comparisons and the strict example. Finite tests are regression evidence, not proof checking. Formal next step: prove the restricted-coordinate rectangle lemma and complementary rank identity in Lean, then integrate the weighted-fiber bound. Keep PR #6's separate density verification intact.
