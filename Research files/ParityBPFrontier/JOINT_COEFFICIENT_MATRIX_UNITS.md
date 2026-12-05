# Joint selector coefficient algebra and explicit matrix multiplication restrictions

Research note, 2026-12-04. Written proofs; the algebraic restrictions are over F2. The spectral consequences use the symmetric three-party spectral point in the November 24, 2026 OpenAI preprint. No new general parity branching-program lower bound or historical-priority claim. No Lean or CI changes.

Sources: Volk, arXiv:2607.05944, Definition 2.3 (the RSY matching polynomial), Claim 2.6 and Section 5. OpenAI, The matrix multiplication exponent is nine fourths, source revision 3344da59991ed94f9ba711217b29c1d760badfa6, build/background.tex and the extremal-price corollary at the end of build/contact.tex. See THREE_SHORE_SPECTRAL_AUDIT.md and GLOBAL_THREE_SHORE.md in this branch. The permutation image and noncrossing bases are classical representation-theoretic objects related to Temperley–Lieb theory; the proposed use here is in joint selector coefficient accounting.

## 1. Exact coefficient algebra

For N=2m data sites and N selector variables, let F_N=sum_(|B|=m) y_B product_(ij in M_B)(x_i+x_j). M_B is the cyclic adjacent-cancellation matching. Group even data sites as L, odd as R, and all selector variables as Y. Each local variable contributes a two-dimensional coefficient space with basis 1,x. Each noncrossing perfect matching joins opposite parity sites, since the points inside each chord must be paired internally. Complement the column subset index on R. Each matrix M_B of f_B is now a permutation operator on W=(F2^2)^tensor m: the subset of selected L positions equals the matched image of the complemented R subset.

The slice space A=span_B M_B equals the image of the group algebra F2[S_m] on W. To prove the nontrivial inclusion, start with any permutation matching, allowing crossings. For four cyclically ordered endpoints a,b,c,d, the characteristic-two identity

  (x_a+x_c)(x_b+x_d)
  = (x_a+x_b)(x_c+x_d)+(x_a+x_d)(x_b+x_c)

uncrosses the indicated crossing. For any other chord, its endpoints belong to four open arcs between the four chosen endpoints. In the original pairing, endpoints in the same arc cross zero of the chosen chords, those in adjacent arcs cross one, and those in opposite arcs cross two. In either resolved pairing the numbers are at most these. The crossing between the chosen chords disappears. Thus both terms strictly decrease total crossing number, and induction expresses every permutation matching polynomial in the span of the noncrossing matching polynomials. Every noncrossing matching is realized by a selector B comprising its smaller endpoints in linear order: recursively remove innermost pairs, using the order-independence of adjacent cancellation. Complementing R columns is a common linear map, giving the asserted equality of matrix spaces. In particular A is an algebra.

The same straightening argument shows that the coefficient vectors of all perfect matching polynomials on 2k ordinary variables span a space of dimension D=Cat(k)=binom(2k,k)/(k+1). The noncrossing matchings are a basis: under lexicographic order favoring earlier variables, their leading monomials are the smaller endpoints, which determine their matching by stack pairing. Distinct leading monomials give independence, including in characteristic two. This also gives dim A=Cat(m), consistent with the prior data-selector flattening rank.

## 2. Near dimension-optimal embedded matrix multiplication

Write m=2k+l. Let s_j be the permutation swapping positions 2j-1,2j for j=1..k in W. On the two involved bit coordinates, I+rho(s_j)=v v^T, v=e_01+e_10: it kills e_00,e_11 and sends both e_01 and e_10 to v. Hence the algebra A contains

  Q=product_(j=1)^k (I+rho(s_j))=(u u^T) tensor I_(2^l),  u=v^tensor k.

Permuting the first 2k coordinates yields orbit vectors u_i that are precisely the matching coefficient vectors. Choose D=Cat(k) linearly independent ones. By multiplying Q by permutations on either side, A contains all (u_i u_j^T) tensor I_(2^l). These D^2 matrices are linearly independent (outer products of independent vectors, with a common nonzero identity factor).

For each i,j choose a functional lambda_ij on the selector leg whose contraction with F_N yields that matrix. This is possible by the definition of A. A linear map on each of the first two parties sends u_i tensor e_s to e_i tensor e_s; extend from their independent span to the full space. The selector map has coordinate functionals lambda_ij. Together the three local maps produce exactly

  sum_(i,j=1..D, s=1..2^l) e_(i,s) tensor e_(j,s) tensor e_(i,j),

the rectangular matrix multiplication tensor T_(D,2^l,D) up to leg permutations. This is an exact tensor restriction, not a degeneration.

In particular at m=4k, l=2k, D<=2^(2k); truncate the common identity to D. The three-party coefficient tensor of F_(8k) restricts to T_D. Since Cat(k)>=4^k/((2k+1)(k+1)), D is within a polynomial factor of 2^(2k), the maximum possible square side allowed by the 2^(4k)-dimensional data legs. This bound is on the compressed family of selector combinations, not an assertion that it is stronger than the original F_N's full data-selector rank.

All three flattenings of T_D have rank D^2. Under the cited nine-fourths theorem its tensor rank is >=D^(9/4). Thus a common rank-one matrix dictionary spanning the compressed D^2 selector slices must have at least D^(9/4) entries, a factor D^(1/4) beyond the flattening-rank lower bound on the dictionary. Indeed, a dictionary of R rank-one matrices with slice-specific coefficients is exactly a decomposition of the three-party tensor into R simple tensors. The source's spectral point also assigns T_D value D^(9/4).

These facts alone do not bound unrestricted ABP size: a polynomial-size syntactically multilinear ABP can create exponentially many simple tensors by concatenating products. An arbitrary local map on all selector coefficients need not respect ABP variable supports. The next section gives a constant-size local projection with a rigorously accounted separator cost.

## 3. Explicit ten-site gadget: four two-bit one-hot projections

Index ten consecutive cyclic data sites 0,...,9. Group even x indices in party A, odd x indices in party B, and all y in C. A coefficient pin is the linear functional selecting the basis vector e_1 (forced monomial inclusion) or e_0 (forced monomial exclusion); this is not ordinary substitution to 1. Pin y0,y2,y8 included and y6,y7,y9 excluded. Require exactly one of y4,y3 and exactly one of y5,y1 by coordinate projection onto the one-hot subspaces of those two pairs. Pin x0,x5 included and x3,x6 excluded. Require exactly one of x2,x4 and exactly one of x7,x1 by the analogous two one-hot projections.

There are just four retained selector monomials (the y8 factor is common). Below are the matchings on sites 0..7 and the remaining x coefficient after all specified projections; each also has the independent pair (8,9), not shown in the last column.

| free selector pair | matching on 0..7 | surviving x monomial |
|---|---|---|
| y4 y5 | (0,1),(2,3),(5,6),(4,7) | x2 x7 |
| y4 y1 | (2,3),(4,5),(1,6),(0,7) | x2 x1 |
| y3 y5 | (0,1),(3,4),(5,6),(2,7) | x4 x7 |
| y3 y1 | (3,4),(2,5),(1,6),(0,7) | x4 x1 |

Each listed matching is noncrossing and its smaller endpoints are precisely the selected y indices, including the forced y indices. Therefore these are the actual matching coefficients, not independently chosen matchings. To verify the last column, choose one endpoint of each matching pair, honoring the fixed x inclusions/exclusions and requiring one surviving variable from each of the two free data pairs. There is precisely one surviving choice in each row. The resulting polynomial before identifying the one-hot bases with binary coordinates is exactly

  (x2*y4+x4*y3)(x7*y5+x1*y1)(x8+x9).

After encoding the one-hot pairs, these factors are independent dimension-two identity wires on A-C, B-C, and A-B (the last is anti-diagonal, locally equivalent to identity). This is T_2.

Use K consecutive ten-site blocks. Each retained selector monomial chooses five selectors within each block and has the indicated noncrossing matching entirely internal to its block. The global matching is their disjoint union, by adjacent cancellation. All pins and projections factor across blocks, so the exact restricted coefficient tensor of F_(10K) is T_2^tensor K = T_(2^K). It uses 20K original Boolean variables and six encoded binary indices per block, two at each party. Only single-variable coefficient functionals and four two-variable coordinate projections per block are needed. The four-slice table was checked by exhaustive endpoint choices for the small gadget; the proof for all K is the block factorization.

## 4. Actual factor-aware separator bound with exact seam cost

Let a syntactically multilinear ABP compute F_(10K). At a first-hit vertex separator C write F=sum_v P_v Q_v. Let U_v be its original prefix support union; all suffix variables lie outside U_v. Interpret each factor as a coefficient tensor on its own variables (pad absent variables with the constant-term vector). Apply the pins and pair projections in Section 3 to this decomposition.

A one-hot projector Pi maps e_10,e_01 to the two standard output vectors, killing e_00,e_11. If both input bits lie on one side of U_v, apply Pi to that factor alone. If split, expand Pi as the sum of two terms: each separately contracts the two input factors by the appropriate coordinate functionals and supplies a fixed output vector on its party. This exact expansion has two terms, not four. Its output is fixed on each branch; attaching the vector does not increase spectral value. Let b_v count the split projection pairs (at most 4K); all single-variable pins commute with the factor decomposition. Thus each original product becomes a sum of at most 2^b_v products of actual restricted prefix and suffix tensors P_(v,sigma),Q_(v,sigma), with the fixed local output factors attached. This construction does not presume coefficient projectors preserve the branching program without cost.

For a nonzero three-party tensor A let r_1,r_2,r_3 be its actual flattening ranks (each party versus the other two), and let kappa(A) be the product of the two smallest ranks. Put kappa(0)=0. The tensor lies in the tensor product of the three local marginal spaces of dimensions r_i: project onto each span of partial contractions, and use that these commuting projections fix the tensor. Prepare it at the largest such leg and transmit the other two. With the symmetric spectral point phi whose wire value is d^(3/4), this proves

  phi(A) <= kappa(A)^(3/4).

Now use monotonicity, multiplicativity and subadditivity of phi on the actual projection expansion, and phi(T_(2^K))=2^(9K/4). The necessary inequality is

  2^(9K/4) <= sum_(v in C) sum_(sigma in {0,1}^b_v)
                 [kappa(P_(v,sigma))*kappa(Q_(v,sigma))]^(3/4).

Zero factors contribute zero, so this retains coefficient cancellations; it is not a count of structurally possible paths. This is a concrete joint coefficient-space inequality involving only ordinary flattening ranks of the actual projected factors on the right, with the stronger multiway price on the left. It requires the cited symmetric spectral point, not a conjectured property of products of flattening ranks.

For a coarser purely structural inequality, let p_i and q_i count the encoded binary indices belonging wholly to prefix or suffix in party i, omitting the split pairs whose outputs are fixed after expanding. Each block has six encoded indices, so sum_i(p_i+q_i)=6K-b_v. Actual kappa of a factor is at most 2^(sum p-max p), or the corresponding q expression. If N_v counts branches with both factors nonzero, then

  2^(9K/4) <= sum_v N_v * 2^((3/4)(6K-b_v-max p-max q)),

where N_v<=2^b_v. In particular if all b_v<=b and all nonzero factor pairs have kappa(P)*kappa(Q)<=2^((3-delta)K), then

  |C| >= 2^((3/4)delta*K-b).

This is a conditional separator-size implication, not a proof that arbitrary ABPs admit such a separator. To exploit it we need many gadget placements (or another way of controlling actual factor ranks on a common cut), while charging split projections.

## 5. Necessary caution and next mathematical question

The compressed target itself is a product of independent two-term pair factors, with a read-once ABP of O(K) edges in an appropriate order. Its exponentially large tensor rank cannot imply an exponential unrestricted ABP lower bound. Likewise a universal arbitrary local projection cannot be treated as a same-size ABP transformation. The exact rank inequality above isolates where a genuinely new argument is needed: force joint coefficient-space compression across one separator while limiting the number of split projection pairs, for some member of a sufficiently rich family of restrictions. A single fixed block placement cannot suffice.

The small optional-order topologies that passed support-only tests earlier compute sums of separable products if each path is independent and all edges at each stage are univariate optional choices. Each such path contributes a single tensor product across parties, so local projection preserves rank at most one. Thus T_(2^K) needs at least 2^(9K/4) such independent product components, conditional on the spectral theorem. This is not a bound for shared DAGs, which may represent many components compactly. Generalizing to those DAGs without losing the size bound remains the open research task.

No independent kernel replay of the November 24 spectral proof or Lean verification of this note has been performed. A targeted search did not establish novelty of the restriction construction or the separator application; the algebraic ingredients have classical antecedents. Do not claim the cubic milestone has been achieved.
