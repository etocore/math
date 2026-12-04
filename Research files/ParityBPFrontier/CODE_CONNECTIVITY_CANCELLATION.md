# Code connectivity and long-range coefficient cancellation

2026-12-04 research note. This is a written mathematical result about arbitrary syntactically multilinear ABPs over F2, conditional only on the specified graph expansion property for the explicit family. Classical LPS graphs supply that property. It is not an unrestricted superpolynomial parity-BP size lower bound, a solution to Volk's cubic milestone, a new proof of P versus NP, or a historical-priority claim. No Lean code or CI is changed. The purpose is to identify a global, actual-coefficient obstruction rather than another support-only necessary condition.

## 1. Uniform block structure of a linear or affine code

For a binary linear code C in F2^N of dimension k, write F_C(z)=sum_(c in C) z^c, where z^c is the squarefree monomial with exponent vector c. For a cut U,V of its coordinates, let C_U and C_V be the subcodes supported entirely in U and V. Define

  lambda_C(U)=k-dim C_U-dim C_V.

The relation C between U- and V-coordinate strings is a disjoint union of 2^lambda complete rectangular blocks, each of row size a=2^dim C_U and column size b=2^dim C_V. Indeed, use the cosets of C_U+C_V in C. Each coset is a rectangle, and distinct cosets have disjoint row and column projections: equality of one shore's coordinates puts their difference in the opposite shortened code. Translation proves the same for every affine coset. The binary matrix of this relation has rank exactly 2^lambda.

The support R of a disjoint-variable product P(U)Q(V) is a rectangle. Let t=|R| and g=|R intersect C|. Each of its rows contributes at most b codewords, each column at most a. Thus

  g^2 <= ab*t = 2^(k-lambda_C(U))*t.

This is exact and uses actual coefficients after cancellations internal to P and Q. The bound is tight as a relation/sparsity inequality: take the full cross product of the row and column sets of any fixed number of entire code blocks.

## 2. Rank-aware strengthening, including cancellation within groups

For an arbitrary matrix M over F2 on the same cut, put R=rank M, t=nnz M, g=number of its nonzero entries on the code relation. Then

  g^2 <= R*ab*t.                                             (1)

Proof of the required rank-sparsity lemma: if a square matrix has g nonzero diagonal entries and t nonzeros in all, restrict it to the g diagonal indices. If row i in this principal submatrix has d_i nonzeros, retain i in a random ordering when it precedes every other column index of a nonzero entry in its row. The probability is 1/d_i. The retained principal submatrix, ordered by that ordering, is upper triangular with nonzero diagonal: a nonzero retained off-diagonal entry in row i points to a later index. Hence rank >= sum_i 1/d_i >= g^2/sum_i d_i >= g^2/t. The zero-diagonal case is trivial.

Now select independently one uniform row and one uniform column from each equal-sized code block. The resulting square submatrix has rank at most R; its expected number of nonzero diagonal entries is g/(ab), and its expected total nonzeros is at most t/(ab), since every entry between two code-block shores is sampled with probability 1/(ab). Apply the rank-sparsity lemma and Jensen to obtain (1). This also proves the statement for affine codes. No tensor spectral premise is needed.

## 3. Every balanced-support separator, arbitrary variable order

Normalize a trimmed syntactically multilinear ABP to one-variable affine labels (or constants). Let U_v be the union of variable labels on all source-to-v paths. Its prefix polynomial uses only U_v, and every suffix variable is outside U_v: concatenation would otherwise read some variable twice. The supports are monotone under inclusion along edges. U_source is empty, and U_sink is the full universe if every variable occurs in the target polynomial. Assume N is even.

Every path crosses exactly one edge e=(u,v) with |U_u|<N/2<=|U_v|. Decompose exactly as F_C=sum_e P_u ell_e Q_v. Choose any nested balanced cut W_e satisfying U_u subset W_e subset U_v. The edge label uses at most one variable outside U_u, disjoint from suffix variables, and can be attached to whichever side contains that variable. Thus write H_e=P_e Q_e as a product across W_e, even when the supports jump over the midpoint. Padding unused coordinates by constant-term basis vectors causes no problem. There are at most S separator terms, where S is the original edge count. All coefficients are reduced modulo two before their supports are counted.

For any such sum of disjoint-variable products computing F_C, let g_e=|supp H_e intersect C| and t_e=nnz H_e, T=sum_e t_e. Every target monomial occurs an odd number of times, so G=sum_e g_e>=2^k. By Cauchy-Schwarz and Section 1,

  2^(2k)<=G^2<=T * sum_e 2^(k-lambda_C(W_e)).

Put B=sum_e 2^(-lambda_C(W_e)). Then T/2^k>=1/B. If every balanced cut has lambda>=r, then B<=S*2^(-r) and T/2^k>=2^r/S. Define the coefficient cancellation fraction chi=1-2^k/T: since the field is F2, (T-2^k)/2 is exactly the number of coefficient pairs cancelled between the terms, including repeats of a true monomial. Hence S>=(1-chi)*2^r. This counts coefficient incidences, not computation operations or paths.

More strongly, the off-code incidence count L=T-G obeys

  L >= 2^k * max(0,1/B-1).

For B<=1 use L>=G^2/(2^k B)-G=G*(G/(2^k B)-1)>=2^k*(1/B-1); for B>1 use L>=0.

### Grouped form

Group separator terms arbitrarily and add all terms within each group before taking support. Denote the resulting polynomials by H_j. Choose a cut W_j for each group, and let R_j be its actual coefficient-matrix rank across that cut. Use Section 2 in place of Section 1. Every conclusion about T and L holds for the grouped terms with

  B_group=sum_j R_j * 2^(-lambda_C(W_j)).

In particular, if each original term of group j factors across a cut at distance <=b from a common balanced cut W_j, then R_j <= (# terms in group j)*2^b. Here distance between unordered cuts is min(|U symmetric_difference W|, |U symmetric_difference W^c|). Orient the two sides of each product so the first distance is minimal. Reassigning a coordinate to the other side multiplies the rank ceiling by at most two (expand the binary coefficient register); equivalently split each of the two factors across its intersection with W_j, and multiply their rank ceilings. Rank subadditivity completes the claim. Thus B_group<=S*2^(b-r), and after all within-group cancellations,

  T_group/2^k >= 2^(r-b)/S,
  L_group >= 2^k * max(0,2^(r-b)/S-1),
  S >= (1-chi_group)*2^(r-b).                                (2)

This permits arbitrary actual coefficient cancellations inside each local cluster of cuts, and even uses the actual rank R_j rather than its structural ceiling.

## 4. Explicit expander-code family

Let A be the binary adjacency matrix of a simple 6-regular graph on m vertices satisfying the centered zero-edge mixing inequality

  36|X||Y| <= 20(m-|X|)(m-|Y|) when there are no edges X to Y.

Connected nonbipartite 6-regular LPS Ramanujan graphs supply it: the squared norm of their centered adjacency action is at most 20, and the centered indicator calculation is the same as the existing SpectralMixing proof in our project. This use is of the classical LPS construction, not a new verification of that construction. For example use fixed p=5 and sufficiently large primes q=1 mod 42000, as in the prior formal family argument. Reference Lubotzky, Phillips, Sarnak, Ramanujan graphs, Combinatorica 8 (1988), 261-277, https://doi.org/10.1007/BF02126799.

Define C_A={(u,Au):u in F2^m}, N=2m, k=m. Its Boolean evaluation F_C(x) equals the parity of the number of codewords with support contained in the active input coordinates. These codewords form a linear subspace. Its cardinality is odd iff it is the zero subspace. Since C_A=kernel[A|I], F_C(x)=1 exactly when the active columns of [A|I] are independent. Gaussian elimination evaluates this explicit function in polynomial time. Every data coordinate occurs in the monomial for u=e_i; every output coordinate occurs in some such monomial since no adjacency row is zero. In particular U_sink is full.

A balanced cut W chooses data positions I and output positions J with |I|+|J|=m. Rank-nullity gives

  dim C_W=|I|-rank A[J^c,I],
  dim C_(W^c)=|I^c|-rank A[J,I^c],
  lambda_C(W)=rank A[J^c,I]+rank A[J,I^c].

The two submatrices are square, of orders |I| and |J|. For a square submatrix with row and column sets of size am, its all-zero rows B have no neighbors in the column set. The zero-edge inequality gives |B|/m <= 5(1-a)/(5+4a), even if the original row and column sets overlap. Thus its nonzero row count is at least m*g(a), where g(a)=max(0,a-5(1-a)/(5+4a)). Each basis column has at most six nonzeros, and the union of their supports contains every nonzero row. The rank is at least m*g(a)/6.

We prove g(a)+g(1-a)>=3/11:
- If max(a,1-a)>=4/7, use the monotonicity of a-5(1-a)/(5+4a) and its value 33/119 at 4/7, strictly exceeding 3/11.
- Otherwise a in [3/7,4/7], so t=a(1-a)>=12/49. Dropping the max(0,.) only decreases the sum and gives 56t/(45+16t)>=224/799>3/11.

Therefore for every balanced cut

  lambda_C(W)>=m/22=N/44.

Use r=N/44 in (2). This gives an exponential lower bound in the cancellation-free case, and a size-versus-actual-cancellation tradeoff for all syntactically read-once parity BPs, with arbitrary order and support jumps.

## 5. Heavy cancellation must connect macroscopically different cuts

Form a graph on the actual separator terms (before grouping). Connect e,f when their supports share more than tau off-code monomials. Group by connected components of this graph and cancel inside each. Every off-code monomial remaining in a component must occur in an even number of the resulting component polynomials. If it occurs in l positive components, then l<=2*binom(l,2); each such pair of components contains at least one original pair of terms sharing this monomial. Thus

  L_group <= 2 * sum_(e<f, different components)
                     |(supp H_e intersect supp H_f) minus C|
          <= S(S-1)*tau.

If every component has cut diameter <=b in the unordered cut metric, choose any one of its cuts as representative and apply (2):

  S(S-1)*tau >= 2^k * max(0,2^(r-b)/S-1).                    (3)

At tau=2^k, S^3<2^(r-b) contradicts (3), because S^2(S-1)+S<=S^3. For C_A choose b=N/88. Any program with S<2^(N/264) must therefore have a heavy-cancellation component of diameter >N/88. That is, a chain connects two balanced variable partitions differing, even after possible reversal, on linearly many coordinates; each successive pair of terms shares more false monomials than the entire target polynomial has true monomials. In particular this is necessary for polynomial-size programs at large N. This conclusion does not claim that the chain has exponentially many edges or that the cancellation overlaps cost exponentially many operations.

## 6. Simultaneous affine restrictions

Pin an arbitrary h coordinates of the exponent vector to 0 or 1, i.e. coefficient restriction, not evaluating a Boolean input. A nonempty restricted code, with pinned coordinates removed, is an affine coset of a subcode D of dimension k'>=k-h. For any original cut W its shortened dimensions in D are no larger than those in C: lifting a surviving code difference inserts zeros in pinned coordinates. Hence lambda_D(W restricted to surviving coordinates)>=lambda_C(W)-h. A pin applies to only one side of every original product factorization and commutes with the separator sum. Distances between cuts cannot increase under removing coordinates, when the same orientation is used. Thus the grouped theorem and heavy-overlap proof hold for every nonempty restriction, with 2^k replaced by 2^k' and r replaced by r-h. No additional states or global selector functional is needed for this argument.

In particular, for C_A all restrictions pinning h<=N/88 coordinates retain a connectivity guarantee >=N/88 at the original balanced separators. The restrictions are simultaneous statements about one original computation, not multiplicatively independent size bounds.

## 7. Connection to Volk's original matching polynomial

For a fixed selector B, the matching coefficient product_(ij in M_B)(x_i+x_j) has monomial support equal to the affine code x_i+x_j=1 for every matching pair. It has dimension m (2m data coordinates), and lambda(U) is exactly the number c_U(B) of pairs split by U. Apply Section 3 after extracting B, using the original data-support midpoint separator and its nested balanced data cuts. The exact necessary inequality for that coefficient is

  T_B >= 2^m / sum_e 2^(-c_(W_e)(B)),

where T_B is the actual sum of coefficient masses after selector coefficient extraction. This holds for every B at once; summing over B gives a legitimate joint bound on the total mass, not on separate copies of the program. A single matching can admit cuts with zero crossing count, so there is no uniform linear connectivity bound here. This is why the expander-code target is useful: it enforces a global connectivity bound without having to prove an unestablished selector-distribution lemma.

The previous three-party and matrix-unit restrictions remain valid research directions. The present note avoids the external matrix multiplication spectral premise and supplies a different quantitative necessary condition on the actual coefficients. To reach an unrestricted superpolynomial lower bound one must turn the heavy-cancellation chain property into a lower bound on computation resources (or rule out such chains in small minimum-size programs). Enormous coefficient cancellation can occur in small ABPs, so that step cannot be assumed. We have not proved it.

## 8. Checks and priority

The proof is mathematical. Brief exact finite checks: all 67 linear subspaces of F2^4, every 2+2 coordinate cut, and every pair of row and column support subsets (102,912 rectangle checks); 2,832 nonempty one-coordinate pin checks of connectivity loss; all 65,536 binary 4x4 matrices for three equal-block relations (196,608 rank-aware inequalities). All passed. The rational graph constants 33/119 and 224/799 were compared exactly against 3/11. These checks are not Lean proofs.

The code connectivity function is classical matroid connectivity. Coefficient correlation and cancellation-limited lower bounds have substantial prior literature: see Ran Raz and Amir Yehudayoff, Multilinear formulas, maximal-partition discrepancy and mixed-sources extractors (2011), and the literature on monotone arithmetic lower bounds from codes. Volk arXiv:2607.05944 Section 5 remains the open unrestricted parity-BP milestone. The explicit expander-code tradeoff, rank-aware clustering and heavy-overlap conclusion are the concrete results of this note. Historical novelty of these combinations has not been established by the targeted search. Do not infer it from the tests or the written proof.
