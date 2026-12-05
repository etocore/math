# November 24 OpenAI repository audit: parity branching programs and affine-code lifting

2026-12-04. Source revision openai/math 3344da59991ed94f9ba711217b29c1d760badfa6. Screened the 761 preprint directory entries and the overview catalogue, then examined the most relevant source sections and scope documents. This is a targeted complexity audit, not an independent review of all 761 manuscripts or a kernel replay of the OpenAI Lean development. The following implications assume the cited OpenAI results; no claim of priority or independent proof of those results.

## Sources that change the research target

1. Paths, trees and grids separate Valiant's hierarchy (Nov 24), build/intro.tex, models.tex, cuts.tex, tree.tex, grid.tex, coda.tex:
https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Paths-trees-and-grids-separate-Valiants-hierarchy-November-24-2026
The manuscript claims all three strict inclusions VF < VBP < VP < VNP over every field. Its binary-tree state sum with q states per edge and h levels has degree-component border ABP lower bound q^Omega(sqrt(h)) for d=2^h-1 <= (log_2 q)^(1/3), and is evaluable in O(d q^3) arithmetic operations. Choose h on the order of log log q and q large. The number M of independent table-entry inputs is between q^3 and d q^3 for h>=3. Hence its Boolean evaluation over F2 is in P and the claimed ABP lower bound is M^Omega(sqrt(log log M)).

Volk, arXiv:2607.05944v1, Definition 1.1 and Section 2, https://arxiv.org/html/2607.05944v1, concerns syntactic read-once parity BPs. Translate a positive query to x_i and a negative query to 1+x_i. The path sum is multilinear and is the unique F2 multilinear representation of the Boolean function. Thus an S-edge parity BP gives an S-edge formal ABP for the tree polynomial. The November claim already implies a superpolynomial lower bound on an explicit P Boolean family in Volk's model, including the proposed cubic milestone. The exponential lower-bound goal is not implied. This exact implication is conditional on the validity of the source theorem, whose independent review has not been established here.

2. Euclidean geometry in the asymptotic spectrum of tensors (Nov 24), build/intro.tex:
https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026
The crucial transfer is the common-price argument in the hierarchy paper's cuts.tex, not just the symmetric three-party price from the matrix multiplication manuscript. Put endpoints of each graph tensor equality wire at opposite unit vectors on a separate axis. The target price is 2|E| log q. For each summand of cut rank R, independently move its supply sites while keeping output terminals fixed. The first-order saving is proportional to sqrt(boundary size) log q, the rank-label transport costs log R per unit distance, and a quadratic movement penalty controls the total gain. All summands share ONE price, so additivity and the mean-width sum inequality control their sum despite different low-rank cuts and cancellations. This directly addresses the issue we had been trying to solve by pairwise overlap accounting for a special graph tensor family. It does not automatically prove the same estimate for the binary graph-of-A code tensor C_A.

3. Circuit lower bounds for Hamiltonian cycle and the permanent (Nov 24), build/intro.tex and batch.tex:
https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026
The manuscript claims degree-component border circuit size exp(Omega((log n)^2/(log log n)^2)) for the directed Hamiltonian cycle polynomial HC_n over every field, and the permanent outside characteristic two. Over F2 permanent=determinant, so do not use its lower bound in our parity model. Batch.tex also gives an exact tensor-network batch lower bound via a signed-counting diagonal argument, but translating that volume lower bound to arbitrary Boolean computation is not automatic.

The scope at https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/379.md distinguishes the formalized exact superpolynomial circuit lower bounds and exact hierarchy separations from the stronger quantitative HC/grid border bounds, which it says remain unformalized. Actual statement files inspected: lean/OAI/Hierarchy/Strict.lean and lean/OAI/Computability/VPVNP/Separation.lean. Do not equate source inspection with successful independent Lean replay.

## A direct affine-code lift of the HC polynomial

This is an elementary reduction developed in the audit. More generally it applies to weighted bounded-arity Boolean verifiers with polynomially many explicitly listed local assignment choices.

Encode a successor function pi:[n]->[n] by binary integers, with a deterministic polynomial-size Boolean circuit checking that pi is one permutation cycle. It can check that the n iterates from vertex 1 visit every vertex exactly once and return to 1, using Boolean multiplexers. Make one slot for each vertex i, with n choices encoding pi(i)=j; make one slot for each verifier gate with its allowed input/output truth-table rows, and an output pin slot. All choices are explicitly listed in polynomial time. Each slot choice specifies its associated bit values, and each wire bit can be identified across all its occurrences. The total number M of choice coordinates is polynomial in n and at least n^2. Let D be the number of slots, also polynomial in n.

For each choice introduce a binary exponent coordinate z_{v,alpha}. Impose:
- For each slot v, sum_alpha z_{v,alpha}=1 in F2.
- For each bit appearing in multiple slots, the XOR of its encoded values weighted by z in each occurrence slot is the same as in a designated first occurrence.
These are affine linear equations Bz=b. They allow selections of three or more choices within a slot; we do NOT pretend that a one-hot condition is linear.

Let A={z:Bz=b} and F_A(x)=sum_{z in A} x^z over F2. Every monomial has degree >=D, since each slot has odd weight. In degree exactly D every slot is one-hot, so all consistency equations enforce genuine gate-bit equality. Each accepted successor map gives exactly one valid local assignment per deterministic gate, with the output true. Conversely, every such one-hot solution is one accepted successor map with the corresponding gate rows. Setting gate/pin slot variables to 1 and renaming successor-slot variables x_{i,j} to X_{i,j} takes [F_A]_D exactly to HC_n. There is no multiplicity or division by the number of starting vertices; HC_n counts the successor map once.

F_A evaluated on Boolean x counts modulo two the solutions of Bz=b with z_i=0 whenever x_i=0. This restricted affine system has zero solutions or 2^d solutions. The count is odd iff it has exactly one solution, decidable by Gaussian elimination. It defines a uniform P Boolean family.

We can instead use a genuine linear code C=ker[B|b], in M+1 exponent coordinates (z,t), because Bz=tb. Then

  F_C(x,t)=F_ker(B)(x)+t F_A(x).

Boolean evaluation F_C is the test that the selected columns of [B|b] are linearly independent; the affine part is F_C(x,1)+F_C(x,0). Thus the old code-independence framework suffices, with a different parity-check matrix from our six-regular adjacency code.

For a read-once parity BP computing F_C on Boolean inputs, the formal path polynomial equals F_C by multilinearity and uniqueness. A size-S ABP becomes an arithmetic circuit of O(S) operations. Two substitutions recover F_A, and taking all homogeneous components through D at each circuit gate by convolution costs O((S+M+1)(D+1)^2) gates. Set the auxiliary variables to 1. The quantitative HC bound in the November manuscript implies S>=exp(Omega((log M)^2/(log log M)^2)), since M is polynomial in n and polynomial overhead is absorbed. The exact superpolynomial source theorem alone also gives a superpolynomial bound. This is an implication of the source lower bound, not an independent lower bound on HC or proof of P != NP. Historical priority of the lift has not been established.

## Path-dependent repeated-variable extension

Take a syntactic parity BP in which every structural accepting path repeats at most h distinct variables, regardless of how often those variables repeat. Expanding the literal factors into monomials preserves that bound for every generated monomial. For each coordinate i let R_i P=(1-x_i)P|x_i=0+x_i P|x_i=1 and D_i=R_i-I. R_i multilinearizes coordinate i, and D_i vanishes on any monomial of degree <=1 in i. The operators for different coordinates commute. Therefore

  ML(P)=prod_i R_i(P)=sum_{B subset [M], |B|<=h} prod_{i in B} D_i(P).

Indeed every omitted product of D_i kills each monomial individually. This works even with different repeated-variable sets on different paths. Expand each D_i into three terms: two substitutions with affine scalar-polynomial multipliers and minus the identity. For each B this gives at most 3^|B| independent copies of the original ABP with substitutions and at most |B| extra affine factors. Parallel sums and series composition give an exact formal ABP for ML(P) of size O((S+h+1) sum_{j<=h} binom(M,j)3^j). No assumption of a static ownership template. ML(P) is the unique Boolean multilinear representation of the target. For the code-independence family above, the logarithm of the overhead is O((h+1)log M). Thus the quantitative HC theorem gives the same exp(Omega((log M)^2/(log log M)^2)) size lower bound for h=o(log M/(log log M)^2), or for h bounded by a sufficiently small constant times that threshold. The exact superpolynomial theorem alone implies superpolynomial bounds for fixed h. This does not cover the original existential acceptance model or semantic read-once parity programs.

## Other screened results and limitations

- Deterministic nonbipartite Ramanujan graphs in every fixed degree (Sept 23), build/sections/introduction.tex, Theorem main, gives a claimed deterministic polynomial-time adjacency-list construction for every sufficiently large even order and fixed degree. For our six-regular project this removes the need to restrict to the arithmetic LPS prime orders, if accepted. The catalogue lists result 178, but lean/docs/178.md was not found in the inspected revision; no internal Lean proof of this construction is established here.
- The Exponential Time Hypothesis is False (Oct 25), build/main_full_version.tex and lean/docs/378.md: claimed exact fixed-k CNF counting in poly space and 2^{O_k(n log log n/sqrt(log n))} times polynomial overhead (sparse case drops log log n); the scope records a weaker but subexponential formalized bound. Distinguish standard ETH from the stronger Weak ETH condition in docs/379.md. Neither gives P=NP.
- docs/112.md concerns depth-three OR-AND-OR lower bounds, not unrestricted parity BPs; docs/135.md depth-five homogeneous characteristic-zero IMM; docs/116.md noncommutative formula PIT; docs/129.md automata lower bounds over growing alphabets. None is a direct transfer to the unrestricted syntactic parity model.
- Fixed-petal sunflower paper: promising combinatorial clustering tool, but no argument yet that a sunflower of supports controls actual GF(2) coefficient cancellations. Do not infer the desired lower bound from the sunflower theorem.
- Matrix multiplication exponent and three-shore inequalities are still useful, but the common-price graph state-sum theorem already provides stronger general algebraic lower bounds for its own witnesses. The strict omega<9/4 compression hypotheses remain contradiction assumptions, not available algorithms.

## Research decision

Assuming the November results survive independent verification, do not keep treating the July cubic or superpolynomial existence question as open. Continue toward an exponential bound in the actual number of Boolean input variables, or toward a matching lower bound specifically for our bounded-degree graph code C_A. The graph-state-sum proof uses many independent variables per vertex slot, and the affine-code lift has polynomial blow-up; neither produces an exponential bound in M. A useful goal is to obtain a common spectral price for the original binary code tensor that makes all balanced product cuts simultaneously cheap, or an independent elementary lower bound without relying on the November claims. The prior actual-overlap-rank and cancellation tradeoffs remain valid intermediate questions but are not necessary for the weaker superpolynomial existence result. No Lean or CI work was performed for this audit.
