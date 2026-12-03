# Anisotropic SU(2) pressure by connected temporal clusters

Status: analytical partial theorem using the established Kotecky–Preiss cluster expansion; exact arithmetic and small finite combinatorial tests executed. No claim of novelty, no Lean kernel verification, and no proof of the isotropic mass gap.

## Theorem

Let the spatial torus have side 2T, T an integer >=4096. Let b>0 be the temporal Wilson coupling, s>=0 the spatial coupling, with plaquette observable Re Tr(U_p)/2. Assume b<=log T. Set L=ceil(8b+12), m=floor(T/L), P=24T^3. If s<=1/(16384 L), then the physical pressure defect satisfies

    0 <= psi_T(b,s) = 2 log Z_{2T,T}(b,s) - log Z_{2T,2T}(b,s)
       <= 32 P m exp(-m) <= 768/T^2 < 1/4097.

The intermediate 32 P m exp(-m) bound holds whenever m>=3 and 8 P m exp(-m)<=1, independently of the assumption b<=log T. The Wilson normalization factors proportional to time length cancel. This is a refinement of the volume-dependent bound in anisotropic_pressure_notes.md. The signed magnetic integral over [0,s] is consequently at most 16/T^6. This does not bound the interval [s,b].

## 1. Full transfer trace and independent electric bridges

The normalized one-link electric operator Q_b is convolution with exp(b Re Tr(U)/2)/Z_b on SU(2). Its eigenvalues in the dimension-n representation are r_n=I_n(b)/I_1(b), each with multiplicity n^2. The Haar-tilted integration-by-parts identity and the Bessel Turan inequality imply r_n<=(2b/(2b+3))^(n-1); see the preceding notes for details. The pointwise character bound |chi_n|<=n implies

    ||k_l-1||_infty <= sum_{n>=2} n^2 q^(n-1),
    q=exp[-3l/(2b+3)].

For l>=L, q<=exp(-12)<1/65536. Since n^2<=4^(n-1), the sum is <=4q/(1-4q)<=8q<1/4096.

Let K_s=M_s Q_b^(tensor P) M_s with M_s=exp(s S/2), S the sum of P spatial plaquettes on a slice. This is the full temporal-gauge transfer operator before the projection onto gauge-invariant wavefunctions. Its full trace is the periodic integral of independent link electric transitions multiplied by exp(s u_p) for each spatial plaquette at each time slice. Partition T into m blocks of lengths l_j=L except the last, of length L+(T-mL)<2L. For length 2T use two copies of that pattern. The m>=3 condition holds in the theorem.

At every block endpoint and spatial link draw an independent Haar variable. Independently for each block and link conditional on those endpoints, draw an electric Markov bridge of length l_j. This is well-defined because the normalized one-step kernel is strictly positive. Equivalently use independent auxiliary uniform seeds and a measurable sampling function of the endpoints (all path spaces are standard Borel). Under this product law of endpoints and seeds, the exact full partition function is the expectation of the product of:

- electric factors k_{l_j}(x_{e,j},x_{e,j+1}), one for each link and block;
- magnetic factors exp(s sum_{t in block j} u_p(t)), one for each spatial plaquette and block. Allocate the left endpoint slice to each block and exclude its right endpoint, so all slices are counted exactly once.

This follows from disintegrating each link's original path density into its endpoint transition density times its conditional bridge law. Both factors differ from 1 by at most epsilon=1/4096: for the magnetic factors use |sum u_p|<=2L, s<=1/(16384L), and exp(x)-1<=2x for 0<=x<=1/8192.

## 2. Polymer convergence with a volume-independent constant

Join interaction factors if their supports intersect in the independent endpoints or seeds. Each endpoint is used by at most 2 electric and 8 magnetic factors, and a bridge seed by at most 4 magnetic factors. A magnetic factor has at most 8 endpoints and 4 seeds, hence degree <=8*9+4*3=84. Electric factors have degree <=18. Set Delta=84. The finite tests find degree 50 for the spatial side lengths and block counts tested; 84 is a conservative universal bound for the stated sizes.

Expand each factor as 1+f_i. Connected nonempty vertex sets gamma in the support graph are polymers. The weight w(gamma)=E prod_{i in gamma} f_i satisfies |w(gamma)|<=epsilon^|gamma|; components factor by independence. Two polymers are incompatible if they intersect or are joined by an edge (including self-incompatibility). Thus the partition function is precisely the hard-core polymer partition function.

The number of connected vertex sets of size k containing a fixed vertex is <=(4 Delta)^(k-1): choose a deterministic rooted spanning tree of each set, order its children, use at most 4^(k-1) rooted ordered tree shapes and at most Delta^(k-1) neighbor choices. This upper bound is not meant to be sharp. With a(gamma)=g(gamma)=|gamma|, the Kotecky–Preiss condition follows because

    sum_{gamma' incompatible with gamma} |w(gamma')| e^(2|gamma'|)
       <= |gamma|(Delta+1) epsilon e^2 / (1-4 Delta epsilon e^2)
       < |gamma| (85/176) < |gamma|.

Here e^2<8 and epsilon=1/4096. Absolute convergence of the logarithmic cluster expansion and its pinned estimate follow from the standard theorem. Applying the pinned estimate to each singleton polymer and summing over factor vertices shows that, for M factor vertices, the absolute sum of cluster terms with total polymer size >=r is <=M exp(-r). Repetitions of polymers are included in the cluster size. See Kotecky and Preiss (1986), https://doi.org/10.1007/BF01211762; for the pinned estimate with a tail weight see Theorem 4.1 of https://combgeo.org/wp-content/uploads/2020/12/StatMechLectures_4.pdf.

## 3. Exact cancellation in the pressure defect

Use the infinite temporal cover with the length-m block pattern repeated. Any cluster of total size k<m has a connected union of fewer than m factor vertices. Every graph edge changes the slab index by at most one. Such a connected union lifts uniquely to the cover once one root factor is fixed: a nontrivial winding cycle would require at least m edges and at least m distinct vertices. In the lifted cluster no spurious edge or identification is possible, since all index differences along connecting paths have magnitude <=k-1<=m-2. Thus all supports, local laws, polymer weights and incompatibility graphs of these clusters are identical in the short and doubled cylinders. Root each cluster by averaging over the factor occurrences of its polymers (equivalently divide by total size k and mark one occurrence). Each rooted term in the short cylinder has two identical rooted terms in the doubled cylinder; the rooted sum equals the original unrooted sum. Therefore terms with k<m cancel exactly from 2 log Zfull(T)-log Zfull(2T). The bound on remaining absolute tails, with 2Pm and 4Pm vertices respectively, is 2*(2Pm)e^-m+(4Pm)e^-m=8Pm e^-m.

## 4. Gauge projection and numerical threshold

K_s is a compact positive self-adjoint operator with strictly positive continuous kernel. The positive leading eigenvector is unique up to scalar, by positivity improvement. Gauge transformations commute with K_s and preserve positivity and norm, so this normalized leading eigenvector is gauge-invariant. The Wilson physical trace is the trace of K_s restricted to the invariant subspace (equivalently with the Gauss-law projector); see https://doi.org/10.1103/PhysRevD.100.034518, equations 14–18. Normalize K_s by its largest eigenvalue. Set D=Tr(K_s^T)-1 after this normalization on the full space, and D_phys on the gauge invariant subspace. Then 0<=D_phys<=D. The full purity satisfies exp(-psi_full)<=1/(1+D), since the normalized eigenvalue probabilities p_i satisfy sum p_i^2<=max p_i. Hence D<=exp(psi_full)-1. Positivity also gives 0<=psi_phys<=2 log(1+D_phys)<=2D. For delta=8Pm exp(-m)<=1, psi_phys<=2(exp(delta)-1)<=4delta=32Pm exp(-m).

For T>=4096 and b<=log T, L<=8log T+13. We claim T>=(6log T+1)(8log T+13). At T=4096, log T<25/3, using log 2<25/36 (certified by the first five Taylor terms of exp(25/36)); the RHS is then <4063<4096. For x=log T>=log4096>2, the logarithmic derivative of exp(x)/[(6x+1)(8x+13)] is 1-6/(6x+1)-8/(8x+13)>0. The claimed inequality follows. Thus m>=T/(8log T+13)-1>=6log T, and m<=T. Consequently delta<=192/T^2<1, and psi_phys<=768/T^2<=3/65536<1/4097.

Finally the exact magnetic derivative at fixed b is 48T^4 times the difference of spatial plaquette expectations on the two lattices. Integrate from 0 to s, using psi_T(b,0)>=0, to get a signed integral bound of 768/(48T^6)=16/T^6.

## 5. Obstruction to extrapolation to s=b

The method requires s L small, while at the isotropic endpoint s=b, s L grows like 8b^2. In the product reference bridge law, the unnormalized magnetic factor for one plaquette in a block of length l has essential infimum exp(-s l) and essential supremum exp(s l): the full support of endpoints and bridges includes neighborhoods where that plaquette is respectively -I or I at every time slice. Even multiplication by the best positive scalar cannot make its sup-norm distance from 1 less than tanh(s l). This follows by balancing the two endpoint deviations. At s=b and l>=L, this lower bound approaches 1. Therefore a uniform small-activity argument using this reference measure and these raw factors cannot establish the desired isotropic estimate. Other expansions, reorganizations and cancellations are not ruled out.

The result is a strong-electric-coupling wedge in the anisotropic theory (bs bounded by a small constant); the isotropic continuum requires b=s tending to infinity. A proof that a renormalized large-field/small-field effective reference measure has uniformly summable winding cluster weights along the actual isotropic trajectory would be genuinely new progress, but is not supplied here. The original signed integral remains unproved.

## Reproduction

Run python connected_cluster_check.py for the exact rational checks, actual support graph enumeration on small spatial tori, and exact toy-model low-order cancellation. ConnectedClusterConstants.lean contains only the rational arithmetic statements, not the analytic theorem. Lean was unavailable and the attempted network retrieval could not resolve github.com. Numerical tests are not substitutes for the analytic derivation or Lean verification.
