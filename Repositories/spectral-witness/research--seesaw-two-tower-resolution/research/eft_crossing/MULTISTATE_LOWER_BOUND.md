# Polynomial channel filters close a completed multi-state EFT support problem

Research derivation for review. This extends `MATRIX_JET_HIERARCHY.md` at
`e35d5af056f1caa65efb684b069b4b693c4b784e`. It is not Lean-formalized, independently
refereed, experimentally calibrated, or established as novel. No existing
version-1 certificate predicate is changed.

**Important correction:** the previous matrix note proved only an upper
obstruction. Its proposed input set omitted a scalar coefficient needed for the
suggested lower bound. Section 2 gives an exact counterexample to upgrading that
incomplete-input result to a two-sided law. We explicitly complete the input set,
not silently reconstruct its missing entry. The channel-only lower bound does
not need that completion.

## 1. Fix the actual model and observation set

For an integer k>=2 put

    c=1/2, 0<h<=1/(4k), 0<=kappa<=1/4,
    z_i=2i+1-k, x_i=c+h z_i, i=0,...,k-1,
    w_i=binom(2k,2i+1)/2^(2k-1), v_i=(1,kappa z_i)^T,
    Sigma_0=sum_i w_i v_i v_i^T delta_(x_i).

The k closed target bands are J_i=[x_i-h/2,x_i+h/2]. All competing measures are
arbitrary finite real-symmetric PSD 2x2 matrix-valued Borel measures on [0,1].
They may have arbitrary residues, any number of atoms, or a continuous part.
In particular, **competitors are not required to obey the affine coupling law**.
That law defines the baseline family and the exhibited countermodels only.

Write Y_r=int x^r dSigma_0 and C_r=int x^r dSigma. The COMPLETED polynomial
observation contract is

    ||C_r-Y_r||_2 <= epsilon, r=0,...,2k-2,
    |(C_(2k-1)-Y_(2k-1))_11| <= epsilon,
    |(C_(2k)-Y_(2k))_11| <= epsilon.                         (1)

Thus there are 2k-1 complete matrices plus TWO scalar entries. For k=3 these are
C0,...,C4, (C5)_11, (C6)_11. The higher-order cross/second-channel entries are
not assumed measured. Errors stay in the fixed original x-moment coordinates.

Let epsilon_k^* be the supremum of budgets for which EVERY measure satisfying
(1) has strictly positive trace weight in EVERY target band. Adjoin zero in the
supremum definition. The baseline makes the compatibility set nonempty.
This is a baseline-centered robust-support question, not minimax estimation over
all central data, exact particle counting, or a uniform spectral-weight fraction.

**Theorem.** For each fixed k>=2 there is an explicitly computable rational c_k>0
such that, with A_k=(2k)!/2^(2k-1),

    c_k h^(2k-2)(h^2+kappa^2) <= epsilon_k^*
                              <= A_k h^(2k-2)max(h^2,kappa^2).  (2)

In particular, for k=3,

    h^4(h^2+kappa^2)/32 <= epsilon_3^*
                         <= (45/2)h^4 max(h^2,kappa^2)
                         <= (45/2)h^4(h^2+kappa^2).          (3)

The constants depend on k; this is NOT a bound uniform in an increasing state
count. The proof is below. A matching angular variant is in Section 7.

## 2. Why the omitted scalar is a real issue

First consider the INCOMPLETE set C0,...,C4 plus (C6)_11, with (C5)_11 absent.
At kappa=0 the baseline reduces to scalar weights 3/16,5/8,3/16 at c-2h,c,c+2h.
For any 0<h<=1/12, the following six scalar atoms are a positive alternative.
Their normalized positions are z=(x-c)/h:

| z | weight |
|---|---|
| -11/4 | (36+17h)/784 |
| -1 | 11(6-17h)/196 |
| -3/4 | (92+935h)/784 |
| 3/4 | (92-935h)/784 |
| 1 | 11(6+17h)/196 |
| 11/4 | (36-17h)/784 |

All weights are strictly positive in the stated range, sum to one, and every
location is outside every closed band around normalized -2,0,+2. Embed them as
weights times diag(1,0) to obtain PSD matrix measures.

Let L denote alternative minus baseline acting on z functions. Direct rational
summation gives

    L[z^r]=0 (r=0,...,4),
    L[z^5]=-(2805/512)h,
    L[z^6]=8415/512.

Because c=1/2,

    L[x^6] = 6c h^5 L[z^5]+h^6 L[z^6]=0,
    L[x^5] = -(2805/512)h^6.                               (4)

Therefore the incomplete measurements match EXACTLY at zero channel separation,
even though all three target bands are empty. The proposed positive h^6 lower
scale cannot hold for that incomplete contract.

This is not only an endpoint issue. Attach the affine coupling (1,kappa z) to
these same six positive weights. Put d=2805/512. Through the incomplete
observations the only matrix differences are

    Delta C3 = diag(0,-d kappa^2 h^4),
    Delta C4 = [[0,-d kappa h^5],[-d kappa h^5,d kappa^2 h^4]],
    Delta (C6)_11=0,                                      (5)

with C0,C1,C2 unchanged. Their norms are at most

    d(kappa^2 h^4+kappa h^5).

Relative to h^4(h^2+kappa^2), this tends to zero as kappa/h tends to zero. Thus
there is no parameter-uniform positive constant for the suggested lower law
even if kappa is required to be strictly positive.

This audit does not find the optimal threshold for the incomplete set. It shows
why the extra (C5)_11 must be supplied for the polynomial theorem proved here.
No claim is made that it is the unique possible repair. The earlier upper
countermodel remains valid; an upper obstruction never implied sufficiency.

## 3. A global localization lemma using only measured moments

Choose a center a, half-width d>0, distinct-from-a real numbers b_ell, and a
nonzero constant vector u. Set

    ell(x)=prod_ell (x-b_ell)/(a-b_ell),
    q(x)=[1-(x-a)^2/d^2] ell(x)^2,
    B=prod_ell [1+d/|a-b_ell|]^2.

For x inside J=[a-d,a+d], ell(x)^2<=B and the quadratic factor is between zero
and one. Outside J, q<=0. Consequently, globally on the real line,

    q(x) u u^T <= B ||u||^2 1_J(x) I.                      (6)

For any PSD matrix measure and q(x)=sum_r q_r x^r, integration gives

    tr Sigma(J) >= [sum_r q_r u^T C_r u]/[B ||u||^2].

With valid observed coefficient budgets e_r,

    tr Sigma(J) >=
      [sum_r q_r u^T Y_r u - ||u||^2 sum_r |q_r|e_r]/[B||u||^2]. (7)

For scalar-only observed orders, the corresponding projection must use only
that measured diagonal entry. Missing required entries are not zero. The code
rejects such proposals. Formula (7) is a conditional bound for arbitrary
observations, not only the baseline used to prove the asymptotic theorem.
A nonpositive result is inconclusive, not an empty-band certificate.

The pointwise sign proof is the factorization, NOT numerical positivity on a
grid. The PSD measure can be integrated using its matrix density with respect
to its finite trace measure, so (6) also covers continuous spectra.

## 4. Channel lower bound: remove unwanted states in two different ways

Fix target i, and choose j!=i. In normalized coordinates define

    L_ij(z)=prod_(ell != i,j) (z-z_ell)/(z_i-z_ell),
    u_ij=(kappa z_j,-1)^T/(z_j-z_i),
    p_i^c(z)=[1-4(z-z_i)^2] L_ij(z)^2.                      (8)

Its degree is 2k-2. At the unwanted node j, u_ij^T v_j=0. At every other
unwanted node the polynomial factor vanishes. At the target,

    L_ij(z_i)=1, u_ij^T v_i=kappa.

Therefore the baseline functional is EXACTLY

    integral p_i^c((x-c)/h) u_ij^T dSigma_0(x) u_ij
      = w_i kappa^2.                                      (9)

This is the missing lower-bound mechanism: a fixed channel projection need
not remove all other states. A polynomial factor removes k-2 of them and the
channel projection removes one more. No extra measured operator is introduced;
the polynomial is a linear combination of the available EFT coefficients.

The in-band multiplier from Section 3 is bounded independently of h and kappa
(for fixed k). Coefficient-error propagation costs O_k(epsilon h^(-(2k-2))).
Thus the already available matrix moments through order 2k-2 alone force all
bands whenever epsilon is a sufficiently small multiple of

    kappa^2 h^(2k-2).                                     (10)

Neither an exterior-power positivity theorem nor a singular whitening step is
needed. The wedge factor remains in u_ij^T v_i: channel geometry enters
quadratically because the measure evaluates its squared overlap.

## 5. Scalar lower bound and explicit constants

Define the full Lagrange factor

    L_i(z)=prod_(ell != i) (z-z_ell)/(z_i-z_ell),
    p_i^s(z)=[1-4(z-z_i)^2] L_i(z)^2.                       (11)

Its degree is 2k and its baseline first-channel expectation is exactly w_i.
It satisfies the localization lemma. This witness uses all scalar first-channel
moments through degree 2k, including the independently supplied degree 2k-1.
Its uncertainty cost is O_k(epsilon h^(-2k)). It forces all bands at scale h^2k,
including kappa=0.

Here are fully specified constants rather than unspecified asymptotic notation.
Choose j maximizing |z_j-z_i| (break ties by smaller index), H=1/(4k), and write
p_i^s(z)=sum_l s_il z^l, p_i^c(z)=sum_l t_il z^l. Define

    D_i^s=sum_l |s_il|(3/2)^l H^(2k-l),
    D_i^c=[1+z_j^2/16]/(z_j-z_i)^2
              * sum_l |t_il|(3/2)^l H^(2k-2-l),
    c_k=min_i {w_i/(4D_i^s), w_i/(4D_i^c)}.                 (12)

These are positive rationals computable from k alone. To check the raw-coordinate
cost, a monomial z^l=((x-c)/h)^l has coefficient norm (1+c)^l/h^l. Hence for
p of degree d and h<=H,

    h^d ||coeff_x p((x-c)/h)||_1
       <= sum_l |p_l|(3/2)^l H^(d-l).                      (13)

The upper factor in D_i^c bounds ||u_ij||^2 for kappa<=1/4.
Put A=h^2k and B=kappa^2 h^(2k-2). If A>=B and epsilon<=c_k(A+B), then
D_i^s epsilon/h^2k <= w_i/2. If B>=A, then
D_i^c epsilon/h^(2k-2) <= w_i kappa^2/2. Use the scalar witnesses in the first
case and the channel witnesses in the second. Their denominators in (7) are
positive, proving the lower bound for every band.

### Explicit k=3 calculation

The normalized nodes are -2,0,2, with weights 3/16,5/8,3/16. Scalar filters are

    p_-^s=-z^6/16+33z^4/64-z^3/16-15z^2/16,
    p_0^s=-z^6/4+33z^4/16-9z^2/2+1,
    p_+^s=-z^6/16+33z^4/64+z^3/16-15z^2/16.

Channel filter polynomials (with the u_ij normalization in (8)) are

    p_-^c=-z^4-4z^3-15z^2/4,
    p_0^c=-z^4+4z^3-15z^2/4-z+1,
    p_+^c=-z^4+4z^3-15z^2/4.

Their raw-cost constants from (12) are

| target | D_i^s | D_i^c |
|---|---|---|
| -2,+2 | 17947/24576 < 1 | 7995/16384 < 1 |
| 0 | 2180257/746496 < 3 | 323845/165888 < 2 |

Thus c_3>1/32. In the scalar-dominated case epsilon<=S/32<=h^6/16 leaves
positive numerators at least 1/8 at the endpoints and 7/16 at the center. In the
channel-dominated case epsilon<=kappa^2 h^4/16 leaves at least kappa^2/8 at the
endpoints and kappa^2/2 at the center. Here S=h^4(h^2+kappa^2).

## 6. Matching upper obstruction for the completed contract

Use the even-index (k+1)-state binomial measure from MATRIX_JET_HIERARCHY.md,
with the same affine coupling law. Every alternative point lies outside every
closed target band, and all residues are PSD. The exact measured differences are

    Delta C_r=0, r=0,...,2k-3,
    Delta C_(2k-2)=diag(0,A_k kappa^2 h^(2k-2)),
    Delta (C_(2k-1))_11=0,
    Delta (C_(2k))_11=A_k h^(2k).                           (14)

Its exact maximum error in contract (1) is

    A_k h^(2k-2) max(h^2,kappa^2).

It is compatible at that budget and at larger budgets. No method can force
these bands at those budgets within the declared positive-measure model class.
Equations (12)-(14) establish the matched fixed-k law (2).

This is not a new exponent for an unknown arbitrary coupling geometry. It is a
two-sided theorem for the explicitly stated affine two-channel baseline family.

## 7. EFT angular version: the higher monomial is not the only repair

The scalar crossing model in RESEARCH.md gives

    C_r=(Lambda^(4r+4)/2)[nu^(2r+2)] A(nu,0),
    T_0,11=-(Lambda^6/3)[nu^2 t] A_11(nu,t)
          =integral sqrt(x) dSigma_11(x).

Thus, for k=3, consider C0,...,C4, the scalar (C5)_11, and the angular scalar
T_0,11 INSTEAD of (C6)_11. Every measured error is again <=epsilon in the fixed
normalized coefficient coordinates. The same h^4(h^2+kappa^2) scaling holds:

    h^4(h^2+kappa^2)/32768 <= epsilon_(3,angle)^*
                           <= 945 h^4(h^2+kappa^2).         (15)

Here is a full argument, rather than a claim that the sixth moment is measured.
Let P_z=z(z^2-4), g(x)=-sqrt(x), and H_g be its degree-five Hermite interpolant
matching value and first derivative at c-2h,c,c+2h. For x>0,

    g^(6)(x)=945/(64x^(11/2)) >=945/64,
    R_g(x)=g(x)-H_g(x) >= (21/1024) P_x(x)^2,
    P_x(x)=prod_i(x-x_i)=h^3 P_z((x-c)/h).                  (16)

This is the repeated-node interpolation remainder; extend to x=0 by continuity.
No finite derivative at zero is assumed.

For each scalar p_i^s in Section 5, let a_i be minus its leading coefficient:
a_-=a_+=1/16 and a_0=1/4. Then

    T_i(z)=p_i^s(z)+a_i P_z(z)^2

has degree at most five (in this symmetric case, degree four). Explicitly,

    T_-(z)=z^2/16-z^3/16+z^4/64,
    T_0(z)=1-z^2/2+z^4/16,
    T_+(z)=z^2/16+z^3/16+z^4/64.

The measured-kernel combination

    Q_i(x)=T_i((x-c)/h)-a_i * 1024/(21h^6) * R_g(x)        (17)

is <=p_i^s((x-c)/h), hence bounded above by the same band indicator times the
positive in-band factor in Section 3. Its baseline expectation is w_i. It uses
only x^0,...,x^5 and sqrt(x). In particular, the degree-five coefficient is
present through H_g and must not be omitted.

For h<=1/12 the interpolation nodes lie in [1/3,2/3]. Newton divided differences
and coefficient norms of their basis polynomials give

    ||coeff H_g||_1 <= sum_(j=0)^5 |binom(1/2,j)|5^j <125.

Indeed |g^(j)|/j!<=|binom(1/2,j)|3^j at these nodes, and each degree-j Newton
basis has coefficient norm <=(5/3)^j. Also the explicit T_i polynomials obey
||coeff_x T_i((x-c)/h)||_1<1/h^6. Including the measured sqrt coefficient,
(17) therefore has total raw-coordinate error cost less than

    [1+(1/4)(1024/21)(125+1)]/h^6 =1537/h^6 <1600/h^6.

At epsilon<=h^6/16384 the numerator remains positive for every i, since
1600/16384<3/16=min_i w_i. Combine with the channel witness: if h^2>=kappa^2,
epsilon<=S/32768 implies this scalar condition; otherwise the channel condition
is more than satisfied. This proves the lower bound in (15).

For the upper bound use the same four-state alternating countermodel. Its extra
sqrt discrepancy is the normalized sixth finite difference. The support is in
[1/4,3/4], where |(sqrt)^(6)|<=30240. Thus the extra discrepancy is <=945h^6.
The complete matrix errors are <=(45/2)kappa^2h^4 and (C5)_11 matches exactly.
The alternative is compatible at epsilon=945S and avoids every band.

For each fixed higher k the same construction works with the order-2k Hermite
remainder of -sqrt and the leading term of (11); constants depend on k.
The concrete code in this addition evaluates the POLYNOMIAL filters, not a new
algebraic-number angular certificate. The angular result is the written proof
above plus exact checks of its rational uniform constants.

## 8. Physical meaning and limits

For the explicitly derived local tree-level scalar model, these C_r are specified
crossing-even amplitude coefficients, not arbitrary SMEFT Wilson coefficients.
The inverse coordinate is M^2=2m_l^2+Lambda^2/sqrt(x). The support guarantees
translate into corresponding reversed heavy-mass intervals under that map.
Finite atomic alternatives in our interval have the stable classical-potential
realizations already given in RESEARCH.md.

This does not prove exactly k particles, isolate k resonances from a continuum,
or establish a general all-loop inverse EFT theorem. Unknown spins, derivative
interactions, widths and loops can invalidate or correct the angular map. No
loop bound or measured cross-section likelihood is constructed here. A classical
potential and a tree amplitude are not a nonperturbative UV-completion proof.
All parameter-dependent scaling claims keep the operator/moment normalization
fixed. Rescaling weak channels without transforming errors is not information.

The lesson is more precise than 'more channels help': polynomial combinations
of the available coefficient orders can remove k-2 unwanted spectral locations,
while a channel direction removes one more. Conversely, adding a high-order
coefficient does not automatically supply an omitted lower coefficient. Equation
(4) is a concrete failure of that shortcut.

## 9. Provenance, computation and novelty

The old explicit interlacing construction supplies (14). The new contributions
within this project are (i) the polynomial channel lower bound, (ii) the completed
fixed-k two-sided theorem, and (iii) the missing-fifth-coefficient audit. Their
worldwide originality remains unestablished.

Finite differences, localization inequalities, polynomial interpolation and
positive moment duality are classical. Relevant primary-source comparisons:

- Wan and Zhou, *Matrix moment approach to positivity bounds and UV reconstruction
  from IR*, JHEP 02 (2025) 168, arXiv:2411.11964.
- Calisto et al., *Inverse Problem in Effective Field Theory*, PRL 137 (2026)
  071601, DOI 10.1103/9gtg-yjmv, arXiv:2604.15423.
- The finite-Weil collision audit, `paper/24_collision_theorem_audit.md`, warns
  against transferring raw collision exponents through singular Gram whitening.
  No such transfer is assumed in this proof.

The coefficient calculations are reproducible with standard-library Fractions.
`test_multistate_lower.py` contains 19 tests, including 180 noisy unknown-order
controls with 1-11 atoms, exact missing-data countermodels, raw-cost bounds,
zero-channel and both dominance regimes, and rejection of missing required
measurements and overclaimed bounds. Finite tests supplement the displayed
universal inequalities; they do not replace them or establish code equivalence
to Lean. A passing GitHub research workflow is recorded separately by revision.
