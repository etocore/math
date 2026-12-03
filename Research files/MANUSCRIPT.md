# Certified two-band quantum spectroscopy without a fixed state count
## A constructive moment benchmark with joint uncertainty

Research draft. 8 September 2026. No peer review or novelty claim. The new
checker and new spectral-band results have not been formalized in Lean. This
package does not change Spectral Witness's existing two-state schema.

### Abstract

We consolidate two previously derived bounds for a fixed two-channel moment
benchmark, and implement their use under a declared correlated uncertainty
region. For baseline atoms at c±h with nearly parallel coupling directions,
four matrix moments force positive spectral content in two prescribed windows
only up to an uncertainty scale comparable to h²κ² when the number of states
is unrestricted. A fifth, scalar observation changes that scale to
h²(h²+κ²). Explicit positive countermodels establish the limitations. We give
finite-dimensional Hamiltonian-and-observable realizations, a rational checker
for two globally valid polynomial witnesses, and exact verification of
correlated-error compatibility. In the worked example, the first four noisy
matrices admit both a two-state model and an empty-band five-state model; one
additional autocorrelation value certifies over 46% of the first operator's
total spectral weight in each window. This is a synthetic deterministic-error
benchmark, not a lattice-data analysis, calibrated confidence statement, or
local quantum-field-theory realization.

## 1. Observation model and the question being answered

Let Σ be a finite real-symmetric positive-semidefinite 2×2 matrix-valued Borel
measure on [0,1]. Thus uᵀΣu is a positive scalar measure for every real u.
Its moments are C_r=∫x^r dΣ(x). No atom count, rank-one decomposition, or
absence of a continuous part is assumed for the universal band bounds.

Fix c=1/2, 0<h≤1/4 and 0≤κ≤1/4. The baseline is

    Σ₀ = (1/2)(1,-κ)ᵀ(1,-κ) δ_(c-h)
       + (1/2)(1, κ)ᵀ(1, κ) δ_(c+h).

Write Y_r=∫x^r dΣ₀(x) and define the CLOSED windows

    J₋ = [c-3h/2,c-h/2],   J₊ = [c+h/2,c+3h/2].

For four observations the compatibility set is

    U₄(ε) = {Σ≥0 : ||C_r-Y_r||₂≤ε, r=0,1,2,3}.

For the enhanced observation contract add just

    |(C₄)₁₁-(Y₄)₁₁|≤ε.

Define ε₄* and ε₄+₁* as the supremum of the budgets for which EVERY compatible
measure has positive trace weight in BOTH windows. Adjoin {0} before taking
the supremum to define a zero threshold when even exact observations fail to
force the windows. The baseline makes these sets nonempty in the model sense.

These are baseline-centered support-robustness thresholds. They are not a
minimax error for reconstructing every mass, a statement about all central
observations, an exact threshold constant, or an assumed particle count.
Original x-moment coordinates and absolute error norms remain fixed as h and κ
vary. In particular, division by powers of h does not leave the noise unchanged.

## 2. Consolidated scaling theorem

For the stated parameter box,

    h²κ²/16 ≤ ε₄*(h,κ) ≤ 256h²κ²,

and

    h²(h²+κ²)/72 ≤ ε₄+₁*(h,κ) ≤ 9h²(h²+κ²).

The constants are deliberately loose. At κ=0 the four-moment threshold is
zero, while the enhanced threshold is comparable to h⁴. Positive trace weight
is not a guarantee of two isolated resonances or of a fixed weight fraction.
The second observation contract supplies a new scalar datum, not a value
predicted from an assumed two-state fit.

### 2.1 Lower bound for four moments

For J=[a-d,a+d], d>0, the polynomial

    p(x)=1-(x-a)²/d²=q₀+q₁x+q₂x²

obeys p(x)≤1_J(x) for every real x. Integrating against ν_u=uᵀΣu gives

    ν_u(J) ≥ Σ_(r=0)^2 q_r uᵀY_r u - ||u||² Σ_(r=0)^2 |q_r| e_r.

This proof is valid for a continuum as well as a finite atomic spectrum.
Choose u₋=(κ,-1)ᵀ and u₊=(κ,1)ᵀ with a=c±h and d=h/2. Each direction is
orthogonal to the opposite baseline coupling, so the noiseless witness is
2κ². In the parameter box, a∈[1/4,3/4], ||u||²≤17/16, and

    Σ|q_r|=((1+a)²/d²)-1 < 49/(4h²).

The cost is less than 14/h². Therefore

    ν_(u±)(J±) ≥ 2κ²-14ε/h².

At ε≤h²κ²/16 and κ>0 this is at least 9κ²/8>0. Since
tr Σ(J)≥ν_u(J)/||u||², both trace weights are positive. At κ=0 this
witness supplies no positive-weight claim at zero error.

### 2.2 Upper bound for four moments: a positive five-atom alternative

Choose 3h/2<a<b<1/2 and set

    s=h², A=a², B=b², L=A+B-2s, τ=L/(B-A),
    p=s(B-s)/(AL), q=s(A-s)/(BL), r=1-p-q,
    z_a=κτa/h, z_b=κτb/h.

All pair weights are positive: pA+qB=s and A>s imply p+q≤s/A<1.
Place residues

    (p/2)(1,±z_a)ᵀ(1,±z_a)  at c±a,
    r(1,0)ᵀ(1,0)             at c,
    (q/2)(1,∓z_b)ᵀ(1,∓z_b)  at c±b.

Every residue is PSD. All support lies outside both CLOSED windows. The far
pair has opposite channel orientation, but not negative spectral weight.
The identities

    pA+qB=s,
    τ(pA-qB)=s,
    τ(pA²-qB²)=s²

prove exact matching of first-channel and cross-channel moments through order
3. In centered coordinates t=x-c the only differences are

    ΔM₀=D E₂₂, ΔM₁=0, ΔM₂=((A+B)/2)D E₂₂, ΔM₃=0,
    D=κ²(τ²-1)=4κ²(A-s)(B-s)/(B-A)².

The raw moments are obtained by the FIXED binomial shift:

    ΔC₀=D E₂₂,
    ΔC₁=cD E₂₂,
    ΔC₂=(c²+(A+B)/2)D E₂₂,
    ΔC₃=(c³+3c(A+B)/2)D E₂₂.

Since c=1/2 and A,B<1/4, each multiplier is at most one. Thus the maximum
operator-norm discrepancy is exactly D. For a=8h/5 and b=12/25,

    D/(h²κ²)=4((8/5)²-1)(b²-h²)/(b²-(8h/5)²)²
             ≤1637025/7744<256.

To see the inequality, rewrite the h-dependent factor as
1/(b²-α²s)+(α²-1)s/(b²-α²s)² with α=8/5; both terms increase on
0<s≤1/16. Evaluation at 1/16 gives the displayed bound. The alternative
therefore fits at ε≤256h²κ² and occupies neither window. For κ=0 it matches
all four matrices exactly.

This construction solves a constrained Gram completion in the chosen support
geometry, not a global optimization over all spectra. Cauchy-Schwarz applied
to the two cross-moment constraints gives weak-channel weight at least κ²τ²;
the displayed pair slopes attain it. The proof only needs one such competitor.
Its far trace weight is O(h⁴+κ²h²), allowing cancellation of the previously
uncancelled third cross moment. An independent restriction on far support
would change the model class and could change the result.

### 2.3 Lower bound after the extra scalar observation

At normalized nodes -1,+1 let the Hermite cardinal polynomial be

    H₊(z)=(2-z)(1+z)²/4.

Interpolation is not by itself a positivity certificate. Subtract a square:

    p₊(z)=H₊(z)-(3/2)(z²-1)²
          =(z+1)²(2z-1)(4-3z)/4.

The identities

    1-p₊(z)=(z-1)²(6z²+13z+8)/4,
    6z²+13z+8=6(z+13/12)²+23/24>0

show p₊≤1 everywhere. The factorization shows p₊≤0 outside [1/2,3/2].
Hence p₊≤1_[1/2,3/2] globally, not merely on sampled points. Reflect for p₋.
Both interpolate one baseline atom with value 1 and the other with value 0.

In q±(x)=p±((x-c)/h), the coefficient sum is bounded by

    1+9/(8h)+27/(4h²)+27/(32h³)+243/(32h⁴)<9/h⁴.

Use ν=e₁ᵀΣe₁. Its baseline witness is 1/2, giving

    ν(J±)≥1/2-9ε/h⁴.

Thus ε≤h⁴/36 forces at least 1/4 first-channel weight in each band. The
quartic uses only the first-channel moments through order 4. Combining with
the quadratic channel witness proves the stated lower bound: whichever of
h⁴ and h²κ² is larger determines a valid witness for
ε≤(h⁴+h²κ²)/72.

### 2.4 Matching upper bound with the added datum

Use residues (1/8)(1,±2κ)ᵀ(1,±2κ) at c±2h and (3/4)diag(1,0) at c.
The raw differences through the measured orders are

    ΔC₀=ΔC₁=0,
    ΔC₂=[[0,0],[0,3κ²h²]],
    ΔC₃=[[0,3κh³],[3κh³,(9/2)κ²h²]],
    Δ(C₄)₁₁=3h⁴.

For S=h⁴+h²κ², 2κh³≤S, so the maximum row sum of ΔC₃ is at most
(3/2)h⁴+6h²κ²≤6S. The other measured discrepancies are at most 3S.
The looser constant 9, inherited from the full-fifth-matrix theorem, therefore
suffices for the scalar-enhanced contract. All nodes avoid the target bands.
At h=1/4 the moment-class construction includes x=0 and x=1; the concrete
finite-Hamiltonian benchmark below uses h=1/100, so all its nodes lie strictly
between 0 and 1. No finite-energy Hamiltonian interpretation of an atom at
x=0 is asserted.

## 3. Exact quantum realization, with its limitations

For any finite atomic real PSD spectrum with 0<x_j<1, factor each residue
into rank-one pieces W_j=Σ_l v_jl v_jlᵀ. Introduce one vacuum and one excited
state for each piece. Define

    H|0⟩=0,   H|j,l⟩=E_j|j,l⟩,   E_j=-log(x_j)/Δτ>0,
    O_a=Σ_jl v_jl,a (|j,l⟩⟨0|+|0⟩⟨j,l|).

The O_a are Hermitian. Directly applying O_b to the vacuum and then the
propagator yields

    ⟨0|O_a exp(-rΔτH) O_b|0⟩ = Σ_j x_j^r (W_j)_ab = (C_r)_ab.

The transfer matrix is diag(1,x_j,...), so it is positive definite. This is an
exact mathematical realization, not an assertion that exp or log are rational.
For rank-one two-state and five-state examples the Hilbert-space dimensions
are 3 and 6 respectively, including the vacuum.

This construction has finite-dimensional quantum-mechanical meaning. It does
NOT establish locality, a common microscopic operator algebra across the two
models, a lattice action, relativistic scattering, or a UV-complete QFT. The
alternative changes the microscopic Hamiltonian AND its operator overlaps.
Operator labels and measured response components agree; known microscopic
operator constraints would be extra information. A positive-measure guarantee
can still transfer to any more constrained physical class that satisfies the
observation assumptions. An impossibility example transfers only if that
class admits the example.

This package uses vacuum correlators at τ=0,1,2,3, plus O₁'s autocorrelation at
τ=4, with Δτ=1. No finite-temperature or finite-time-periodic kernel is used.
At positive starting time τ₀ the overlaps acquire exp(-E_jτ₀/2) factors.
Temporal-boundary and renormalization/contact effects in actual field-theory
data must be modeled or bounded; they are not silently absent in an application.

An x-window [a,b], a>0, corresponds to the energy window
[-log b/Δτ,-log a/Δτ]. Logarithms in the display are high-precision numerical
values, not part of the rational certificate's acceptance.

## 4. A general joint-uncertainty witness theorem

Let z be a vector of measured, independent moment entries. For symmetric 2×2
matrices the coordinates of each full matrix are (C₁₁,C₁₂,C₂₂), not a duplicate
of both cross entries. Let y=Tz, where T is an invertible re-expression of the
available observations. No unmeasured component is inserted as zero.

Assume the true measurements belong to the explicitly declared set

    y_true = y_hat + e + S b,
    eᵀΓ⁻¹e≤ρ²,   ||b||∞≤1,   Γ≻0.

Here Γ is a shape matrix. It is a covariance matrix only when separately
justified statistically. S carries any bounded systematic nuisance directions.
The worked example has no systematic term; implementation tests exercise it.

Let a polynomial p(x)=Σp_r x^r satisfy p≤1_J, and fix nonzero u. Expand
Σp_r uᵀC_r u as q₀ᵀz. In particular, the cross coefficient is 2p_r u₁u₂.
The measured coefficient vector is q=T⁻ᵀq₀. Then every compatible Σ obeys

    ν_u(J) ≥ qᵀy_hat - ρ sqrt(qᵀΓq) - ||Sᵀq||₁.             (1)

Proof: integrate the global polynomial inequality against ν_u; bound qᵀe by
Cauchy-Schwarz in the Γ metric and qᵀSb by box duality. No model-order
restriction, exact optimizer, or independence between the proposal and data is
needed for a simultaneous deterministic error set.

The checker accepts a rational R≥0 with R²≥ρ²qᵀΓq, and a claimed lower bound
L≤qᵀy_hat-R-||Sᵀq||₁. The square-root proposal is not trusted without this
exact inequality. The only accepted polynomial templates are the globally
proved quadratic and Hermite-quartic families above.

Apply the same error bound to the constant polynomial 1 to obtain a rational
upper bound U>0 for total ν_u mass. If L>0, then

    ν_u(J)/ν_u([0,1]) ≥ L/U.                                (2)

A known compatible model is checked separately in the benchmark to rule out
vacuous physical conclusions. An accepted conditional inequality alone need
not prove that its model class is nonempty.

### 4.1 Invariance under re-expression of the SAME data

For invertible A, transform y_hat'=Ay_hat, Γ'=AΓAᵀ, S'=AS and q'=A⁻ᵀq.
Then q'ᵀy_hat'=qᵀy_hat, q'ᵀΓ'q'=qᵀΓq and S'ᵀq'=Sᵀq. Both bound (1)
and the fraction (2) are invariant for the same physical query. The model's
Mahalanobis compatibility value is likewise unchanged.

Changing an operator's normalization without changing Γ is not this
transformation: it has silently changed the error model. In particular,
κ is a fixed-coordinate benchmark parameter, not by itself an
operator-basis-invariant measure of experimental information.

### 4.2 What covariance says about an extra observation

For Γ_plus=[[Γ,c],[cᵀ,v]], completing the square gives

    (a,b)ᵀΓ_plus(a,b)
      = (a+bΓ⁻¹c)ᵀΓ(a+bΓ⁻¹c) + b²(v-cᵀΓ⁻¹c).

The Schur complement v-cᵀΓ⁻¹c is positive for a positive definite joint shape.
This identity separates the error component correlated with old observations
from the added component. It is classical linear algebra, not a new theorem.
A useful extra measurement changes available kernels and their joint errors;
it is not identified just by counting operator labels.

### 4.3 Scope of the power laws with correlated errors

The scaling theorem of Section 2 is stated in independent operator-norm
balls, not in arbitrary covariance ellipsoids. For FIXED-dimensional shapes
whose eigenvalues stay between fixed positive constants independently of h,κ,
Euclidean and block operator norms imply comparison up to constants, and the
baseline-centered power laws persist under a common scale σ. The constants
change. If the shape degenerates or rescales with h or κ, no such uniform
transfer is asserted. The worked example directly verifies its ellipsoid;
it does not estimate a general correlated-noise optimal threshold.

## 5. The worked benchmark: a strict change in what the data force

Use h=1/100, κ=1/10000, σ=10^-10. Full moments yield 12 independent entries;
the enhanced contract has 13. For either dimension n declare

    Γ_n=σ²[(3/4)I_n+(1/4)11ᵀ],  ρ=1,
    y_hat_i=y_baseline_i+σ[(-1)^i/20+(i mod 3-1)/50], i=0,...,n-1.

The geometry and noise formula are fixed before proposing witnesses. This is a
synthetic, nonzero bounded perturbation. ρ=1 is a deterministic radius, not a
95% or 99% confidence threshold. Γ is not estimated from a Monte Carlo run.
The 12-entry observation vector and shape are unchanged when the scalar is
appended; the old region is exactly the projection of the new ellipsoid.

The baseline positions are 0.49 and 0.51. The countermodel positions are
0.02,0.484,0.5,0.516,0.98. The data-only proposal uses the observed first-channel
mean and variance, rounded to a fixed 10^-6 grid, to suggest c=1/2 and h=1/100.
These values are NOT passed from the generator. The certificate would remain
valid for a poor proposal; a poor proposal can merely give an inconclusive bound.

Results, with decimal displays of exact rational checks:

| Check | Outcome |
|---|---:|
| Baseline, 12-entry Mahalanobis squared | 0.0442666667 < 1 |
| Five-state alternative, same 12-entry region | 0.1063209170 < 1 |
| Five-state alternative, appended scalar | 121461.5483 > 1 |
| Left-band first-operator weight lower bound | > 0.46059 |
| Right-band first-operator weight lower bound | > 0.46067 |
| Each first-operator fractional band weight | > 46.05% |

The fractions are relative to the same first operator's total spectral weight,
not a probability of correctness or a fraction of the number of states. The
quartic witness certifies all compatible positive spectra, not just exclusion
of the particular five-state example. No outside-band spectral grid is used.

For comparison, the unchanged Spectral Witness two-state checker, supplied
with a conservative operator-error envelope 2σ per matrix, accepts disjoint
conditional intervals around 0.49 and 0.51. The envelope follows from the
ellipsoid's coordinate bounds |e_i|≤σ and the symmetric row-sum bound.
The alternative's acceptability is not a contradiction: it does not satisfy
the exactly-two-state assumption. This comparison reuses the actual checker,
not a fabricated substitute or an assertion of a fresh Lean replay.

## 6. Computation, validation, and remaining work

`bandcheck.py` is the exact independent checker for an explicit measure or a
polynomial band witness. It contains no h,κ model-generation routine.
`models.py` is the separate synthetic generator. `propose.py` receives only
observations, never truth atoms or generating parameters. `build_benchmark.py`
wires these layers together and records exact outputs.

`hamiltonian_check.py` performs a separate 80-decimal calculation with dense
rotated Hamiltonians, observables, vacuum vectors, and matrix exponentials. It
checks the realization identity numerically to better than 10^-65. This is a
regression test, not outward interval arithmetic. The exact algebraic identity
in Section 3 supplies the universal mathematical argument.

The new program passes 36 exact test methods including 120 unknown-order
rational noisy controls, PSD/radius/endpoint forgery rejections, systematic
nuisance checks, missing-observable rejection, and exact coordinate invariance.
The two vendored checker modules match their retrieved GitHub blob hashes.
No Python program here is machine-proved correct, and no new Lean or GitHub CI
success is claimed. The runtime and file/serialization boundaries remain.

The next scientific validation is not another toy proof replay: it is an
independent theorem review, a precise originality comparison, and a
measurement-derived uncertainty model (including the correct temporal kernel).
No speed, statistical-power, or uncertainty-width superiority over block
Lanczos or convex spectral bounds has been measured in this package.

See `LITERATURE_AUDIT.md` for primary-source comparisons and the novelty boundary.
