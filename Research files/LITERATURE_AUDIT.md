# Primary-source comparison and novelty ledger

Inspected 8 September 2026. This is a bounded comparison of specified sections,
not an exhaustive priority search, an independent referee report, or a claim
that an unpublished result is new. Search results from AI-generated review
sites were not used as technical evidence.

## R1. Blossier, Della Morte, von Hippel, Mendes, Sommer

*On the generalized eigenvalue method for energies and matrix elements in
lattice field theory*, arXiv:0902.1265, JHEP 04 (2009) 094.
https://arxiv.org/html/0902.1265

The correlator spectral representation and extraction of energies using a
matrix generalized eigenvalue problem are established starting points. This
benchmark does not originate that physics-to-moments correspondence. The
finite-dimensional Hamiltonian construction here is an elementary explicit
realization, not a new lattice method. The application uses a vacuum
exponential kernel; actual periodic-time data require a different kernel or
controlled correction.

## R2. Hackett and Wagman

*Block Lanczos algorithm for lattice QCD spectroscopy and matrix elements*,
arXiv:2412.04444; Phys. Rev. D 112 (2025) 014514.
https://arxiv.org/html/2412.04444
https://doi.org/10.1103/fp74-q35q

Sections IV.1-IV.2 discuss convergence and residual bounds. The residual bound
controls distance to a closest transfer-matrix eigenvalue, not necessarily an
individually designated eigenvalue. The paper states that practical residual
bounds need the next Lanczos iteration, so the final available iteration does
not supply that particular residual bound. Sections V and VI discuss noisy
correlators, filtering, bootstrapping, and the connection with GEVP.

Our target is a lower spectral-weight bound valid uniformly over all positive
measures in a declared joint uncertainty region, not a newly invented Ritz
residual enclosure. Unknown extra states and certified energy information are
therefore not unique to our project. We have NOT implemented the full block
Lanczos method, rerun its examples, or proved superior performance. A future
comparison must give every method the same times, operators, and uncertainty
information, including any extra time needed for a residual.

## R3. Scott Lawrence

*Model-free spectral reconstruction via Lagrange duality*, arXiv:2408.11766.
https://arxiv.org/html/2408.11766

Section III formulates positivity-compatible spectral-functional bounds using
convex duality and a data-compatibility statistic. Section VII explicitly
identifies PSD matrix-valued spectra for multiple operators and discusses
unmodeled states and additional linear constraints. Thus the general goal of
bounding functionals over all compatible spectra and the multi-operator
extension are prior art. The discussion also distinguishes intervalwise
completeness from arbitrary curves drawn through a collection of bounds.

Our rational support-function calculation is an elementary implementation of
this established principle. A certificate for each band is simultaneously
valid on the declared common compatibility set; this is not an assertion that
all independently extremizing spectra coincide.

## R4. Sophie Mutzel and Antoine Tilloy

*Certified spectral functions from lattice Monte Carlo data*,
arXiv:2606.09791v1 (2026).
https://arxiv.org/html/2606.09791v1

Sections II-III describe the positive spectral representation, joint
Mahalanobis compatibility, and primal/dual spectral-functional optimization.
Section III.1 explicitly includes rectangular spectral windows. Section III.3
uses envelopes to obtain finite rigorous relaxations, rather than treating a
finite support grid as complete. Their applications include lattice phi^4
Monte Carlo data; our present deterministic synthetic example does not.

We therefore do not claim novelty for covariance-aware spectral-window
certification, positivity, or independent dual witnesses. Our limited
polynomial templates work because uniformly sampled exponentials become
monomials in x. This is not a general replacement for their kernel-envelope
hierarchy or convergence guarantees. The ellipsoid in our benchmark is
declared, not statistically calibrated from configurations.

## R5. Shi-Lin Wan and Shuang-Yong Zhou

*Matrix moment approach to positivity bounds and UV reconstruction from IR*,
arXiv:2411.11964; JHEP 02 (2025) 168.
https://arxiv.org/html/2411.11964v1
https://doi.org/10.1007/JHEP02(2025)168

The paper develops matrix moments for EFT positivity and UV reconstruction.
Section 3.2 discusses truncated moments and flat extensions; Section 5 treats
reconstruction and determinacy. Those mechanisms must not be claimed as new.
Our support argument requires neither discovery of a flat extension nor a
unique finite realization. Its construction explicitly permits extra positive
states. That distinction does not itself establish originality of the local
channel/collision scaling. We do not use positivity alone to claim a
crossing-symmetric or otherwise complete QFT.

## R6. Eftekhari, Bendory, Tang

*Stable Super-Resolution of Images: A Theoretical Study*, arXiv:1805.09513.
https://arxiv.org/abs/1805.09513

The paper's stated result includes positive-measure recovery with additive
noise and model mismatch and uses interpolation constructions. Thus moving
beyond exact sparsity is not an untouched subject. Only its abstract-level
scope was checked for this audit; a theorem-by-theorem comparison against its
constants, kernels, and metrics remains necessary before a priority claim.

## What is and is not claimed by this package

| Candidate statement | Status |
|---|---|
| Matrix moments reconstruct spectra | Established framework, not ours |
| Positive spectra yield dual functional/window bounds | Established framework, not ours |
| Correlated errors can be propagated by a support function | Standard convex/linear algebra |
| Correlation matrices give a moment problem after exponential coordinates | Established/elementary |
| Exact rational evaluation of a finite witness | Implementation contribution, not new physics |
| Four-moment threshold proportional to h²κ² in our defined benchmark | Written constructive project result |
| One scalar higher moment changes it to h²(h²+κ²) | Written constructive project result |
| The exact joint specialization is absent from prior literature | NOT established |
| A field-theory application or head-to-head method advantage | NOT demonstrated |

The potential original unit is the complete quantitative comparison of
channel degeneracy, collision scale, observation order, and unknown state
count in this specific support problem, with explicit positive countermodels.
Even that may be a short specialization of existing matrix-moment or
system-identification results. A specialist should compare the precise
hypotheses and conclusions before any submission claims priority.

## Next review questions

Does existing positivity/moment theory directly give the h²κ² dependence and
matching construction? Is the extra-scalar comparison already implicit in
known dual interpolation or flatness bounds? What changes for a fixed amount
of first-operator weight uniformly as κ→0? Which stochastic measurement model
makes the ellipsoid credible and how does its shape depend on κ? Which bounds
survive the finite-temperature kernel or a known microscopic operator algebra?

These questions are not answered by finding no exact phrase in a search.
