# Seesaw inverse-EFT: finite noisy paired-tower research

The source-kernel conventions and mixed Nambu positivity come from Jianlong Lu,
arXiv:2609.00888v1. Existing covariance, Gram, interpolation and moment theory are
not claimed as inventions. This research directory does not change the version-1
certificate core. Written proofs, finite tests, formal verification, physical
matching and originality are separate claims.

## Current result: phase-linked support

Read `PHASE_LINKED_SUPPORT.md`. In ONE active flavor, normalize the source
coefficients at a fixed Mref, with x=(Mref/M)^2 in (0,1], normal weight r>=0,
and unit anomalous phase p. Then

    B_n=sum r x^n, A_n=sum r p x^(n-1/2).

For the two-state baseline x=1/2+-h, r=1/2, and ARBITRARY baseline phases,
let tau=|p_+-p_-|/2 and S=h^2(h^2+tau^2). With the observation contract

    B0,B1,B2,A1,A2,

and equal absolute errors (complex moduli for A), the written proof gives

    S/1728 <= epsilon_* <= 25 S, 0<h<=1/8.

The threshold concerns positive normal spectral weight in BOTH closed radius-h/2
bands. Competitors have arbitrary phases, arbitrary sterile multiplicity, and
arbitrary residues. Lower bounds extend to positive joint measures on mass and
phase. This is not a global minimax mass estimator, unique particle count,
unrestricted multiflavor theorem, loop matching, or experimental result.

The mechanism is a nonnegative mixed residual

    integral |x-d-beta p sqrt(x)|^2 dmu,

whose expectation uses only the stated coefficients and vanishes on the baseline.
Its radial identity has the two target centers as its roots. Exact global window
minorants, not sampled positivity, give the noisy lower side. A three-state
interlacing spectrum with affine complex Yukawa columns gives the matching upper
scale. In the upper construction, a negative relative phase is handled equally
by taking signed theta, or by conjugating all phases and the resulting data;
all stated modulus bounds are unchanged.

At the baseline, V=B2-B1^2=h^2 and D=B0 B1-|A1|^2, so the scale is comparable to
V D. D alone is not evidence of different masses. The full mixed residual and
noise contract remain necessary; inserting arbitrary estimated V,D into the
scaling law is not a certificate.

## A0 is not interchangeable with A2

The same note constructs an exact rational small-phase alternative matching
B0,...,B3,A1 and empty in both bands. A very-heavy tail repairs A0 while altering
all those other quantities arbitrarily little. This obstruction requires NO
upper mass bound and NO uniform collective Yukawa-norm cap. Its tail coupling
cost diverges: it is not an arbitrarily precise perturbative-QFT counterexample.
A cap Ymax implies |Delta A0|^2 <= Delta B0 * Ymax and can remove this mechanism.

The replay uses the same shared noisy observations for this old contract and
then adds A2. The finite witnesses force more than 31.97% of total normal weight
into each target band. This is synthetic source-kernel data, not neutrino data,
confidence levels or a number of particles. The universal claim follows from
the inequality, not from merely excluding the displayed countermodel.

## Earlier results retained, with their boundaries

- `PHASE_ROBUST_SUPPORT.md`: B0,...,B3,A1 gives an h^4 threshold for a COHERENT
  two-state baseline, with arbitrary competitor phases. It is not uniform over
  all baseline phase patterns. Its h^2 mixed-defect test detects mass/phase
  complexity, not necessarily different masses.
- `MULTIFLAVOR_PROJECTION.md`: complex probes reduce to scalar paired moments;
  no general multiflavor minimax rate is established.
- `seesaw_resolution.py`: exact pairwise Nambu-defect and finite-difference
  identities. Their classical algebra and Lu's positivity remain prior work.

## Reproduce and scientific boundary

    python -S -m unittest discover -s research/seesaw_inverse -v
    python -S research/seesaw_inverse/run_paired_phase.py --out /tmp/phase_results.json

The new bound receives measurements, errors and a proposed radial identity, not
hidden atoms. It checks the identity exactly, bounds complex coefficient moduli
from above, and rejects missing measurements or understated output claims.
No new Lean proof, independent peer review, worldwide novelty, or experimental
feasibility claim is made. Current CI must be checked at the actual head.

The next questions are unequal residues and multiple active flavors, and the
physical coupling/mass restrictions that make an A0 comparison meaningful.
Keep internally cancelling baseline aggregates separate from the two individual
baseline residues assumed in the current theorem.
