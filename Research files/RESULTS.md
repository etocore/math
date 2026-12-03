# Executed result: a scalar EFT matching bridge

## Repository checkpoint

Repository: etocore/spectral-witness.
Draft PR #6: research/eft-crossing-angular-moment -> formal/full-two-state-soundness.
Head e676ab10288212106d902e4662e102806dad7699. The PR is unmerged.
The research code and a self-contained research note are committed under
research/eft_crossing. Existing Lean files and certificate predicates are unchanged.

GitHub EFT crossing research run #1, ID 34299833564, completed successfully.
Its exact-research job 102304185569 passed twenty test methods and reran the
forward-versus-angular example successfully. The separate Certificate core
workflow #105 was still running at the last status checkpoint in this report.
No new Lean theorem, local Lean build, or new axiom audit is claimed.

## What was derived

A classically stable, local scalar potential produces the tree-level process
chi phi_a -> chi phi_b. Both s/u exchange diagrams and the contact term are
included. The positive moment coordinate is

    x = Lambda^4/(M^2-2m_light^2)^2,

not the earlier unsymmetrized inverse-mass-squared coordinate. Forward nu^(2r+2)
coefficients give C_r=integral x^r dSigma. The mixed coefficient

    -Lambda^6/3 [nu^2 t] A_11 = integral sqrt(x) dSigma_11

is independent information lost by forward projection. This is specific to the
stated spin-zero tree exchange class. No CMS observable has been matched.

The new written theorem proves, for the specified baseline-centered support
problem and 0<h<=1/8, 0<=kappa<=1/4,

    h^2(h^2+kappa^2)/14400 <= epsilon_angle*
                          <= 15h^2(h^2+kappa^2).

The old four-forward threshold is comparable to h^2 kappa^2. The new lower
proof uses a Hermite remainder for -sqrt(x); its upper proof is an explicit
positive three-state alternative. These are written analytic arguments,
not extrapolations from tests and not Lean-checked results.

## Exact noisy example

Parameters: h=41/1682, kappa=1/1000000, normalized per-coefficient budget=10^-11.
The chosen light field mass in the optional physical propagator replay is 0.1,
and Lambda=1; these are arbitrary reference units, not GeV data.

Nonzero rational noise is applied to all four matrices and the extra scalar.
The baseline and the five-state alternative both fit the four-matrix contract.
The alternative has no support in either closed target band. The added angular
scalar rejects it, and two independent whole-interval witnesses yield:

| Band in x | First-channel fractional weight lower bound, rounded |
|---|---:|
| [1559/3364,1641/3364] | 0.49588083341063605 |
| [1723/3364,1805/3364] | 0.49587975447622684 |

These inequalities hold for every compatible positive matrix measure, not only
for the displayed competitor. They are spectral fractions, not confidence
levels, elementary-particle counts, or fraction guarantees throughout the entire
h,kappa domain. Exact rational outputs are in benchmark.json.

## Validation actually executed

- Twenty standard-library-only test methods passed locally and on GitHub.
- Tests include 80 unknown-order noisy rational controls with 1-10 atoms.
- The finite global residual inequality is checked by an exact factorization
  and nonnegative Bernstein coefficients on the full interval.
- Seven optional SymPy identities reduced to zero locally.
- An optional 80-digit calculation evaluated the full physical s/u propagators
  with masses/couplings reconstructed from both spectra. Maximum forward
  discrepancy was 1.80e-79 (rounded upward); mixed-derivative discrepancy was
  below 2.11e-81. These are high-precision floating checks, not interval proofs.

The optional symbolic and high-precision scripts and local logs are included
in this download. They are not required by the committed GitHub research CI.
The repository code differs from the downloadable core files in comments and
explicit imports, but produces the same checked finite results in its own CI.

## Limits

The Lagrangian supplies a tree-level field-theory interpretation, not an
all-loop or nonperturbative UV completion. Couplings can be scaled small for
fixed examples, but the resulting loop error has NOT been bounded relative to
the very small information threshold. The geometric series remainder in the
note controls tree truncation only. Higher spins and additional interactions
can change the angular kernel. Statistical coverage, collider matching,
independent mathematical review, and precise literature novelty remain open.
