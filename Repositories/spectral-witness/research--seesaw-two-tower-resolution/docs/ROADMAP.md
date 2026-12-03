# Milestones

## M1: exact certificate foundation

Completed on main via PR #1: exact-rational checking, versioned fixtures,
adversarial tests, pinned Lean algebraic proofs, and CI.

## M2: conditional noisy-spectrum soundness

Active in PR #4 on `formal/full-two-state-soundness`. The raw two-channel theorem
is `TwoStateFeatures.two_state_moment_certificate_sound`; checked status belongs
to a specific passing Lean build and full axiom audit.

The formal source connects four coefficient matrices, bilinear error budgets,
block Hankels, arbitrary compression with `S=P^T P`, observed metric checks,
derived hidden compressed rank, exact moment factorizations, perturbation,
ordered roots, and expanded rational witness intervals. The nonorthogonal demo
replays the raw theorem with nonzero budgets and arbitrary compatible hidden
states. Its computed numeric conditions do not assume the hidden spectrum.

The certificate-specific serialization path is now implemented for two-channel
version-1 inputs. `scripts/emit_lean_certificate.py` emits a standalone Lean
artifact containing the exact certificate constants and a theorem that Lean
kernel-checks by recomputing the metric predicates, witness/pencil identities,
and final interval arithmetic. CI generates and checks artifacts for both the
original demo and the imported legacy certificate. The input byte digest is
embedded for provenance.

This closes the artifact route requested by issue #2 once the PR is reviewed and
merged. It does **not** prove the Python JSON parser equivalent to a Lean parser,
and it does not make the Python program formally verified. A native Lean ingestion
path remains an optional hardening project. The one-channel raw endpoint also
remains open and should be completed before advertising general version-1 formal
coverage.

The audit reads every theorem in `Audit.lean` instead of enforcing only a legacy
four-theorem subset; regression tests guard against coverage drift.

## M3: a useful measurement theorem

Select one actual observation model: phase-preserving multichannel Fourier data
or specified EFT observables. Derive the uncertainty transfer, including
correlations and systematic errors. Missing entries are not zero measurements.
Phase retrieval requires a different identifiability analysis.

Compare carefully with existing Prony, matrix-moment, and multi-observation
stability theory. Seek matched upper/lower bounds and blinded/adversarial tests,
not only reconstructed peaks. The collision resolution law and physical
applications are not automatically proved by a correct certificate checker.

A useful next split is therefore:

1. engineering hardening: one-channel Lean endpoint and, only if worthwhile, a
   native Lean parser/checker;
2. research: define one real Fourier or EFT measurement map and prove how its
   uncertainties feed the certified moment/pencil layer.

## Outside current scope

No web interface, cloud service, funding promises, mass-scale experiment output,
or guessed physical interpretation. Public release and licensing require an
explicit maintainer decision. Do not merge automatically.
