# Spectral Witness

Spectral reconstruction, resolution limits, and machine-checkable certificates from finite, noisy data.

Spectral Witness investigates what finite, uncertain observations can establish about an underlying spectrum. Reconstruction methods propose answers; small checkers verify explicit certificates.

## First milestone: a two-state certificate core

This repository starts with an exact-rational checker for a restricted two-state matrix-moment model and the first Lean proofs underlying its algebra. It is **not yet a formally verified end-to-end spectral reconstruction system**.

- **Python:** reconstructs the compressed pencil from the supplied data, verifies the metric floor and square-root witness, and checks the expanded spectral intervals. Acceptance uses integers and fractions only.
- **Lean:** formalizes real quadratic-root enclosure, the soundness of its exact rational acceptance predicates, a 2-by-2 positive-definiteness lemma, and the pencil determinant identity. A CI build, not this README alone, establishes the checked status of a revision.
- **Not yet formalized:** the noisy-model perturbation/min-max argument, the link from model assumptions to the exact compressed spectrum, JSON parsing, and equivalence of the full Python checker to a Lean implementation.

There are no claims here of solving phase retrieval, the Riemann hypothesis, general super-resolution, or UV completion. There are no experimental particle measurements.

## Run the independent checker

Python 3.11 or later, with no third-party packages:

```bash
python -S scripts/verify_certificate.py certificates/two_state_demo.json
python -S scripts/verify_certificate.py certificates/legacy_two_channel.json
python -S -m unittest discover -s tests -v
```

An accepted result includes exact rational intervals and explicitly lists the model and error assumptions. Exit code `0` means this conditional certificate was accepted; `2` means rejected, malformed, or unreadable. Rejection does **not** establish that no compatible model exists. Overlapping intervals may be valid but do not resolve the splitting.

The small demo returns `[623/2500, 627/2500]` and `[1873/2500, 1877/2500]`. Its input error budgets are assumptions, not uncertainty estimates inferred from data.

Optional installation: `python -m pip install -e .`, then `spectral-witness <certificate.json>`.

## Build the formal layer

Install Elan using the official Lean instructions, then:

```bash
lake exe cache get
lake build --wfail
lake env lean Audit.lean > axiom-report.txt
python -S scripts/check_axioms.py axiom-report.txt
```

Lean and Mathlib are pinned. `Audit.lean` names the public soundness theorems. The audit allows only `propext`, `Classical.choice`, and `Quot.sound`; proof placeholders, compiler-evaluation axioms, and project-specific axioms are not accepted. There is no use of `native_decide` in these proofs.

## Where to work

- [Certificate format and mathematical contract](docs/CERTIFICATE.md)
- [Trust boundary and formalization status](docs/TRUST.md)
- [Claim ledger](docs/CLAIMS.md)
- [Next milestones](docs/ROADMAP.md)
- [Provenance](docs/PROVENANCE.md)

The next milestone is a Lean proof that acceptance implies the **full conditional noisy-spectrum enclosure**, not merely an algebraic root bound. Broader physics and Fourier-measurement applications follow after that boundary is closed and the existing mathematics is independently reviewed.
