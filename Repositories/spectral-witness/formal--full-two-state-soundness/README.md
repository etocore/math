# Spectral Witness

Spectral reconstruction, resolution limits, and machine-checkable certificates from finite, noisy data.

Reconstruction methods propose answers; small checkers verify explicit certificates.

## Current mathematical boundary

The principal Lean theorem is

`SpectralWitness.TwoStateFeatures.two_state_moment_certificate_sound`

in `SpectralWitness/TwoChannelCertificate.lean`. For the restricted two-state,
two-channel moment model, it starts from four observed coefficient matrices,
valid deterministic bilinear error bounds, a support bound, the actual compression
columns, verified metric inequalities, and an accepted rational quadratic witness
whose coefficients equal the observed pencil coefficients. It concludes that
both ordered hidden spectral values lie in the expanded witness intervals.

The raw Hankel error bounds, compression relative to `S = P^T P`, exact moment
factorizations, ordered root pairing, and interval expansion are in the proof
chain. `det_ne_zero_of_verified_metric` derives the required hidden compressed
rank from the observable metric checks and valid error bounds. No accurate
oracle subspace or hidden determinant is assumed at the raw-data endpoint.

Formal source is considered checked only at a revision with a passing pinned
Lean build and axiom audit. A green earlier commit is not evidence for a later
revision. The audit enforces every theorem named in `Audit.lean`.

## Generate an independently checked Lean artifact

For accepted **two-channel** version-1 certificates, the repository can emit a
certificate-specific Lean theorem whose constants are the exact observed matrices,
error budgets, compression basis, metric floor, quadratic witness, and claimed
intervals. The emitter is proposal machinery; Lean independently recomputes the
arithmetic predicates needed by the raw theorem.

```bash
python -S scripts/emit_lean_certificate.py \
  certificates/two_state_demo.json /tmp/DemoArtifact.lean \
  --namespace DemoArtifact
lake env lean /tmp/DemoArtifact.lean
```

The generated source includes the SHA-256 digest of the input certificate bytes
for provenance and prints the theorem's axiom dependencies. CI generates and
kernel-checks artifacts for both `two_state_demo.json` and
`legacy_two_channel.json`. A bad arithmetic proposal cannot compile merely
because Python emitted it.

This is deliberately weaker than proving that the Python JSON parser is
extensionally equivalent to a Lean parser. The generated file is the reviewable
serialization boundary: its exact constants and conclusion are what Lean checks.
The one-channel raw path is not yet covered by this artifact generator.

**The Python program itself is not formally verified end to end.** Input-error
budgets and the exact two-state model remain assumptions. There is no claim of
solving phase retrieval, general super-resolution, RH, or UV completion, and no
experimental particle data.

## Run the independent checker

Python 3.11 or later, no third-party packages:

```bash
python -S scripts/verify_certificate.py certificates/two_state_demo.json
python -S scripts/verify_certificate.py certificates/legacy_two_channel.json
python -S scripts/verify_certificate.py certificates/two_state_sheared.json
python -S -m unittest discover -s tests -v
```

An accepted result reports exact rational intervals and its assumptions. Exit
code `0` means the conditional certificate was accepted; `2` means rejected,
malformed, or unreadable. Rejection is not an impossibility result. Accepted
intervals may overlap and therefore fail to resolve the splitting.

The demo and its nonorthogonal-basis variant return
`[623/2500, 627/2500]` and `[1873/2500, 1877/2500]`, with radius `1/1250`.
`RawCertificateExamples.sheared_demo_encloses_compatible_states` instantiates
the raw theorem for these constants and **arbitrary compatible hidden states**.

Optional installation: `python -m pip install -e .`, then
`spectral-witness <certificate.json>`.

## Build and audit

Install Elan using the official Lean instructions, then:

```bash
lake exe cache get
lake build --wfail
lake env lean Audit.lean > axiom-report.txt
python -S scripts/check_axioms.py axiom-report.txt
```

Lean and Mathlib are pinned. Only `propext`, `Classical.choice`, and `Quot.sound`
are allowed in the named theorem dependencies. The audit rejects missing or
duplicate records, unlisted theorem records, and unexpected axioms. It also
requires the principal raw soundness theorem to remain in its manifest.
No proof placeholders, custom axioms, or native-evaluation proof shortcuts are
permitted. `noncomputable` real-valued model definitions are ordinary mathematical
definitions, not proof placeholders or assumptions of their conclusions.

## Project documents

- [Certificate contract](docs/CERTIFICATE.md)
- [Trust boundary](docs/TRUST.md)
- [Claim ledger](docs/CLAIMS.md)
- [Milestones](docs/ROADMAP.md)
- [Provenance](docs/PROVENANCE.md)

The next formal work is to decide whether a native Lean ingestion/checker path is
worth the added engineering cost, and to formalize the one-channel raw endpoint.
The next research milestone remains a concrete Fourier or EFT measurement map.
