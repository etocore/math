# Working rules for Spectral Witness

- Read README.md, docs/TRUST.md, and docs/CLAIMS.md before changing a claim.
- Separate untrusted proposals from acceptance logic. Never use floating results to accept a certificate.
- Use exact integer/fraction strings for all certificate numeric fields; changing predicates changes the certificate contract.
- Prove general Lean statements; a computed example is not full checker soundness.
- Do not commit proof placeholders, new axioms, or native-evaluation proof shortcuts.
- Keep exact model order, positive-residue representation, support, and input-error assumptions visible.
- Use feature branches and reviewable pull requests; do not rewrite history or merge automatically.
- Run `python -S -m unittest discover -s tests -v`, both fixture checks, `lake build --wfail`, and the axiom audit. Report unavailable checks instead of claiming they passed.
- Preserve source provenance. Do not describe imported numerical evidence as peer review or formal certification.
- Keep synthetic data separate from physical measurements; do not introduce a license or public release without the maintainer's decision.
