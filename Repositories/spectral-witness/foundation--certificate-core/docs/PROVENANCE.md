# Provenance

The checker is a refactoring of the conversation artifact `eft_resolution_stage1/rational_certificate.py`, supplied on 8 September 2026, with stricter parsing, explicit schema versioning, separate exact primitives, no approximate numeric output, and additional adversarial tests. The former experimental scripts are not production dependencies.

- Original archive SHA-256: `eae9bc85d42ffbb248724321a87dc85fce32376a64797fc3bf4ff0570f3a2151`.
- Original certificate SHA-256: `be985ed425496051306612fd551af4029d9ce77bd2d5427d17e063dd5649aafa`.
- `certificates/legacy_two_channel.json` preserves every original numeric field and changes only the schema identifier.
- `certificates/two_state_demo.json` is a deliberately small synthetic diagonal example with roots 1/4 and 3/4. It is not physical data.

The source theorem is Proposition 1 of the earlier `THEOREM_NOTE.md`. Its mathematical contract is restated in CERTIFICATE.md. Neither it nor the full Python implementation becomes a Lean theorem merely because algebraic ingredients have been formalized.

Relevant antecedents, not novelty endorsements:

- Wan and Zhou, matrix moments and inverse EFT: https://arxiv.org/abs/2411.11964
- Batenkov, Goldman, and Yomdin, near-colliding super-resolution: https://arxiv.org/abs/1904.09186
- Li et al., multi-snapshot spectral stability: https://arxiv.org/abs/2105.14304
- Existing project: `etocore/finite-Weil`, `research/collision-filtration`.

Lean toolchain: `leanprover/lean4:v4.32.1`. Mathlib commit: `520045ab14e26149ee970e2e617ca04b09bde5d6`; transitive commits are recorded in lake-manifest.json. This repository imports those packages without redistributing or relicensing their source.
