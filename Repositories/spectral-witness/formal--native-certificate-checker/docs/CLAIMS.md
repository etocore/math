# Claim ledger

Formal source is evidence of a checked theorem only at a revision whose pinned
Lean build and complete named-theorem audit pass. Tests are not proof of program
equivalence, and mathematical proof is not evidence of novelty.

| Claim | Evidence / boundary |
|---|---|
| Integer/fraction-only Python acceptance | Implemented; boundary and CLI tests |
| Rational root enclosure and Sylvester soundness | Lean algebraic core; matching CI required |
| Ordered two-state noisy-root enclosure | `ordered_noisy_roots_pair_with_states_scale` |
| Arbitrary compression with reference `P^T P` | Raw/compressed error lemmas and metric-scale theorem |
| Exact raw matrix-moment factorization | `two_state_exact_compressed_metric` and `two_state_exact_compressed_signal` |
| No separate hidden compressed-rank assumption | `det_ne_zero_of_verified_metric` derives rank from metric checks and valid errors |
| Conditional two-channel raw-moment enclosure | `two_state_moment_certificate_sound` |
| Raw constant replay with nonzero budgets and nonorthogonal basis | `sheared_demo_encloses_compatible_states`; arbitrary compatible hidden model |
| Certificate-specific Lean artifacts from JSON inputs | `emit_lean_certificate.py`; generated theorem re-checks certificate arithmetic in Lean |
| Original demo artifact replay | Generated from `two_state_demo.json` and kernel-checked in CI |
| Imported legacy artifact replay | Generated from `legacy_two_channel.json` and kernel-checked in CI |
| Generated endpoint axiom dependencies | Both fixture artifacts print only `propext`, `Classical.choice`, `Quot.sound` on the passing revision |
| Full enforcement of named theorem axiom dependencies | Manifest-derived audit; tests reject forbidden/missing/unlisted output |
| Python/JSON equivalence to a verified Lean parser/executable | Open; not claimed |
| Source-certificate byte provenance for artifacts | SHA-256 digest embedded by emitter; provenance aid, not a formal parser-equivalence proof |
| One-channel raw soundness endpoint in Lean | Open; Python path is implemented/tested |
| General Fourier, phase retrieval, all EFTs, or UV completion | Not claimed |
| New mathematics or superiority to closest prior work | Not established |

The joint-collision research and earlier floating-point sweeps remain motivation,
not automatically formalized results. In particular the h/kappa resolution law
is not established by this certificate soundness development.
