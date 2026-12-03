# Claim ledger

A claim advances only when its evidence is committed and checked. Formal source is not evidence of successful compilation without a passing build for that revision.

| Claim | Evidence / status |
|---|---|
| Integer/fraction-only Python acceptance | Implemented; independent tests and CLI smoke tests |
| Imported two-channel certificate replays | Tested under the new explicit schema; numeric fields preserved |
| Real quadratic-root enclosure | Lean theorem `quadratic_root_enclosure`; checked status determined by CI |
| Rational quadratic witness soundness | Lean theorem `QuadraticWitness.check_sound`; checked status determined by CI |
| Strict 2-by-2 Sylvester criterion suffices | Lean theorem `Symmetric2.sylvester_sound`; checked status determined by CI |
| Pencil determinant coefficient identity | Lean theorem `pencil_polynomial_identity`; checked status determined by CI |
| Noisy two-state perturbation enclosure | Written argument in CERTIFICATE.md; NOT yet formalized |
| Full checker acceptance implies model-spectrum enclosure in Lean | Open first major formalization target |
| JSON/Python checker equivalence to Lean implementation | Open; no equivalence claim |
| General multichannel Fourier resolution theorem | Open research target |
| General phase retrieval, all EFTs, UV completion | Not claimed |
| New mathematics or superiority to best prior work | Not established |

The earlier joint-collision research and floating-point sweeps motivate the project. They are not silently upgraded to formal theorems by importing a certificate fixture.
