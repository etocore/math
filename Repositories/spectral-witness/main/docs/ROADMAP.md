# Milestones

## M1: small algebraic certificate core (this branch)

Deliver an independent exact checker, versioned fixtures, adversarial tests, pinned Lean builds, and real-root soundness for rational quadratic witnesses. Keep the strict positive-metric lemma and determinant identity explicit. Preserve the old numerical example without importing its entire experimental framework.

## M2: full conditional noisy-spectrum theorem

Formalize, in order:

1. Real symmetric matrices and the two-state factorization `H0=OO^T`, `H1=OXO^T`.
2. The rank consequence of the verified observed-metric inequality.
3. The error propagation from four coefficient budgets to two block-Hankel quadratic-form budgets.
4. The generalized Rayleigh/min-max enclosure with denominator beta.
5. A Lean implementation of certificate checking with an acceptance-implies-enclosure theorem.
6. Certificate ingestion or generated proof artifacts with an explicit serialization boundary; replay the legacy certificate.

Completion means a successful Lean build, declared standard axioms only, and a theorem for all admissible inputs. Formalizing one example or assuming the desired perturbation bound is not completion. The theorem must retain the model-order and valid-input-bound assumptions.

## M3: a useful measurement theorem

Choose one observation model before adding complexity: phase-preserving multichannel Fourier samples or a specified set of EFT observables. Derive the uncertainty transfer, including correlations and systematic errors. Missing entries are not zeros. Phase retrieval requires a different identifiability analysis.

Compare against Prony, matrix-moment, and multi-snapshot spectral literature. Seek matched upper/lower resolution guarantees, not merely successful peak plots. Validate with blinded simulations, adversarial noise, near-parallel channels, and unresolved cases. No new-physics or novelty claim without that work.

## Not in the foundation

No web interface, cloud service, funding promises, mass-scale experiment output, arbitrary-dimensional numerical framework, or guessed physical interpretation. Licensing/public release is an explicit maintainer decision rather than an assumption made during repository initialization.
