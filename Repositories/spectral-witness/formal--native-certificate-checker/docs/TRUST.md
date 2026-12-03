# Trust boundary

## Python execution

The checker parses bounded JSON, reconstructs the compressed pencil, verifies
rational metric/discriminant predicates, and checks the final intervals with
`fractions.Fraction`. Its acceptance arithmetic has no NumPy/SciPy dependency.

The observations, valid error budgets, exact two-state representation, and
spectral support are hypotheses. Acceptance does not infer them from data.

## Formal mathematics

For revisions with passing pinned Lean CI and the full named-theorem audit,
`TwoStateFeatures.two_state_moment_certificate_sound` establishes the conditional
two-channel raw-moment enclosure. Its chain includes:

- raw two-state moment and Hankel factorizations;
- aggregation of four coefficient errors into two Hankel error budgets;
- arbitrary compression measured relative to `P^T P`, not an assumed identity;
- metric positivity and hidden feature nonsingularity derived from the checks;
- ordered noisy-root perturbation and rational witness interval enclosure.

The coefficient error hypothesis is `CoeffErrorBound`, the Euclidean bilinear
bound `|z^T E w| <= eps ||z|| ||w||`. Its norm parameter is constrained to be
nonnegative and have square equal to the explicit Euclidean squared norm.
The theorem does not yet use Mathlib's matrix operator-norm API directly.

Hidden compressed nonsingularity is not separately assumed at the raw endpoint.
It follows from `S > 0`, `Bhat - beta S > 0`, `eta0 < beta`, and the valid metric
error bound. This does not infer the number of hidden states in an arbitrary
system. The exact model remains a condition of the theorem.

## Generated proof artifacts

`scripts/emit_lean_certificate.py` converts any accepted **two-channel** version-1
certificate into a standalone Lean source file. The generated theorem embeds the
exact observed matrices, budgets, basis, support bound, metric floor, quadratic
witness, and claimed intervals, then invokes the raw soundness theorem while
using Lean to discharge all certificate-specific arithmetic.

The emitter is proposal machinery, not the trusted checker. A faulty or malicious
translation does not establish the claimed enclosure unless the emitted theorem
still type-checks. Lean independently re-checks the metric predicates, witness
validity, pencil-coefficient identities, interval arithmetic, and theorem
composition. The generated file also records a SHA-256 digest of the exact source
certificate bytes as provenance. That digest helps bind a retained artifact to a
specific byte sequence, but Lean does not itself parse or hash the JSON.

CI enumerates every committed `certificates/*.json`, runs the exact Python checker,
emits a fresh Lean artifact for each certificate, and kernel-checks each artifact.
Adding a new committed certificate therefore extends the CI replay automatically;
there is no hand-maintained fixture list. Adversarial tests require artifact
emission to fail for forged intervals, metric floors, and discriminant witnesses,
and check deterministic generation and source-byte digest changes.

## What remains outside

The Python JSON parser and the Python-to-Lean translation have not been proved
extensionally equivalent to a native Lean parser. The generated Lean source is
therefore an explicit, reviewable serialization boundary rather than a formal
verification of the Python implementation. A user relying on the formal guarantee
should retain the exact source certificate and generated Lean artifact, verify the
recorded digest externally, and kernel-check the artifact with the pinned toolchain.

The one-channel raw case is implemented/tested in Python but is not the current
formal raw endpoint or generated-artifact path. A native Lean version-1 certificate
parser would remove the remaining translation trust and is the natural final step
if we want acceptance of the original JSON bytes themselves to be kernel-derived.

Thus a checked mathematical soundness theorem plus a checked generated artifact
is still not a formally verified Python program.

## Axiom audit

`Audit.lean` is the named-theorem manifest. `check_axioms.py` reads all its names,
requires the principal endpoints, rejects missing/duplicate/unlisted output,
and checks each dependency list against the standard allow-list.

A review found that the earlier script printed many theorem dependencies but
enforced only the original four-name subset. The script now enforces the complete
manifest, and regression tests inject a forbidden axiom into the new raw endpoint
alone. A passing fresh full audit is required for formal claims.

## Explicit limits

Rejected certificates do not establish impossibility. Overlapping intervals
may be valid but unresolved. Incorrect input budgets invalidate the guarantee.
Unbudgeted extra states, contact terms, and continua are outside the model.
No parser/code-execution hooks are permitted in certificates. Input size limits
are not a comprehensive denial-of-service security audit.
