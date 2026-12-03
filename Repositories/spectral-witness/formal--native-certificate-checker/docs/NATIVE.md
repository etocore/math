# Native certificate path

This development is isolated in PR #5, stacked on the raw mathematics in
PR #4. Use the CI result for the exact revision under review. Source code,
a passing library build, runtime tests, and concrete proof replay are different
pieces of evidence; none should be silently substituted for another.

## Guarantees and trust boundaries

`Native.CertificateV1.check_sound` is the general theorem for typed rational
inputs. The checker computes Hankel compression, the reference metric, error
radii, pencil coefficients, discriminant predicates, and canonical endpoints.
Acceptance plus an explicit compatible two-state model implies enclosure of
its ordered hidden values. Pencil identities are proved generally, not assumed
per certificate. No hidden determinant hypothesis is supplied by an input.

`Native.Input.acceptedBytes_sound` composes this result with the defined native
parser/checker. Its conclusion concerns the exact payload returned from the
supplied byte array, under that payload's compatibility hypotheses. It does
not independently prove conformance to every requirement of an external JSON
specification.

Ordinary execution is not a fresh kernel proof of that execution. It relies
on Lean's evaluator/compiler, runtime, OS, file IO, and hardware. The separate
concrete replay produces proof terms and audits their dependencies, without
native-evaluation axioms. Embedding a disk file retains an IO/provenance
boundary: the theorem concerns the embedded text, not an independently proved
claim about which physical file was read.

Model order, positive-residue representation, spectral support, and correctness
of input error budgets are not inferred from acceptance. Rejection does not
prove model incompatibility. Accepted overlapping intervals need not resolve
two states.

## Direct native execution

After the pinned library is built:

```bash
lake build --wfail
lake env lean --run NativeMain.lean certificates/two_state_demo.json
lake env lean --run NativeMain.lean certificates/legacy_two_channel.json
python -S scripts/test_native_checker.py
lake env lean NativeAudit.lean > native-core-axioms.txt
python -S scripts/audit_native_replay.py native-core-axioms.txt --core
```

The acceptance path does not call Python. Python is a differential/adversarial
test driver. `lakefile.toml` also declares a `spectralWitnessCheck` binary target;
its separate build and execution must not be inferred from tests of `lean --run`.

Exit 0 reports exact rational intervals, the radius, disjointness, and remaining
assumptions. Exit 2 reports malformed input, failed arithmetic checks, or IO
failure. The certificate format and Python acceptance rules are unchanged.

## Staged original-input proof replay

The general UTF-8 roundtrip and byte/text equivalence lemmas are compiled in
`SpectralWitness/NativeReplaySupport.lean` before expensive evaluations begin.
Its character-input adapter is proved equal to the original text parser only
under an explicit size bound and a proved character correspondence. It does
not alter or bypass the executable's byte limit or UTF-8 validation.

`NativeReplayData.lean` independently proves arithmetic acceptance for two
proposed typed payloads. These proofs alone do not bind a payload to a file.
The concrete pipeline must additionally establish:

1. `NativeReplayChars.lean`: encoding a proposed character list equals the
   independently embedded original fixture text. The elaborator that proposes
   characters is untrusted; its encoding equalities must be kernel checked.
2. `NativeReplayParse.lean`: the original parser returns the proposed payload,
   using the proved character adapter. Every certificate field must agree.
3. `NativeReplay.lean`: composition with checked acceptance, plus rejection
   examples. The aggregate audit requires all ten concrete replay endpoints.

The files are compiled directly and freshly in that order. They are not cached
as ordinary Lake targets, so changing a fixture cannot silently reuse an old
input proof. CI exposes each stage as a separate required step. To reproduce:

```bash
set -euo pipefail
mkdir -p .lake/build/lib/lean
rm -f .lake/build/lib/lean/NativeReplayChars.olean .lake/build/lib/lean/NativeReplayParse.olean
lake env lean -DmaxErrors=1 -o .lake/build/lib/lean/NativeReplayChars.olean "$PWD/NativeReplayChars.lean" | tee native-replay-chars-axioms.txt
lake env lean -DmaxErrors=1 -o .lake/build/lib/lean/NativeReplayParse.olean "$PWD/NativeReplayParse.lean" | tee native-replay-parse-axioms.txt
lake env lean -DmaxErrors=1 "$PWD/NativeReplay.lean" | tee native-replay-final-axioms.txt
cat native-replay-chars-axioms.txt native-replay-parse-axioms.txt native-replay-final-axioms.txt > native-replay-axioms.txt
python -S scripts/audit_native_replay.py native-replay-axioms.txt
```

Absolute source paths are needed because `include_str` resolves fixture paths
against the source file's parent. Do not run the final file against stale
prerequisite artifacts and describe that as fresh original-file verification.
The replay targets the small demo and sheared fixtures. The legacy fixture is
covered by runtime tests and the separate generated-certificate pipeline, not
by this native original-file replay.

## Native input subset

The native path accepts two observed channels only. Python's one-channel
support is not silently promoted to a proved native path. Missing measurements
are not filled with zero.

The parser preserves object entries until duplicate checks, compares keys after
escape decoding, checks all nine exact schema fields, requires integer state
count 2, checks matrix dimensions and symmetry, and accepts rational strings
with ASCII digits and positive denominators. It rejects zero denominators,
numeric JSON rational fields, decimal/exponent state-count syntax, trailing
non-whitespace input, and invalid UTF-8. Size and recursion budgets are
engineering safeguards, not a full security audit. Surrogate escapes cannot
encode accepted schema keys or rational values and are deliberately rejected.

The runtime suite covers fixtures, repeated roots, support endpoints, escaped
keys/slashes, reordered fields, and forged/malformed inputs. Passing tests are
not a universal proof of parser equivalence or absence of implementation bugs.

## Research boundary

These are conditional spectral enclosures for a specified finite model, not a
new resolution law, recovery of unknown state count, a solution to phase
retrieval, or certification of UV completion. The measurement/noise model
remains the next mathematical research problem after this implementation work.
