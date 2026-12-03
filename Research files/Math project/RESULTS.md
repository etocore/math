# Executed results: paired seesaw phase completion

9 September 2026. Source baseline: PR #7, commit 7bb9f47a3c24b6563dcaa84194d347ccb24e58f9.

## Mathematical results written in this package

The A0 tail construction leaves the previous dephased ambiguity robustly unresolved
when masses and total Yukawa norm are unrestricted. The independent A2 completes
a nonnegative mixed residual and a two-band lower certificate uniform over both
baseline phases. For the fixed symmetric two-location, equal-weight baseline,
epsilon <= h^4/320 forces absolute normal weight >=4/25 in each radius-h/2 band.
A common-phase positive alternative gives a matching worst-case upper scale 15h^4.
This is not an upper rate for every fixed noncoherent phase, a matrix-flavor
theorem, an experimental result, or a proof of all-loop matching.

## Executed example

The baseline x locations are 0.4761 and 0.5041. Normal weights are 143/280
and 137/280, summing to one. Both squared-Yukawa phases are nontrivial, with
relative phase about 0.0016 radians.

The at-most-six-state alternative at x=0.4624, 0.49, 0.5184 matches B0..B3 and
A1 exactly and avoids both bands [0.4691,0.4831], [0.4971,0.5111].

At tolerances 10^-12 and 10^-24, at most two added remote states correct A0
EXACTLY while the other old observations stay within tolerance and both bands
remain empty. The unbounded aggregate Yukawa-norm cost is recorded, not hidden.
These are finite-mass constructions at each positive tolerance, not states placed
literally at infinity.

With independently supplied noisy B0,B1,B2,A1,A2 and error 10^-12 per coefficient,
the universal absolute normal-weight bounds are

- left: 0.3261000794823249,
- right: 0.3123857938020986.

The result applies to every compatible spectrum in the declared moment class;
it is not merely rejection of the one displayed alternative. The baseline center
is 0.4901 and weights are unequal; the general bound, not symmetric constants,
is used. Every observation has nonzero rational perturbation. Full rational
inputs, output bounds and constructed alternatives are in RESULTS.json.

## Verification actually performed

- 24 NEW local unittest methods: passed.
- 240 exact-rational noisy arbitrary-phase controls, 1-12 states: included above.
- The standalone replay: passed.
- Two generic SymPy identity remainders: exactly zero.
- Git patch syntax/application check against a local fixture of the retrieved
  workflow: passed. Patch-applied new sources matched tested bytes and their
  24-test suite passed.
- Existing repository test suite/fixtures and Lean audit were NOT run locally.
- No new remote CI run or commit exists for this package.

## Tool/write status

GitHub reads succeeded. The live PR remained at 7bb9f47 at the final inspection.
A create_file attempt returned 'Resource not found: GitHub.create_file'.
After full rediscovery, a create_blob attempt returned
'Resource not found: GitHub.create_blob'. Neither changed the repository.
The patch is prepared for the existing research/seesaw-two-tower-resolution branch.
No permissions conclusion is inferred from these tool-routing errors.

Wolfram's context request failed to connect; evaluator returned HTTP 502.
No Wolfram verification is claimed. The actual symbolic checks used local SymPy.

## Reproduction

    python -S -m unittest -v test_paired_support.py
    python -S run_paired_support.py --out RESULTS.json

Optional, requires SymPy:

    python check_symbolic.py

The patch adds four research files and updates the dedicated seesaw workflow to
discover all tests and replay the new example. It does not change any core
certificate predicates, Lean source, or axiom policy.
