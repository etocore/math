# Going beyond modular exclusion

[AffineSkolem.lean](AffineSkolem.lean) gives an independent, sufficient test for the same integer recurrences as [Skolem.lean](Skolem.lean). The modular checker fails on the sequence 1, 2, 3, … at every modulus. This test proves that sequence is nonnegative and has no zeros.

## One finite condition

Let v(n) be the entire integer state. Given a starting index b and positive period q, check one exact vector equation.

```text
v(b + 2q) = 2 v(b + q) − v(b).
```

Because the transition is linear, the equation persists at every shift. On each residue r from 0 through q − 1, the output at index b + r + qk therefore equals a + kd, where a is the starting value on this progression and d is the difference to the next one. No test of a single observed coordinate would justify the same conclusion for future shifts.

## What follows from an accepted certificate

- `zero_iff` proves the Boolean function `hasZero` correct. Check the prefix and, on every progression, evaluate the candidate k given by the nonnegative part of the integer quotient −a/d. The direct equality check rejects nonintegral or negative roots. For d = 0, Lean's integer division by zero returns 0, so the same test checks the initial value.
- `exact_tail` characterizes every zero. Each progression is identically zero, has exactly one zero when d ≠ 0 and the candidate passes, or has no zero. The prefix is finite.
- `sign_iff` proves the Boolean function `nonnegative` correct. All terms are nonnegative exactly when the prefix is nonnegative and each progression starts at a nonnegative value with nonnegative slope.
- `million_index` proves that the recurrence with coefficients [2, −1] and initial values [−1000000, −999999] vanishes exactly at index 1000000. The certificate uses b = 0 and q = 1.

If the vector identity fails, both Boolean answers must be ignored. There is no claim that every recurrence admits such a certificate. For example, a nonzero doubling sequence fails for every positive period. These results do not provide the uniform bounds or unconditional decision procedure in the [full target](https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/SkolemProblem.lean#L172-L181).

## Checking with Lean 4.32.1

From this directory run

```sh
lean -DwarningAsError=true -o Skolem.olean Skolem.lean
LEAN_PATH=. lean -DwarningAsError=true AffineSkolem.lean
```

The final axiom reports name only standard Lean axioms. The exact-state test and modular test are separate tools. Neither needs the external proof release.
