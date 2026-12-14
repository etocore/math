# A partial Skolem decision procedure from modular observations

[Skolem.lean](Skolem.lean) proves a sufficient condition for computing the **entire finite zero set** of an integer linear recurrence. It also proves two limitations of the method. The file uses only Lean's standard library.

## What this covers

The reference [SkolemProblem statement](https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/SkolemProblem.lean#L20-L37) uses states ordered from oldest to newest and coefficients ordered from newest to oldest. For example, `[3,-2]` means the next term is three times the latest term minus twice its predecessor. The initial list is truncated or zero-padded to the coefficient count. Order zero has output zero. This file implements those conventions independently using lists. The equivalence to the external Mathlib definitions has not been machine-checked.

A successful certificate gives the finite list in the zero-set description, with no progressions needed. The [full target](https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/SkolemProblem.lean#L172-L181) also asks for unconditional computability, bounds, periodicity and sign results. Those remain outside this proof.

## How the certificate works

1. Choose a modulus m ≥ 2, a prefix length b ≥ 0 and a period q > 0.
2. Check that the **entire state** modulo m agrees at indices b and b + q. Check that each first coordinate from b through b + q − 1 is nonzero modulo m.
3. A repeated state forces the modular orbit to repeat. A term that is zero as an integer would vanish modulo m. Every possible zero therefore occurs before b.
4. Compute the exact integer terms only in the prefix and return the indices that vanish. If the modular check fails, the result is inconclusive. A single exact zero witness still answers the existence question affirmatively.

The principal declarations are `tailCert`, `complete_zero_set`, `certified_decision` and `witnessed_zero`. The theorem `one_hit` proves that the zero set for coefficients `[1,0,0]` and initial values `[5,0,7]` consists of exactly index 1. The checker favors simplicity over speed and recomputes orbits for different indices.

## One modulus can succeed where every prime power fails

Take the order-four recurrence

```text
u[n+4] = 2 u[n+2] − u[n]
(u[0], u[1], u[2], u[3]) = (1, 1, 3, 4).
```

The even terms are 2k + 1 and the odd terms are 3k + 1. Modulo 2 all even-indexed terms survive. Modulo 3 all odd-indexed terms survive. No index vanishes in both observations. The verified certificate uses modulus 6, prefix 0 and period 12.

The theorem `zig_prime_power_hits` proves that **every** prime power nevertheless divides terms at arbitrarily late indices. `zig_sharp` proves that the moduli with a zero-free tail are exactly the multiples of 6. For every m ≥ 2, `zig_exact_cert` proves that the executable check with prefix 0 and period 2m succeeds exactly when 6 divides m. Combining the two partitions at the same index is essential in this example.

## A hard limit

For coefficients `[2,-1]` and initial values `[1,2]`, the sequence is n + 1. It never vanishes, yet every positive modulus divides some arbitrarily late term. The theorem `incomplete` proves that **no choice** of m, b and q passes this checker for that input. Trying more moduli alone therefore cannot turn this test into a complete decision procedure.

## Reproduction

Run `lean -DwarningAsError=true Skolem.lean` in this directory with Lean 4.32.1. The file ends with axiom reports for the main results. No proof from the external project is imported or assumed. These are partial results with no claim of historical priority.
