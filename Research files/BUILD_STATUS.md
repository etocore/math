# v9 build status

This bundle adds a referee-style proof file:

- `paper/finite_prime_operators_rigorous.tex`
- `PROOF_AUDIT.md`

The older exposition and implementation are retained for comparison.

The result is now separated into two layers:

1. **Analytic theorem layer:** exact definitions and proofs under explicit hypotheses.
2. **Regression layer:** tests showing the extracted operators match `scripts/lfun.py`.

The next theorem-level numerical target is an interval-certified perturbation estimate for a named pair of same-parity characters, such as `chi_-3` and `chi_-4`.
