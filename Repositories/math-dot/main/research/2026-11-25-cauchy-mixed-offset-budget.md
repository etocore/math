# Global Cauchy pivots on mixed offsets: fewer candidates, denser source forms

The [regular-block result](./2026-11-25-cauchy-pivot-modes.md) picks independent row and column p-orders when cross valuations are uniform. When offsets mix inside a target group, use the full minimum-valuation pivot on the same Schur formula. This avoids splitting the group into separate row-offset blocks.

At each step the valuation of its remaining entry is v(c)+v(f_i)+v(g_j)−v(x_i−y_j). All candidate pivot valuations are obtainable from the difference-valuation table and the additive updates to f,g. Choose the least. The normalized row/column factors are integral, and the new Schur complement has valuation everywhere at least the previous pivot since integral multiples of its pivot column are subtracted. Unit-triangular eliminations give these ordered pivots exactly as the Smith valuations, as in [ordinary p-adic Smith elimination](https://www.numdam.org/item/10.5802/ccirm.25.pdf), with Cauchy structure preventing the need to update a dense Schur matrix. The resulting factor coefficients still require the actual unit data; the valuation table suffices only for weights. Checked 298 choices against direct rational Schur complement calculations in 96 mixed matrices.

**Candidate monotonicity.** Any valid rank-one expansion with certified weights w_j gives, upon reduction modulo p^P, a factorization through at most #{j:w_j<P} factors, because the others vanish. Over the chain ring the number of surviving Smith factors is the minimum such dimension (see the [factorization argument](./2026-11-25-parity-lift-width-obstruction.md)). Thus sorted Smith weights dominate sorted old weights coordinatewise, padding the Smith list by +infinity if needed. Map a tuple of new exponents injectively to the corresponding first old exponent positions in each target group. Its old weight is no larger and its per-target total degree is unchanged. The purely structural budget enumerator therefore emits no more candidates when its group degree constraints are identical. This does not compare additional support filters or arithmetic costs.

**Matched structural controls.** Whole fully occupied single packets from the [guard controls](./2026-11-25-newton-mode-budget-controls.md), same tightened P and same factorial-aware baseline. Held t=2^i, ζ=1. Measured exact BigInt tuple counts with unchanged row-degree caps for both target groups. Also count nonzero source coefficient positions per group over Q, before any modular zeroing.

| a,u,i | P | Fraction of candidates relative to Newton | Source coefficient positions Newton→global pivot |
| --- | ---: | ---: | ---: |
| 5,4,0 | 1,787 | 0.999999999999 | 136→136 |
| 6,4,3 | 376 | 0.001362 | 80→528 |
| 7,5,4 | 605 | 8.24e−8 | 160→2,080 |
| 7,6,5 | 308 | 0.000450 | 96→2,080 |
| 8,5,4 | 2,236 | 3.75e−21 | 576→8,256 |

The [replay](../checks/cauchy_mixed_offset_budget.js) reports exact counts. The regular whole i=0 control removes essentially nothing at this guard; the strong structural differences occur on mixed offsets but make the sources much denser. These are not nonzero child counts, and one cannot assume a speedup overall. Next useful comparison: evaluate a tiered factorization (one or several adjacent tiles per pivot block) at identical packing and precision, measuring both support cost and actual child work on sparse and dense sources. No native timing, asymptotic gain, or worldwide novelty claim.
