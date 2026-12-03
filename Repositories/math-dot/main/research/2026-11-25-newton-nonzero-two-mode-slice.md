# Matched nonzero terms in a two-mode slice of the packet kernel

This extends the [structural budget counts](./2026-11-25-newton-mode-budget-controls.md) with actual coefficient values. It is an exact two-mode slice of rescaled single-packet controls, not a native run.

Fix the same filled packet and node t=2^i, zeta=1. In each target group g retain only the highest Newton mode b=D/2−1 of tile y0=g 2^i; set every other mode exponent to zero. In each source group pin X to select just j=b in the chosen tile, so this mode's source factor is binom(b,b)=1. In the target rows x pin Y to the parity of the local linear form, which is one exactly when the sole selected local column y satisfies y−x=t. Thus all local factors are odd before adding a crossing term. The per-group child contraction for an exponent k in this slice is exactly the coefficient of Z^k in a product of affine polynomials, as each group's boundary assignments are pinned. Compute those coefficients modulo the old precision using the [source Cauchy kernel](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex) and Newton coefficients. Combine the two groups by multiplying coefficients. Reduce the same products to the tighter precision and check every omitted product is zero there. Compare each sum against the old sum reduced to the same precision. This is not a check that the slice equals the whole tensor evaluation.

| a,u,i | Old→tight precision | Budget-allowed pairs | Nonzero pairs |
| --- | ---: | ---: | ---: |
| 6,4,0 | 28,225→6,862 | 1,089→1,089 | 1,089→1,089 |
| 6,4,3 | 6,721→376 | 1,089→918 | 1,089→399 |
| 7,5,4 | 13,249→605 | 4,225→2,794 | 4,225→811 |
| 7,6,5 | 10,369→308 | 4,225→2,847 | 4,225→596 |
| 8,5,4 | 38,401→2,236 | 16,641→9,738 | 16,641→2,850 |

The first row is a deliberate null: precision drops but nothing can be skipped by either test. The other rows directly separate what a schedule budget can skip before evaluation from additional zero values discovered after evaluation. Do not equate a zero product with automatically avoiding a child call. The [BigInt replay](../checks/newton_two_mode_slice.js) reconstructs each group's affine product at one as a cross-check and verifies both versions' matched residues.

Still untested: how much of this survives in all modes, at all sampling points, with inherited precision, actual packet packing and realistic predicates; or whether earlier certificates make these reductions redundant. The next useful benchmark is a small whole evaluation with at least one precision threshold crossing and actual call accounting, rather than another large structural candidate ratio.
