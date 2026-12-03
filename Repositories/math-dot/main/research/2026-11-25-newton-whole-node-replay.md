# Full one-sample Newton evaluation with a sparse boundary control

This advances the [two-mode slice](./2026-11-25-newton-nonzero-two-mode-slice.md) to a complete evaluation at one (t,zeta) per fixture. Not an end-to-end run: the packet is manual, the boundary predicates are deliberately structured, and no native recursive child algorithm is timed.

Use the [published Cauchy kernel](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex) with M=L, t=2^i and zeta=1. In each source group, allow two X assignments: pick exactly one of the columns j=0 and j=1 in one designated tile, and zero elsewhere. In each target group, pin Y to a specific assignment except for one unconstrained row. These are product predicates over groups. The unrestricted Y row drops out exactly because l_0+l_1=1. Across the whole packet, all other source modes vanish: the other tiles are zero, and binom(j,b)=0 for j=0,1 and b≥2. Thus the only modes remaining are b=0,1 of each chosen tile, not an artificial omission in this fixture.

For each group and its two possible local X choices, multiply the remaining affine row factors in two formal variables with coefficient weights w_0=a+1−i and w_1=w_0+1. The constant and crossing coefficients come from the original kernel at j=0,1. A source factor for mode 1 excludes X=j=0 only when the corresponding exponent is positive, so compute child coefficients conditional on that flag in the opposite group. Combine them with the full shared-budget filter, under each precision. Compare the entire result to direct evaluation of the original Cauchy expression on all four X choices after summing the free Y rows. All four fixtures passed at both budgets; every weight-pruned product was zero in its target ring, and all four final residues were nonzero.

| a,u,i | Old→tight precision | Budget-allowed products | Nonzero products |
| --- | ---: | ---: | ---: |
| 5,4,3 | 2,337→107 | 18,496→18,206 | 18,496→5,328 |
| 6,5,4 | 4,897→174 | 278,784→208,521 | 278,784→23,470 |
| 7,6,5 | 10,369→308 | 4,326,400→2,352,057 | 4,326,400→141,135 |
| 5,3,0 (null) | 9,761→2,142 | 18,496→18,496 | 18,496→18,496 |

The [exact BigInt replay](../checks/newton_whole_node.js) counts legal product tuples and actual nonzeros; it groups coefficient sums by weight to avoid explicitly multiplying every pair. The main row represents 1,974,343 (45.6%) fewer legal products for a naive tuple traversal. It does not measure runtime and cannot all be counted as saved child contractions; shared child data and the specialized coefficient evaluator change the cost model. Separately, direct evaluation is cheap on these sparse predicates, so this is a correctness and mode-pruning control and is not a benchmark demonstrating an algorithmic win over direct counting. Next: preserve genuine varying subtree predicates, test multiple sampling points and include the costs of producing child coefficients and recovering the target value.
