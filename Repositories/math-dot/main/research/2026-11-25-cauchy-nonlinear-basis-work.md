# Nonlinear replay: fewer structural candidates did not beat Newton

Following the [linear-stage results](./2026-11-25-cauchy-tile-matvec-work.md), compare the same two bases in a complete small nonlinear evaluation. Use rescaled filled packets, one active two-column source tile per group (all other source ports pinned zero), moduli 2^107, 2^174, 2^308 from the earlier recovery settings. Per side the first two Y bits must agree, others are fixed pins. The X predicate allows either one-hot pattern in the active tile, then add the pattern selecting both positions as a separate control. Neither basis changes the physical grouping, source support of the predicate, or ring. Solve the same scalar by a direct evaluator of the original Cauchy row forms as an independent reference.

For each allowed pair of X patterns, substitute the corresponding source-form values into the child polynomials before streaming the nonlinear coefficients. This deliberately favors both bases equally by allowing each to exploit its actual zero source forms and their exact additional valuations, not merely the original structural weight bound. Count executed modular multiply-accumulates in sparse row-polynomial expansion and weight-prefix join; count pivot Schur updates separately. All 39 allowed pattern-pair evaluations per basis match direct, including every nonzero residue. The [standalone BigInt replay](../checks/cauchy_nonlinear_basis_work.js) records counts. These are actual operations of this sparse evaluator, not the cost of the native recursive compiler. No wall-clock or total setup comparison was measured.

| M, source choices | Newton row+join | Pivot row+join | Pivot prep Schur updates |
| --- | ---: | ---: | ---: |
| 32, one-hot | 10,934 | 10,902 | 30 |
| 32, includes dense | 30,960 | 30,162 | 30 |
| 64, one-hot | 63,579 | 70,716 | 62 |
| 64, includes dense | 179,166 | 184,815 | 62 |
| 128, one-hot | 351,369 | 418,144 | 126 |
| 128, includes dense | 992,862 | 1,083,729 | 126 |

The structural pruning advantage reversed at medium and large size once the actual source values and coefficient cancellations were included. At M=128 one-hot calls, row+join work increased by about 19%. The Smith factorization remains correct and supplies an exact structural bound; these results rule out touting its candidate ratios as work ratios. Do not develop this specific basis further without a new certificate preserving actual sparsity or a distinct workload. The narrower Hermite guard is a separate lever and was not compared in this experiment.
