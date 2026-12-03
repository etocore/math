# Single-tile Cauchy pivots capture most pruning without dense source forms

The [global mixed-offset replay](./2026-11-25-cauchy-mixed-offset-budget.md) found dramatically fewer candidates but much denser source forms. Instead partition the source columns of each target group into blocks of b adjacent residue tiles, one full target-row set for each block. Factor each rectangular block by the same minimum-valuation Cauchy pivots. Concatenating the resulting modes gives an exact factorization for the whole crossing map without explicitly splitting the target rows by offset. Applicability does not require uniform cross valuations.

**Support accounting.** For n target rows and a block with m≤n columns, a pivot in position k has exactly m−k source positions and n−k target positions over Q. Earlier pivot coordinates are zero; every other Schur entry is nonzero by the exact Cauchy products for distinct points. Thus each block has m(m+1)/2 source positions and nm−m(m−1)/2 target positions, altogether m(n+1). The total across blocks is invariant under partition. Coarsening transfers positions from target to source, rather than increasing their total. This does not mean the arithmetic cost is invariant, as the two sides are used differently and valuations can create additional modular zeros. The original one-sided Newton source support agrees with the one-tile triangular support on these regular tiles. The old source forms are binomial coefficients while the new ones are p-integral ratios; equal support is not equal coefficient evaluation cost.

**Coarsening.** At each precision, the union of separate block factorizations is a valid rank-one expansion for the merged block. By the [Smith threshold argument](./2026-11-25-cauchy-mixed-offset-budget.md), coarsening cannot increase the structural candidate count under a common target degree cap. It need not reduce it.

Matched all dyadic block sizes up to the full bank on three previously used packet controls, with identical tightening, group degree and nodes. Table entries are fractions of the existing factorial-aware Newton candidate count. 

| a,u,i | One tile | All intermediate powers of two | Whole bank |
| --- | ---: | ---: | ---: |
| 6,4,3 | 0.0169681 | same as one tile | 0.00136192 |
| 7,5,4 | 1.18229e−5 | same as one tile | 8.24037e−8 |
| 7,6,5 | 0.000449929 | same as one tile | same as one tile |

In the middle case one tile has 160 source positions per group, unchanged from Newton. A whole bank has 2,080; every intermediate size increased this count without reducing the number of admissible candidates even by one. Thus one-tile pivoting merits benchmarking before introducing any wider coupling. [BigInt replay](../checks/cauchy_tier_budget.js) checks sorted weight monotonicity and support accounting. This is a count of structural possibilities, not nonzero terms from actual predicates. Next: compare the arithmetic of the best single-tile case with Newton under realistic dense and sparse assignments, or move on if this is only an isolated local improvement.
