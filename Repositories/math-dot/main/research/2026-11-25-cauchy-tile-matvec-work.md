# Cauchy tile pivots: measured linear arithmetic is mixed

The [one-tile candidate result](./2026-11-25-cauchy-tile-factorization-plateau.md) uses structural caps, not measured work. This replay compares the finite-precision linear stage KX for a whole target group, with the original Cauchy kernel, existing factorial-aware Newton basis, and independent minimum-valuation pivots for each source tile. It verifies the same modular outputs as directly applying the original matrix. Sample t=2^i, ζ=1, with a fully occupied rescaled packet. Higher precisions P=376 and P=308 are earlier controlled recovery thresholds; the others intentionally probe low precision.

For each basis, compute source forms by summing coefficients on nonzero Boolean input bits; skip any source value that is zero; count actual nonzero target-coefficient multiply-accumulates, not possible monomial tuples. At each parameter point tested 32 deterministic sparse, 32 dense, and one all-ones input (325 total target vectors, all exact). [Runnable replay](../checks/cauchy_tile_matvec_work.js). Pivot preparation separately counted Schur-update multiplications and unit inversions; not directly comparable to the prototype's Newton coefficient preparation. No wall-clock comparison or term streaming was performed.

| a,i,P | Mode forms Newton→pivot | Target multiply-accumulates Newton→pivot (all 65 inputs) | Pivot prep updates / unit inversions |
| --- | ---: | ---: | ---: |
| 5,2,8 | 12→8 | 4,196→4,721 | 292 / 8 |
| 6,3,10 | 32→24 | 15,496→18,753 | 1,240 / 24 |
| 6,3,376 | 32→32 | 30,080→28,940 | 1,456 / 32 |
| 7,5,308 | 64→64 | 92,544→91,959 | 2,016 / 64 |
| 5,0,20 | 8→4 | 6,128→2,858 | 734 / 4 |

The first two controls disprove “fewer live modes means fewer target multiplications”: the realized source values and target zeros also matter. At prior recovery guards the measured linear savings are only 3.8% and 0.6%, with nonzero preparation cost, not the headline structural candidate ratios. The regular low-precision control has a substantial isolated improvement. [Structured matrix–vector multiplication](https://www2.math.uconn.edu/~olshevsky/abstracts/compl.html) is a separate established baseline. Direct addition on Boolean inputs is already cheap for this linear evaluation; the full recursion's reason to use separated modes is not to speed that single matvec. The necessary next benchmark is actual child coefficients with a full source predicate and a null where Newton zeros dominate. Do not extrapolate this result into a counting speedup.
