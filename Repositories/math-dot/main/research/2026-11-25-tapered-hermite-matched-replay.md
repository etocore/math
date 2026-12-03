# Matched replay: old versus tighter tapered Hermite recovery

Uses the [original October 25 Cauchy deformation and recovery formula](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex) and the [tight guard/jet bound](./2026-11-25-tapered-hermite-exact-precision.md). The [standalone BigInt replay](../checks/tapered_hermite_replay.js) can be run with Node.js and no dependencies. Tests the polynomial and recovery directly, not the recursive exact-counting implementation.

The replay builds the actual W(T) polynomials over the rationals, constructs F(T) by summing the displayed binary port assignments, checks F(0) against the direct count, builds the actual Hermite inverse rows, and recovers F(0) from truncated jets reduced modulo each schedule's precision. Same left/right tensors, same packing, same nodes, same target precision on both runs. Five admissible rescaled parameter combinations (L=2 or 4, M=2 or 3, M≤L), four Boolean predicate pairs, and two output precisions yielded **40 paired runs**. Both schedules matched the direct count in every run.

| Recovery metric over these runs | Source schedule | Tighter schedule |
| --- | ---: | ---: |
| Retained jet coefficients | 1,216 | 784 |
| Sum of requested bit widths over retained coefficients | 287,392 | 25,128 |

The nominal retained-jet bit budget dropped by about 91%; these are precision-width sums, not a byte-allocation or runtime measurement. The 176 independent highest-jet perturbation tests also verify the stated sharp row loss: one fewer guard bit can flip the top output bit, and the full guard suppresses the same perturbation multiplied by two. These perturbations are arbitrary data errors, not claimed to come from two legal low-degree inputs.

Neither variant ran the publication's recursive child network, extension-field interpolation from sampling values, native parameter scale, or actual mode enumeration. Reducing the number of kept jets does not by itself cut the number of sampling points in the source algorithm, which interpolates the full polynomial at each node. Next: map the tighter per-node precision onto the exact mode enumeration and test actual emitted-mode counts and overhead, or show a barrier to doing so. The replay validates this recovery step, not the paper's complete theorem.
