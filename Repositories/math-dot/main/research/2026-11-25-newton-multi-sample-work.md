# Matched arithmetic-work replay over multiple Cauchy nodes

Extends the [whole-node sparse-boundary control](./2026-11-25-newton-whole-node-replay.md). The same fixed sparse X predicates are used, but at each target group the first two Y bits must now agree (a coupled constraint, not two pins or two independent free bits). The other Y pins are held fixed across the four choices of t. Test ζ=1 and t in {−3·2^i,−2^i,2^i,3·2^i} for each of a,u,i=(5,4,3),(6,5,4),(7,6,5). The new constraint contributes the affine-product factor l_0(x)l_0(y)+l_1(x)l_1(y), of mode degree at most two. All constraints and packing are identical between guard schedules.

The [standalone replay](../checks/newton_multi_sample_cost.js) executes both runs separately in their own rings. It multiplies sparse mode polynomials and removes any coefficient that is exactly zero at that precision, then joins the two coefficient tables by prefixes in total weight. This counts the modular multiply-accumulate operations actually executed in those two stages; no cost is assigned to a skipped term. It excludes work preparing Cauchy coefficients, validation and handling data structures. Both schedules matched a direct Cauchy evaluator over all allowed group assignments at all 12 points, and old and new residues agreed upon reduction.

| M | Old precision | Tight precision | Executed multiply-accumulates, old | Executed, tight |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 2,337 | 107 | 10,122 | 9,973 |
| 64 | 4,897 | 174 | 72,954 | 59,797–59,820 |
| 128 | 10,369 | 308 | 553,434 | 337,327–337,384 |

The largest fixture used about 39% fewer multiply-accumulates at each of the four points. Its smaller modulus also makes each multiply cheaper, but the replay's one-pass elapsed times are not a reliable end-to-end performance estimate. This is the first direct arithmetic-work measurement in these controls, not observed speedup on the native algorithm or a generic SAT input. The tests still hard-wire a single packet, two source columns per group, and only one extension sample per t. One must not multiply these work differences by the theoretical number of recursion nodes. Next: use an archived realistic interface or diverse automatically packed inputs, compare the source implementation and direct baselines, and retire this as a local optimization if it fails to transfer.
