# Choosing a ring neighbor from unsigned distances

**One simultaneous snapshot suffices for the tested Aquarius Pass D packing.** Measure each of the 13 particles against the occupied vessel center and its two neighbors. The centers have known mutual distances. Particle identities, signed height, timestamps, velocity, global axes and a marked 1 are unnecessary. The asymmetry comes from the fixed pattern of phase offsets in the encoder. A reflection-symmetric system has no such guarantee.

This extends the [single-trajectory result](Orientation.md) by changing the observations. The readout compares several particles in a common frame. It is a proposed calculation on simulated ranges. We did not observe a physical interaction, build a sensor or assume that the existing device computes the statistic.

## Why the unsigned measurements work

Let $C$ be the occupied center and name its two neighbors $A,B$ in **either** order. The centers are in the plane of the regular ring. For particle $P$ form

$$d_A=|P-C|^2+|A-C|^2-|P-A|^2=2(P-C)\cdot(A-C)$$

and likewise $d_B$. The perpendicular coordinate cancels. With $a=A-C$ and $b=B-C$ the local projections are

$$x=-\frac{d_A+d_B}{2|a+b|},\qquad y=\frac{d_A-d_B}{2|a-b|}.$$

Both denominators follow from the three center distances by the parallelogram identity. The sum and difference axes are orthogonal since $|a|=|b|$. The first points radially outward after negation. The second points toward the candidate named first. Swapping candidates conjugates $z=(x+iy)/\sqrt{x^2+y^2}$. Every projected radius must be nonzero. The FP32 centers approximate the ideal regular ring.

## Removing the payload

[Pass D](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/engine/runtime/kernels/ts/geometry_runtime.mjs#L166-L195) encodes the horizontal displacement using sine then cosine. In a frame whose second axis points toward the increasing vessel index, its ideal normalized ray is

$$z_j=\gamma\exp(-2\pi i(\sigma_j+k_j/256)).$$

The common unit factor $\gamma$ includes the swirl, a phase origin and the sine/cosine convention. Each $\sigma_j$ is the built-in azimuth offset. The integer $k_j$ is the upper byte of the word. The [packed update](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/engine/runtime/kernels/ts/geometry_runtime.mjs#L254-L278) uses 13 slots, the last with $k_j=0$. The low byte changes the radius, which normalization removes.

Square each ray eight times to get $w_j=z_j^{256}$. Every payload factor is now one. Use the imaginary part of a bispectrum, with means over the available particles,

$$U=\mathrm{mean}(w_j),\qquad V=\mathrm{mean}(w_j^2),\qquad S=\operatorname{Im}(U^2\overline V).$$

A common rotation multiplies $U,V$ by $r,r^2$ with $|r|=1$, so it cancels. Permuting the rays leaves each mean unchanged. Swapping the neighbor columns negates $S$. Thus **choose A if positive, B if negative**, abstaining for $|S|\le 0.001$ in this experiment. This sign convention matches the [earlier winding choice](Orientation.md), decreasing the upstream index. The opposite convention matches increasing indices. The same physical neighbor wins after reordering the columns or reflecting the whole assembly. Reflecting just the phase pattern exchanges the winners.

With zero marked, follow this choice around the ring to define 1 and then all labels. This supplies the unit needed for [multiplication](TrajectoryRing.md). It does not distinguish an absolute sense of clockwise or a direction of time. Independent rings need compatible patterns or a coupling to share the convention. Only the 12-vessel setup was replayed.

## Exact controls and limits

The [manifest](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/engine/runtime/fixtures/geometry/tables_manifest.json#L102-L110) pins the phase table. For the first 13 offsets, $256\sigma_j\bmod1$ lies on a grid of denominator 131072. The replay verifies the numerators against the binary fixture. The [rational check](check_distance_frame.py) independently encloses the statistic from those numerators. In increasing-index order it lies between −0.0302642 and −0.0302640. The sign therefore holds for every payload in the ideal model.

The check uses the Machin identity for $\pi$, alternating series bounds and degree-24 Taylor polynomials on the reduced interval. After rounding, each complex ray is within twice the component error $e$. Expanding the fourth-degree statistic bounds the total error by $(1+2e)^4-1$. Integer moment arithmetic handles all remaining comparisons.

* Every deletion of one or two slots keeps the same sign. The ideal minimum magnitudes exceed 0.016 and 0.003 respectively. Deleting zero-based slots 3, 8 and 11 reverses it. This is a limit of this readout, not an impossibility for others.
* For the full set, an angular error bounded by $\epsilon$ radians on each original ray changes $U$ by at most $256\epsilon$ and $V$ by at most $512\epsilon$. Since both means have magnitude at most one, $|\Delta S|\le1024\epsilon$. **28 microradians per ray** is sufficient to stay beyond the threshold in the ideal model. It is a conservative sufficient condition, separate from a physical range-error budget.
* With common offsets all powered rays coincide and the statistic vanishes. Any pattern identical to its mirror up to a common rotation and permutation also gives zero. In particular, two equal-length rays always fail this test. A zero score alone does not prove mirror symmetry.
* The [Lean file](DistanceFrame.lean) checks seven integer polynomial and sign identities. The general rotation identity is homogeneous, including the norm factor. The geometry, trigonometry and perturbation arguments above are written proofs. The rational bounds run in Python.

## Reproduce the encoder experiment

Use Node 20 or later and a trusted [upstream checkout at 51f27bf](https://github.com/aquariuslab/computer/tree/51f27bfc7b54120299b654bf82c97b37ea8039d6). Run **node replay_distances.mjs /path/to/computer** from this directory. The [shared loader](pass_d_source.mjs) and [replay](replay_distances.mjs) verify the upstream files. This external replay runs separately from the project CI, which includes the Lean and rational checks.

We ran the upstream packed update for 900 steps on each of 5 shells and 12 vessels, distributing 32 initial rows cyclically across the 60 runs. Common offsets were zero. Before each update we encoded the same words and computed squared distances. The detector received shuffled rows and randomized neighbor order. The oracle alone compared its decision with the expected index. Mirrored and zero-offset controls re-encoded the same payload at each tick.

| Readout | Result on 54,000 frames |
|---|---|
| Original rays without powering | 39,468 agreed with the winding choice and 14,532 disagreed |
| Powered rays | 54,000 agreed, minimum magnitude 0.0302456 or higher |
| Mirrored offsets | 54,000 reversed |
| Zero offsets | 54,000 abstained |
| Any one or two missing | All 4,914,000 deletion tests agreed, smallest magnitude above 0.00304 |

[Recorded results](distance_results.json) report scores relative to the decreasing-index neighbor. Reversing rows and exchanging columns changed the sign with residual below $10^{-10}$. These are repeated deterministic software checks, not independent physical trials.
