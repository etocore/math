# Minimal, uniformly stable inversion of a chain of electrical loops

November 25, 2026. A known sequence of cycles is joined successively at single distinct articulation vertices, with no other overlaps or core edges. Each distinct core vertex has its own measured pendant leaf. Let N be the number of core vertices, M the number of cycle edges, and assume each cycle has at least five edges. There is a globally exact fixed design of N+M pair resistance readings, dimension-optimal. For fixed positive weight bounds [m,M_0] and balanced, sufficiently long arc segments between entry/exit articulations, its max-norm noise constant is independent of both cycle lengths and the number of cycles. The stable version assumes the layout; it is not a theorem for arbitrary cactus graphs.

## Sharing the known interface removes one measurement

Distances between leaves of any one cycle ignore dangling other blocks: their attachment at one vertex and zero injection at their other leaves give constant potential throughout them. Apply the balanced two-anchor chart of the preceding note to the root cycle, including the articulation toward its child. On each later cycle use entry articulation 0 and exit articulation k as anchors (on the last choose any suitable exit). Name the same interior probes i<l on A, j on B. Read the same fan and three extras, but **omit the anchor pair d_0k**: the entry pendant p_0 is known from the parent.

Use X_s=d_0s−d_ks and Q_s=d_sj−d_ks for s=i,l. The earlier cross identity (with the now missing d_0k) gives
```
y=(Q_l−Q_i)/(X_l−X_i),
α=−[2p_0−X_i+Q_i−d_0j]/[2(1−y)],
c=[α−(X_i−X_j)/2]/(1−y),
d_0k=2p_0−X_i+2α.
```
Indeed the anchor sum and difference eliminate p_k to give the final line, and substitution into the cross identity gives αy=α+[2p_0−X_i+Q_i−d_0j]/2. The inverse then uses the same prefix and within-arc identities; all denominators are nonzero at positive exact data. A block needs arc A to have at least three edges and B at least two to use these probes. When exact recovery alone is wanted, orientation can always arrange that at every block of size at least five with nonadjacent anchors; for adjacent required articulations, use the separately chosen balanced exit of the earlier chart for an exact solve, then pass the recovered pendant at the actual exit. Thus adjacent articulations cause no restriction on the exact count, only on this uniform stability proof.

For t cycles, read 2s for the first size-s cycle and 2s−1 for each later size-s cycle. No pairs are repeated between blocks. As M=Σs and N=M−(t−1), that is N+M readings. The positive parameters form an open set of this dimension, so fewer fixed continuous scalar measurements cannot identify them all.

## Why interface error need not accumulate

Choose labels so both arcs of each non-root cycle have edge counts at least a fixed fraction γ of its size, arc A has at least three edges, and arc B has b≥ceil(8M_0/m) edges. Take i,l about a third and two thirds along A. In B take j at edge-count offset floor(m b/(4M_0)); it exists and gives m²/(8M_0²)≤y≤1/4 by the weight bounds. All the preceding chart's stable-ratio estimates then apply uniformly in size to exact data and to perturbed raw readings. In particular the reconstructed y uses no entry pendant and has error O(η/s). For η small enough it is ≤1/3.

With the measured numbers held fixed, perturb the supplied p_0 by ξ. The α and c formulas change by −ξ/(1−y) and −ξ/(1−y)², respectively, so the reconstructed exit pendant from p_k=p_0−X_i+2α−c changes by exactly
```
ξ_out = [y/(1−y)]² ξ.
```
This is an affine transfer also for perturbed measurement data (use its measured y), with gain at most 1/4. With exact input pendant the local raw-noise error is at most Cη, since the denominators in the selected chart stay bounded on the same rescaled compact set. Every other estimate has local error at most C'(η+|ξ|), by the same bounded prefix increments and ratios. Thus along the chain the exit errors satisfy e_next≤e/4+Cη and stay O(η) regardless of depth. With midpoint B sampling y can approach or exceed 1/2, giving no such contraction. Shared articulation is a measurement-saving interface only if it is also stably calibrated.

Checked 164 unequal rational block inverses and exact affine gains; 572 noisy linked blocks (chains up to 100, with replay rounding at 10^−12). The proof gives size- and depth-uniform error under the stated geometry, not an empirical limit. [Forcey–Scalzo](https://arxiv.org/abs/2007.13574) gives the resistance/split relation for 1-nested networks from complete data. The result here uses a known, narrower block geometry and removes redundant measurements while controlling incoming errors; no priority claim.
