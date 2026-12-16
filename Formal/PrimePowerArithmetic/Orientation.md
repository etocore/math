# Can the trajectory select a direction?

**Yes, relative to signed height.** The Pass D encoder supplies a winding around a vessel and a second winding in the radius-height plane. Their relative sense survives shuffling all samples. It can select one of two ring neighbors without a timestamp, sector number or marked 1. The bare ring has no such preference. This is a spatial orientation, not an arrow of time.

This is a detector we built from [Aquarius's world coordinates](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/engine/runtime/kernels/ts/geometry_runtime.mjs#L146-L195). The upstream encoder does not route a particle to the selected neighbor. We use a fixed word in one vessel and shell at a time, known vessel centers in their common plane, the ring center at the origin, the encoder's scales, and the signed height channel. A marked zero is needed later to index the ring. With the 0 and 1 marks of the [earlier theorem](TrajectoryRing.md), even an undirected cycle already has a preferred traversal. Here we remove the second mark.

## Two projections from one position

Subtract the vessel center and divide horizontal coordinates by 1.6, giving $X,Y$. Put $w=z/0.96$ and $u=X^2+Y^2$. Use unit vectors along

$$P=(X,Y),\qquad B=(1/2-u,\sqrt u\,w).$$

[A3](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/Circulation.lean#L148-L157) makes the second vector before normalization $a(\cos\theta,\sin\theta)$. The [phase law](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/Circulation.lean#L196-L205) has $\dot\theta=2\sqrt u$. In the Pass D frame the first vector is a fixed proper rotation of $(\sin\lambda,\cos\lambda)$ after normalization. The [runtime](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/engine/runtime/kernels/ts/geometry_runtime.mjs#L254-L258) increases $\lambda$ with the step. Therefore on a short forward arc the two determinants have opposite signs.

For a pair of points $i,j$ use

$$S=\det(P_i,P_j)\det(B_i,B_j).$$

Choose the neighboring center $d$ of the current center $c$ for which $S\det(c,d)>0$. The two nearest centers have opposite nonzero determinants. All centers are relative to the ring center. The signed quantity $S$ compares horizontal winding to increasing poloidal phase.

* Exchanging samples negates both factors and preserves the vote.
* Reflecting the horizontal frame negates both the first factor and the ring determinant. The same physical ID wins. No absolute clockwise convention is required.
* Inverting signed height alone negates only the second factor. It swaps the winning ID.
* Zero area in either projection yields no decision. Long arcs can alias. The filter below matters.

## Finding short arcs in shuffled data

The [five shells](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/engine/runtime/fixtures/geometry/tables_manifest.json) have $n=16,15,14,13,12$ poloidal turns over 900 samples, with six azimuthal turns. The physical model time step is 0.08. Search **all unordered pairs** from a single fixed trajectory. Keep horizontal unit chord length strictly between 0.02 and 0.06, and second unit chord below 0.20.

For the ideal law the first test picks tick differences $\pm1\bmod 150$ since one azimuthal step has chord $2\sin(\pi/150)$ and two already exceed 0.06. A difference $150k\pm1$ has uniform poloidal phase difference $nk/6\pm n/900$ turns. If $6\mid nk$, the pair is one step apart modulo the joint period $900/\gcd(n,6)$. Its poloidal angle changes by at most $2\sqrt{0.955}\cdot0.08<0.20$.

Otherwise the shorter uniform phase separation is at least $1/6-16/900$ turns. Both angular paths have length at least $2\sqrt{0.045}(72/16)(1/6-16/900)>0.28$ radians, using $a<0.455$. Thus the unit chord exceeds 0.20. This proves separation for the ideal sampled model. The finite-precision test checks selected pairs against withheld ticks and checks the full count. The thresholds depend on this schedule.

## Where recovery fails

[A9](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/FourierRing.lean#L58-L70) conjugates rotation to its inverse under reflection. The [A17 ring weights](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/OddRing.lean#L174-L180) give equal weights to opposite steps. With just the origin marked, reflection preserves that observable and swaps the two candidate neighbors. A selector respecting relabeling would have to fix its chosen neighbor, which is impossible. Similarly, the [A23 mirror sum](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/CooperativeMesh.lean#L512-L522) is even. This argument applies to observations invariant under the reflection.

There is also an exact counterexample with unsigned height. Start an ideal orbit at $\theta=0$ and radial azimuth. Reflection in the radial axis sends the azimuth to its negative. Replacing $t$ by $-t$ produces this reflection, keeps the radius and negates height, since the poloidal speed is even in $\theta$. The complete unordered cloud with $|z|$ is unchanged. It cannot guarantee a choice on every input. A numerical artifact in a rounded table would not establish a geometric preference.

## What arithmetic remains

Starting at zero, label the chosen neighbor 1 and follow the cycle. In the upstream Pass D index order the chosen step is **−1**. Relative to those indices the transported sum is $-((-x)+(-y))=x+y$, while the product is $-((-x)(-y))=-xy$. Following the opposite neighbor reproduces the original product convention. If only the undirected cycle and origin are available, addition is already unambiguous, and the two possible products differ for $M>2$.

For independent undirected rings of sizes 3, 5 and 7, origin fixed, there are eight possible local sign choices. CRT combines them into the eight multipliers $s$ with $s^2=1\bmod105$. Addition is unchanged and each product becomes $sxy$. A shared undirected diagonal step restricts $s$ to $\pm1$. A directed choice then selects one. The 105 statement is a mathematical extension. Pass D here uses twelve vessels, with no assumed physical link to those three channels.

## Reproduce

* [Orientation.lean](Orientation.lean) checks the determinant symmetries for integer vectors, the opposite-neighbor criterion, the abstract reflection obstruction and the two arithmetic identities. [check_orientation.py](check_orientation.py) checks all 4,500 offsets, signed and unsigned symmetry controls, six ring sizes and the eight CRT choices. Both run under the project verifier. The trigonometric argument above is a written proof.
* For the separate upstream replay, check out [aquariuslab/computer at 51f27bf](https://github.com/aquariuslab/computer/tree/51f27bfc7b54120299b654bf82c97b37ea8039d6). From this directory run **node replay_pass_d.mjs /path/to/computer** with Node 20 or later. The [harness](replay_pass_d.mjs) checks four Git blob hashes and the angle-table SHA-256, then calls the original FP32 encoder. It uses one fixed word, 0x924d, zero offsets and ticks 1 through 900. Ticks are shuffled and withheld from the detector. This replay requires the external checkout and runs separately from CI.
* [Recorded result](pass_d_orientation.json) covers 60 clouds, 54,000 base positions, 151,200 qualifying unordered sample pairs including repeat visits, and all four combinations of horizontal reflection and height reversal. All votes agreed within each case. The smallest absolute normalized score in the base data was about 0.00143. The recovered cycles passed all 144 ordered arithmetic pairs per shell, 720 in total, under the sign convention above. This tests the software coordinates for one input, with no optical noise or hardware claim.
