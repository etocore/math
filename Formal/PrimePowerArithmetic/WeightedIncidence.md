# Can weighted incidences recover the joint rank?

**No uniform recovery from the eight transferred ranks.** Two admissible inputs at the intermediate prime-avoidance step have identical observations and give joint ranks $m$ and $m^2$. The obstruction already occurs for primitive rows. Even a perfect implementation of the weighted comparison cannot separate these inputs. There is also a precise algebraic failure for any direct comparison that admits both rows.

The scope matters. We use the reflection family and hypotheses of [TransferSymmetry, sections 1–2](TransferSymmetry.md#2-a-family-with-one-set-of-eight-ranks). The result does not decide the specialized rational $abc$ case, which has extra equations. It does not challenge Zhang's finite-field algorithm.

## What is observed

Allow all eight **ordered** residue ranks, their public parameters, and even the ranks of arbitrary finite meet/join expressions in those eight outputs with the fixed endpoints and second-slot tests. A decoder can pick its weights from any of these data. It cannot ask which grid row gave a particular contribution to the join. The hidden stage coordinates are not public. We keep the indices of the two queried columns fixed.

The target is defined on the original ordered triples. Center $(a,b,c)$ at $a$ to get $v=(b-a,c-a)$. Over $R=\mathbb Z/m$, $m=p^n$, write

$$
 r(v)=|\{vz:z\in R^2\}|,\qquad
 J(v,w)=|\{(vz,wz):z\in R^2\}|.
$$

The **same** input $z$ goes to both maps. This number is the rank across the input versus the two outputs of $\sum_z e_z\otimes e_{vz}\otimes e_{wz}$. The nonempty output fibers have disjoint supports. This is a different tensor from the [four-party midpoint tensor](MidpointTensor.md).

In fact $J(v,w)=r(v)=r(w)$ precisely when $w=u v$ for a unit $u$. In the equal-size case both projections of the joint image are bijections. The joint image is therefore the graph of an isomorphism between two subgroups of the cyclic group of order $m$ with equal size. They are the same subgroup. If its order is $p^k>1$, every automorphism is multiplication by a number prime to $p$, also a unit modulo $m$. Use $u=1$ in the trivial case. The converse follows by taking the graph.

## A collision without an external reference row

Use the two constant grid rows 0 and 2 and the stage row from the existing example. In column $i$ the triple is $(0,x_i,2)$ where $x_i\in\{1,B-1\}$. Thus $v_i=(x_i,2)$. We compare **two stage columns** in the same input. Both individual image sizes are $m$ because 2 is a unit.

| Stage entries in columns 1 and 2 | Eight ranks | Determinant | Joint rank |
|---|---|---|---|
| $1,1$ | same | $0$ | $m$ |
| $1,B-1$ | same | $2(2-B)$ | $m^2$ |

Indeed $B\ge6$ and $p>2B$, so the second determinant is a unit. The first image is the diagonal and the second is the whole square. The reflection in column 2 transports every stage copy, reindexes the full grid bijectively and preserves the equation and place data. This uses the simultaneous action in [the earlier argument](TransferSymmetry.md). The constant grid rows used to **define** the target are not individually marked by the transfer. Fixing their identities inside the join would change the observation.

In particular any function of the transcript returns the same answer on both inputs. Random coins independent of the input give the same output law, so worst-case success on this pair is at most $1/2$. For $D$ independent columns the entire joint-rank array records exactly the partition into the two root classes. Its first row already determines all bits relative to the first one. Global complementation is the only ambiguity. There are $2^{D-1}$ arrays over one transcript, or $2^{32419}$ in the intermediate family. A binary supplement needs at least $D-1$ bits in the worst case. This counts bits, not exact real-valued queries.

## What happens to the weighted comparison

In [Zhang v1.2, section 5](https://github.com/kzoacn/math/blob/cf77218a1476080a28a408160bd41e06e1025e93/preprints/A-deterministic-polynomial-time-algorithm-for-discrete-logarithms-in-binary-fields-December-14-2026/build/secants.tex), the weight is $1+q$ on special tangent pairs and 1 elsewhere. The incidence matrices and the special pairs are part of that construction. Here is the part of the argument one can test independently of the curve.

Work modulo $m^2$ with a symmetric weight matrix $W$. Suppose the same two matrices $M_1,M_2$ and vector $\Psi$ admit witnesses $h,h'$ for $d=(d_1,d_2)$ and $d'=(d'_1,d'_2)$, meaning

$$
 M_i h\equiv d_i\Psi,\qquad M_i h'\equiv d'_i\Psi\pmod m .
$$

Assume the lifted identities $M_i^T W\Psi=0$ and $M_1^T W M_2=M_2^T W M_1$ modulo $m^2$. Set $N=\Psi^T W\Psi$. Pair the first residual for $h$ with the second for $h'$. Their product vanishes modulo $m^2$. Mixed terms vanish by orthogonality. Swap the two matrix indices. With $C=h^T M_1^T W M_2 h'$ the two equations are

$$
 C+d_1d'_2 N=0,\qquad C+d_2d'_1 N=0\pmod {m^2}.
$$

Consequently $\det(d,d')N=0$. For $d=(1,2)$ and $d'=(B-1,2)$ the determinant is a unit even modulo $m^2$, so **$N=0$ modulo $m^2$**. Zhang's cancellation needs $N=m$ times a unit. This proves an incompatibility for every such direct encoding, including nondiagonal symmetric weights. A change of auxiliary variables cannot repair it while both projected rows remain feasible. A different encoding need not satisfy these hypotheses, but still faces the transcript collision above.

For a separate way to see the symmetry, grant access to a richer incidence table up to grid reindexing. If the input move acts by a permutation $P$ of incidence rows and the weight moves by $W'=PWP^T$, then $(PM_i)^T W'(PM_j)=M_i^T W M_j$. The same holds for an equivariantly chosen special subset. Choosing a distinguished grid row that does not move with the other data would supply extra information.

## Reproduction and controls

Run `python3 -B check_weighted_incidence.py` in this directory. The [script](check_weighted_incidence.py) uses Python 3.10+ and the standard library. The small boxes test the symmetry. They do not instantiate the large source parameters.

1. **Grid.** On three free coordinates the incidence columns are $[g_j=x_j]$. For $(B,p)=(6,13),(7,17)$ the full row histograms in all 64 reflection orbits give a single transcript for eight assignments, but four different arrays by direct enumeration modulo $p^2$. Orbit indicators span all invariant diagonal weights. Marking the all-ones row instead gives eight different signatures. This control deliberately violates the restriction.
2. **Lifted matrices.** Use $\Psi=(1,1,1)^T$, $U=(1,1+m,1+2m)^T$, $M_1=[U,(B-1)U]$ and $M_2=[2U,2U]$. The two coordinate vectors witness both choices. Eliminate the first diagonal weight by $U^T W\Psi=0$ and enumerate the other two modulo $m^2$. Test the cross-Gram symmetry and $\gcd(N,m^2)=m$. Restricting to the first column alone makes the cross-Gram scalar and permits useful weights, for instance $\operatorname{diag}(2+m,-3,1)$. This control removes a candidate by hand. It is not a decoder.

| $B,m$ | Orthogonal weights | Also symmetric cross-Gram | Usable with both | Usable with one |
|---|---:|---:|---:|---:|
| 6, 13 | 28,561 | 2,197 | 0 | 26,364 |
| 7, 17 | 83,521 | 4,913 | 0 | 78,608 |

3. **Common scale.** Across all 1,970,642 ordered pairs of rows modulo 25, 27 and 32, compare joint image sizes via kernel intersections with explicit unit orbits. An ordinary vanishing minor with equal content gives 3,630 false positives. For equal $g=\gcd(v_1,v_2,m)=\gcd(w_1,w_2,m)$ the exact condition is $mg\mid\det(v,w)$ on integer lifts. Changing a lift changes the determinant by a multiple of $mg$. Divide both rows by $g$ and test the ordinary minor modulo $m/g$ using a unit coordinate of the reduced primitive row. Proportionality then has a unit multiplier, which lifts to a unit modulo $m$. Both rows vanish if $g=m$. This precision issue is separate from the primitive collision above.

[TransferSymmetry.lean](TransferSymmetry.lean) checks the decoder obstruction given atom transport and distinct targets, the scalar norm cancellation given the two lifted equations and a Bézout witness, and surjectivity for the unit determinant. The geometric transport, image counts and derivation of the lifted equations are written arguments. The tests do not replay Zhang's Lean development.
