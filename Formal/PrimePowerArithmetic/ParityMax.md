# Three offsets can hide a joint interaction

[ParityMax.lean](ParityMax.lean) gives an exact obstruction to inferring a three-way maximum from pairwise displacement measurements alone. All claims in the Lean file concern integer endpoints and unnormalized totals. With four equiprobable outcomes, the expectation is one quarter of the total.

## A centered counterexample

Use a sign triple with uniform probability on each of four rows. The first law has sign product +1 and the second has sign product −1.

| Positive product | Maximum | Negative product | Maximum |
|---|---:|---|---:|
| (+1, +1, +1) | 1 | (−1, −1, −1) | −1 |
| (+1, −1, −1) | 1 | (−1, +1, +1) | 1 |
| (−1, +1, −1) | 1 | (+1, −1, +1) | 1 |
| (−1, −1, +1) | 1 | (+1, +1, −1) | 1 |
| **Mean maximum** | **1** | **Mean maximum** | **1/2** |

In both laws every coordinate has mean zero and every pair is uniform on the four sign pairs. Consequently every function of any one pair has the same distribution, including each pairwise difference after any fixed offsets. The joint law of several differences at once can distinguish the examples.

## The exact missing term

Choose a low and high value for each coordinate, giving intervals I, J and K. Encode each low endpoint by 0 and each high endpoint by 1. For two probability tables with identical pair marginals, let t be the first table's probability of 111 minus the second table's probability of 111. Then

```text
mean maximum in table 1 − mean maximum in table 2
    = t × length(I ∩ J ∩ K).
```

Every pair marginal fixes a two-cell sum. Along each edge of the cube, the cell differences must thus sum to zero. Starting from the 111 corner, the eight differences alternate between t and −t. For the maximum observable the alternating sum over the cube is precisely the overlap length. One way to see the latter identity is to integrate the indicator that a maximum exceeds a threshold. The alternating sum cancels unless that threshold lies between the low and high endpoint in every coordinate. On the common interval it is one.

The Lean theorems `classification` and `weighted_max` prove this statement for integer changes of mass and integer endpoints using elementary inequalities. Clearing denominators covers rational inputs. The real version follows by the same alternating-sum argument. For the two parity laws, t = 1/4. With shifts a, b, c and common radius r ≥ 0, the difference of expectations is

```text
max(0, 2r − (max(a,b,c) − min(a,b,c))) / 4.
```

## Even Gaussian pair laws leave room

Here is an analytic corollary outside the Lean file. Take three independent standard normals and retain their absolute values. Independently sample either parity sign triple and multiply the magnitudes by its signs. Every pair now consists of two independent standard normals under either law. Each individual difference therefore has the same centered Gaussian law with variance 2.

Conditioning on the three magnitudes x, y, z gives interval endpoints ±x, ±y and ±z. The conditional expectation gap is min(x,y,z)/2 by the overlap identity. It is integrable and positive almost surely. Thus the two triple maxima have different expectations despite identical Gaussian pair laws. Neither triple is jointly Gaussian since its sign product is fixed.

This argument identifies a limitation of pair information. It does not show that either coupling satisfies any additional compatibility or filtration axioms of an arithmetic model. A common geodesic or a specified jointly Gaussian coupling would impose further structure.

## Reproduction

Run `lean -DwarningAsError=true ParityMax.lean` with Lean 4.32.1 and its standard library. The file prints ten axiom reports including `counterexample`, `same_differences`, `shifted_gap` and `weighted_max`. No external proofs are imported.
