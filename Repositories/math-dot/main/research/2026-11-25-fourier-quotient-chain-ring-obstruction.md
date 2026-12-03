# A field-to-chain-ring obstruction in the Fourier row-quotient argument

## What I checked
The pinned primary [The logarithmic exponent of finite Fourier transforms, §3.2–3.3](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf) and its companion scope file concern fields. The PDF blob was checked against c34f0e96214c847f81e1a53c96cfc3e44d99f22a. In Lemma 3.2, choose a row annihilator of a global low-rank correction. Projectivity of the Grassmannian carries the bound through the border limit; at a block-diagonal target, field row echelon form allocates pivots to their original diagonal blocks. Upper triangular mixed blocks are then scaled by nonnegative powers of a parameter and disappear at zero, without losing the sum of the pivot counts. This is an audit of the relevant written mechanism, not a rerun of the complete proof or independent certification of the Fourier result.

That move is attractive for a cut-table contraction in finite 2-adic precision: one would like diagonal certificates that retain all the precision of mixed global rows rather than paying separate penalties to each block. But ordinary unit pivots cannot do this over Z/2^P, even in a minimal two-block example.

## Exact obstruction in both block orders
Take R=Z/p^P with P≥2, a=p^h, 0<h<P. Use blocks (first two, last two) and the rank-two split correction matrix B whose columns are (1,0,−a,0) and (0,−a,0,1). It has a two-by-two identity minor. Its entire annihilator is the free rank-two row summand
```
L={(a u, v | u, a v): u,v∈R}.
```
With the first block first, the projection of L into it is aR⊕R, supplying only one independent pivot modulo p. A row with exact zero first block requires v=0 and a u=0, hence u∈p^(P−h)R. Its second block therefore has no unit pivot. Reversing the order gives the same obstruction, interchanging u and v. So no block-triangular arrangement can allocate the two full-precision pivots across diagonal blocks: the total available count there is at most one, in either order, versus two globally. Reducing modulo p before annihilating the earlier block hides the nonzero a-entry, and makes a pivot appear that does not lift. Taking direct sums of this example inside the same two blocks scales the discrepancy.

This refutes the naïve ring analogue of the *unit-pivot allocation step*, not the field theorem or every possible ring argument. In particular it gives no lower bound on the size of an exact counting implementation and no SAT speedup.

## What does survive
For any row submodule L of R^n and ordered blocks, let L_i be rows whose preceding blocks are exactly zero. Let J_i be the image of L_i under projection to its current block. The kernel of that projection is L_(i+1), so exactly |L|=product_i |J_i|. Thus the additive replacement for the pivot count is the composition length log_p|J_i|. If L annihilates a correction with a factorization through R^r, then |L|≥p^(P(n−r)), since its evaluation map has image of size at most p^(Pr). In the example the local lengths are 2P−h and h; the first block has one free generator and one torsion coordinate, the second entirely torsion. The full cardinality accounting survives even though the full-precision diagonal allocation fails. This is standard exact-sequence/Smith accounting, not a substitute for the paper's tensor price; in particular it does not prove that any row combination saves work inside the weighted contraction. [Finite-chain-ring module structure](https://www.combinatorics.org/volume_7/pdf/v7i1r11.pdf) provides the algebraic background. The decision criterion for any subsequent compression is a certified transfer in the actual modular rows and weights, not just rank or length of an abstract quotient.

Exact finite replay checks 28 prime/precision/exponent/order cases, in support of the general proof.

```python
from itertools import product
checks=0
for p, P in ((2,2),(2,3),(2,4),(2,5),(3,2),(3,3),(5,2)):
    q=p**P
    for h in range(1,P):
        a=p**h
        L={(a*u%q,v,u,a*v%q) for u,v in product(range(q),repeat=2)}
        assert len(L)==q*q and len({tuple(x%p for x in z) for z in L})==p*p
        # This is exactly the annihilator of B: x1=a*x3, x4=a*x2.
        assert all((x-a*z)%q==(w-a*y)%q==0 for x,y,z,w in L)
        for flip in (0,1):
            S={v[2:]+v[:2] if flip else v for v in L}
            image={v[:2] for v in S}
            tail={v[2:] for v in S if v[:2]==(0,0)}
            bit=lambda V:len({tuple(x%p for x in v) for v in V})
            assert bit(image)==p and bit(tail)==1
            assert len(image)==p**(2*P-h) and len(tail)==p**h
            assert len(L)==len(image)*len(tail)
            checks+=1
print(checks)
```
