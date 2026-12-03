# Finite-precision cut data alone do not compose

**Status:** Exact counterexample to a proposed local bookkeeping rule, not a new Smith-form theorem or a tensor-network lower bound.

Tensor-price work motivates looking for quantities that compose. In a two-terminal block over the 2-adic integers, the list of Smith exponents records exactly how many modes survive every precision. Does knowing the list for each piece, and for each pair of neighboring pieces, make that information sufficient for a longer contraction? No, already for three square matrices.

Set D = diag(1,8), B0 = [[0,2],[2,1]], and B1 = [[8,2],[2,1]]. Compare chains D-B0-D and D-B1-D. For a full-rank 2-by-2 integral matrix the first Smith exponent is the minimum valuation of its entries, and the sum of both exponents is the valuation of its determinant. With zero entry valuation treated as infinity, the profiles are:

| Block | Chain 0 | Chain 1 |
| --- | --- | --- |
| D | (0,3) | (0,3) |
| B | (0,2) | (0,2) |
| D B | (1,4) | (1,4) |
| B D | (1,4) | (1,4) |
| D B D | (4,4) | (3,5) |

Both triple determinants have valuation 8; the minimum entry valuations differ. Modulo 16 the two chains have, respectively, zero and one nonzero Smith mode. Modulo 32 they have two and one. Thus the survivor counts even reverse order across precision. Every single-block and adjacent-pair full profile is identical. This disproves exact composition by those inputs alone, including schemes that simply provide all local truncation ranks instead of exponents.

## Missing datum

For two full-rank 2-by-2 matrices with Smith forms diag(p^a,p^b) and diag(p^c,p^d), a<=b and c<=d, let U be the integral unimodular change of basis at the interface. The first exponent of their product is

    a+c+min(v_p(U00), b-a, d-c).

If U00 is a unit it realizes the minimum directly. Otherwise invertibility makes U01 and U10 units, and their entries realize the two gap terms; the remaining corner cannot beat either. The determinant then gives the second exponent. This describes precisely which overlap the profile forgets in two dimensions; two separate seam checks need not record how their leading directions line up *through* a middle block.

This is a guard against a false transfer, not a derivation of a new price. Product invariant factors and relative matrix-pair data are established subjects: see [Appleby and Whitehead, matrix pairs over DVRs and Littlewood–Richardson fillings](https://arxiv.org/abs/0710.0652). The example identifies an exact null control for transferring tensor-price ideas to the finite-precision composition question. A next claim would need an efficiently maintainable interface object that survives repeated composition, not just a new name for Smith valuations, and a proof it beats storing the actual matrices on an important class.
