# Two versus three nonzeros in exact threshold-erasure compression

This follows the distinct-weight preserver rule in [the preceding note](2026-11-25-minimal-threshold-erasure-preserver.md). Given earlier labeled binary columns A and a new nonzero column e, let d_A(e) be the fewest earlier labels to remove so that e is no longer in their span. It equals the minimum number of earlier columns evaluated to 1 by a binary linear functional evaluating e to 1, by separation. For an erasure budget r, the new label must occur in every all-prefix preserver iff d_A(e)≤r. We ask about the number of nonzeros in each input column, not the rank or total number of coordinates.

**Two nonzeros:** Build a multigraph whose vertices are the row indices plus a new root. A column with two 1s is the edge between those rows; a singleton is an edge to the root, and zeros are loops that can be ignored. A binary functional is a coloring of the nonroot vertices, with root color 0. It evaluates each column to 1 exactly when that edge is cut. Thus d_A(e) is a minimum cut between the two endpoint vertices of e, in the earlier graph. A loop is never mandatory. This solves the whole minimum-preserver problem in polynomial time by one flow per nonzero label, for any input erasure budget.

**Three nonzeros:** Start with an arbitrary simple unweighted graph G=(V,E), introduce one extra coordinate s, and put the column u+v+s for each edge uv before the target singleton s. Give all columns mutually distinct weights in this order. Forcing the functional to evaluate s to 1 means the earlier column uv evaluates to 1 precisely when u and v have the same color. Consequently
d_A(s) = |E| − MaxCut(G).
A Max-Cut threshold K is therefore equivalent to the target being mandatory for r=|E|−K. Together with binary elimination to verify an erasure witness, this proves NP-completeness even when the target is a singleton, every earlier column has exactly three nonzeros, and no earlier column is repeated. It does not bound the row degree of s. The result is about *minimum* compression; the layered construction still finds a sparse valid preserver.

## A larger tractable class, by a classical theorem
If a compatible totally unimodular matrix A (including e) is explicitly supplied, keep an independent set of its rows to give full row rank without changing its column matroid. For nonzero e, minimize ∑z_i over a_eᵀy=1 and z_i≥±a_iᵀy for all earlier columns. An optimum exists at a vertex; the polyhedron has no lines by full row rank of [A,e]. At a vertex the active equations must fix y by choosing a_eᵀy=1 and independent earlier zero equations a_iᵀy=0. Indeed, one tight bound per z_i eliminates z_i, and both bounds tight give exactly the zeros; any remaining free direction would contradict vertexhood. By Cramer's rule every column evaluation is 0 or ±1, since its numerator replaces a row of the unimodular basis of equations by another column transposed. The LP objective is then precisely support size. Conversely each erasure witness gives a functional with support among the erased labels, but may have larger absolute values. To compare costs, choose such a functional with support contained in the witness by adding those surviving zero equations to the LP; that restricted LP has a vertex with the same unit-evaluation property, so its cost is at most the witness size. Thus d_A(e) is the LP optimum. Binary and real spans have the same combinatorial rank tests in this representation, because nonzero square minors are ±1. This is an explicit application of classical regular-matroid max-flow/min-cut, not a new theorem about regular matroids.

## Verification and overlap
The replay enumerates every labeled simple graph on one to five vertices (1,099 graphs), computes maximum cut independently, and compares it with the smallest actual deletion set detected by binary elimination (59,809 deletion masks). [Garey–Johnson–Stockmeyer](https://doi.org/10.1016/0304-3975%2876%2990059-1) gives the classical simple Max-Cut hardness. [Seymour](https://www.sciencedirect.com/science/article/pii/0095895677900314) already gives the general max-flow/min-cut perspective; [Dey–Kavitha](https://arxiv.org/html/2605.13800v1) is the closest source for the preserver problem. The specific two-versus-three sparsity boundary is a direct consequence in this labeled threshold setting, not a claim of worldwide novelty. No inference about P vs NP or ETH.

```python
from itertools import combinations

def spanned(A,e):
    basis={}
    for a in A:
        while a:
            p=a.bit_length()
            if p not in basis:
                basis[p]=a
                break
            a^=basis[p]
    while e:
        d=basis.get(e.bit_length())
        if d is None: return False
        e^=d
    return True

total=checks=0
for n in range(1,6):
    edges=list(combinations(range(n),2))
    s=1<<n
    for mask in range(1<<len(edges)):
        G=[p for i,p in enumerate(edges) if (mask>>i)&1]
        A=[(1<<u)|(1<<v)|s for u,v in G]
        guess=len(G)-max(sum(((x>>u)^(x>>v))&1 for u,v in G) for x in range(s))
        found=len(G)
        for q in range(1<<len(G)):
            checks+=1
            if not spanned((a for i,a in enumerate(A) if not (q>>i)&1),s):
                found=min(found,q.bit_count())
        assert found==guess
        total+=1
print(total,checks)
```
