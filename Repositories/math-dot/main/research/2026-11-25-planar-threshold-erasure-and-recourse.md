# Planar three-sparse erasure queries and explicit update recourse

## Geometry can restore tractability for the pinned-coordinate query

Consider the distance d_A(s) of the singleton target s from erasure of its earlier binary measurements, as in the [three-sparse note](2026-11-25-three-sparse-erasure-boundary.md). Suppose all ternary columns involve s. A separating functional is pinned to value 1 at s, so evaluating its other coordinates x reduces each earlier column to a constant, an affine unary bit, or an affine pair x_u+x_v+b over GF(2). If there are unaries, assign an auxiliary root bit and represent them as signed edges from that root. All costs depend only on differences after this representation, so pinning the auxiliary root to zero imposes no restriction on the possible costs. In particular, if the pair interaction graph is plane and all unary sites lie on one face, add the root and its spokes inside that face. Retain earlier labels as separate parallel edges where needed, and count constantly violated columns as an additive offset.

On the augmented plane multigraph let Z consist of the edges with b=1. For assignment x the violated set is Z symmetric-difference δ(x). Dualizing, primal cuts are exactly dual even-degree edge sets (edge labels retained), including dual loops for bridges. Consequently the possible violated sets in the dual are exactly the T-joins for T the odd-degree vertices of Z*; a minimum T-join gives the exact distance, not an approximation. The planar cut–cycle statement follows from even crossing parity on each face, with the converse by summing faces to get parity zero on every primal cycle and integrating spins along a spanning forest. This gives a polynomial exact algorithm for this singleton query. It is not a full-preserver algorithm for arbitrary ternary inputs: arbitrary targets need not pin the common coordinate, and arbitrary fields need not admit a planar root insertion. The signed planar Ising step is classical [Barahona (1982)](https://electronicsandbooks.com/edt/manual/Magazine/J/Journal%20of%20Physics%20A%20Mathematical%20and%20Theoretical/1982%20Volume%2015/0305-4470_15_10_028.pdf) and [Barahona et al. (1988)](https://www.zib.de/userpage/groetschel/pubnew/paper/barahonagroetscheljuengeretal1988.pdf); the contribution here is the encoding/scope in the threshold-erasure model, not novelty for Ising.

## Exact structural response to insertion

In any finite matroid define distance to loss of span using the same ambient matroid before and after insertion. For a nonloop target f of later weight, d(f)=min_{C contains f}|A∩C| over all ambient cocircuits C. Inserting one earlier label e adds one to precisely the objective terms indexed by C that contain e. So d increases by one if and only if *every* minimizing cocircuit contains e; otherwise it does not change. In a budget-r minimum threshold preserver, the only possible loss of an existing mandatory later label occurs when d=r and every minimizing cocircuit contains e. This is a description of the exact optimum, not a bound on update complexity.

## One deletion can force linearly many new retained edges

Even for one-failure robustness, unique edge weights, and simple planar graphs of maximum degree four, an explicitly maintained minimum preserver can incur linear recourse. Use n+1 disjoint triangles B_i with distinct vertices a_i,b_i,c_i, with their edges first in the order. Add chord a_0 a_n, then all path edges a_i a_{i+1}, then all backups b_i b_{i+1}. Draw the a and b paths as a ladder, attach each c to its rung, and draw the chord below the ladder. Without the chord, keep relative order.

With the chord, every triangle edge, chord and a-path edge is mandatory (at each step in its block, there is at most one existing edge-disjoint path between the endpoints; for the last a-path edge this follows since preceding a-links plus the chord form a tree after contracting triangles). Before backups, the triangles are internally 2-edge-connected and their contracted cycle is also 2-edge-connected, so no backup is mandatory. After the chord is removed from the underlying input, each backup crosses a cut between consecutive blocks whose only earlier edge is its corresponding a-path edge. Earlier backups connect other consecutive blocks and do not cross this cut. Therefore all n backups become mandatory after deleting just one input edge. If the pre-update certificate may keep at most b extra edges, then it still must add at least max(0,n−b) edges on that deletion. This is an explicit-output lower bound, not a lower bound for implicit data structures. It differs from dynamic MSF stability and ordinary fixed-graph sparse-certificate size. The initial idea of attaching a single new leaf and then closing a triangle fails: the leaf edge creates a one-edge cut and makes the closure edge necessary even with the chord. Two-edge-connected blocks fix that control.

The exact check deletes each earlier candidate edge or nothing and computes reachability without candidate-specific cut assumptions, for 14 graph pairs. See [Dey–Kavitha](https://arxiv.org/html/2605.13800v1) for closely related static minimum surviving basis preservation; no worldwide priority or breakthrough is claimed.

```python
def reachable(A,u,v):
    reached={u}
    for _ in A:
        nxt=reached|{b for a,b in A if a in reached}|{a for a,b in A if b in reached}
        if nxt==reached: break
        reached=nxt
    return v in reached

def mandatory(A):
    return {e for i,e in enumerate(A) if
            any(not reachable(A[:i][:j]+A[:i][j+1:],*e) for j in range(i+1))}
for n in range(2,16):
    a,b,c=lambda i:3*i, lambda i:3*i+1, lambda i:3*i+2
    chord=(a(0),a(n))
    blocks=[xy for i in range(n+1) for xy in [(a(i),b(i)),(a(i),c(i)),(b(i),c(i))]]
    bridges=[(a(i),a(i+1)) for i in range(n)]
    tail=[(b(i),b(i+1)) for i in range(n)]
    A=blocks+bridges+tail
    assert mandatory(blocks+[chord]+bridges+tail)==set(blocks+[chord]+bridges)
    assert mandatory(A)==set(A)
print('14 graph pairs')
```
