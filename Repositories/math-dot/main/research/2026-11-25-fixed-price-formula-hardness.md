# Joint formula optimization is APX-hard with prices 1 and 2

**Status:** Paper derivation based on the earlier star-normal-form result. Exhaustive checks on small graphs. Not independently peer reviewed or Lean-formalized. No priority claim.

This sharpens [the earlier variable-price reduction](2026-11-25-read-caps-weighted-formulas.md). No growing price is needed. On simple bipartite graphs of maximum degree three with no 4-cycle, optimizing the weighted leaves of a monotone AND/OR tree under read caps is APX-hard even when the only prices are 1 and 2 and the only caps are 2 and 3. Its threshold decision version is NP-complete.

## Making the source graph cubic

The cited Theorem 3.2 is for maximum degree three. To obtain an exactly cubic source, attach one fresh gadget for each missing unit of degree at each original vertex. The gadget is K4 with one edge subdivided once; join the subdivision vertex to the original vertex. All gadget vertices then have degree three. Each gadget contributes at most two independent vertices, and can always contribute two by choosing the endpoints of the subdivided edge, avoiding the attachment vertex of the gadget. With g gadgets, the new optimum is the original optimum plus 2g. Restricting back to the original vertices increases no approximation error. Also g <= 3|V| and the original optimum is at least |V|/4, so the new optimum is at most 25 times the original. This gives an L-reduction with constants 25 and 1 before the reduction below.

## Reduction and exact identity

Start from Maximum Independent Set on a simple cubic graph H. The preceding regularization transfers APX-hardness from the maximum-degree-three case of [Alimonti and Kann, 2000](https://doi.org/10.1016/S0304-3975%2898%2900158-3). For each edge of H construct one left vertex adjacent to its two endpoints and one private right dummy. There are m left vertices and 3m edges, where m = |E(H)|. Put cap 2 and price 1 on each left vertex, cap 3 and price 2 on every right vertex. As in the earlier note, the star normal form preserves every read bound and does not increase price. Degree-three left centers must own at least two edges. Right caps are nonbinding. Original right degrees are three; dummy degrees are one. The graph has no 4-cycle because two distinct H-edges cannot share two endpoints.

Let A be the number of incidences assigned to a right center and C the number of distinct right centers used. The cost is 7m + 2C - A. Reassign any incidence owned by a dummy back to the left: A and C both decrease by one, so cost decreases by one. With a set S of original right centers in use, assign every H-edge incident to S to one available endpoint in S. This does not open new centers or violate left caps and never increases cost. The optimal correction to 7m is therefore the minimum, over sets S, of 2|S| minus the number of H-edges touched by S. This equality also holds if a chosen set contains an unused center: charging the entire set only overestimates that construction's cost.

Cubicity gives touched(S) = 3|S| - |E(H[S])|. The correction becomes |E(H[S])| - |S|. Repeatedly remove a vertex incident to an internal edge. Removing a vertex of induced degree d >= 1 raises |S| - |E(H[S])| by d-1, so the maximum of that expression is the independence number alpha(H). Thus

    OPT = 7m - alpha(H).

The threshold question reduces directly from cubic independent set and a star ownership certificate proves membership in NP.

## Approximation preservation

From any feasible formula of cost c, perform the constructive star normal form, remove dummy assignments, fill uncovered choices adjacent to active original centers and then perform the internal-edge deletion above. The resulting independent set I satisfies |I| >= 7m - c, so alpha(H) - |I| <= c - OPT. Also alpha(H) >= |V(H)|/4 by the greedy maximum-degree bound and m = 3|V(H)|/2, giving OPT <= 42 alpha(H). These are L-reduction constants 42 and 1. This does not concern circuit sharing or bound general circuit size.

## Exact control

Enumerated all 71 labelled cubic source graphs on four and six vertices. Across 18,354,176 choices of zero or one right owner per left vertex, the minimum computed from 7m+2C-A matched 7m-alpha(H), with alpha computed directly from subsets. The general argument, not the enumeration, establishes hardness.
