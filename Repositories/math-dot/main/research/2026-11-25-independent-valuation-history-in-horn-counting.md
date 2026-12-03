# Independent valuation histories survive exact counting on a fixed tree

The [previous DLMST transfer test](./2026-11-25-valuation-history-scheduling.md) showed that few bad rounds per wire is not enough if the valuations can vary independently. Here that independence is realized *after exact elimination* in a connected, bounded-degree family of ordinary unweighted Horn 2-CNF formulas, without changing the primal graph. This is a counterexample to inferring history coupling from treewidth, not a lower bound on counting.

## The construction

Choose n and T≥1 and an arbitrary vector v in {0,...,T−1}^n. On a path of boundary variables x_1,...,x_n, forbid consecutive ones with (¬x_i ∨ ¬x_(i+1)). Add an output boundary variable y_i equivalent to each x_i. Add to x_i a chain of T−1 fresh copy variables z_ij, adjacent pairs constrained to equality (the initial variable is x_i). For each j=1,...,T−1 put two fresh Boolean variables t_ij,s_ij at that copy, and impose t_ij→z_ij and t_ij→s_ij. Pin s_ij=1 for j≤v_i and s_ij=0 otherwise using a unit clause. All constraints are Horn and of arity ≤2; the underlying simple primal graph is a tree of maximum degree at most 4, identical for every v. The formula has O(nT) size.

After summing all nonboundary variables, writing I(x) for the selected sites, the exact boundary matrix between x and y is
M_v(x,y) = 1[x=y] 1[I(x) is path-independent] 2^(sum_(i in I(x)) v_i).
Indeed, equality fixes the z bits; the units fix the s bits; the t bits are free precisely at selected sites and at unpinned-to-zero slots there. All other t bits are forced to zero. This is a boundary-conditioned version of the [weighted independent-set partition function](https://doi.org/10.1007/978-3-642-17493-3_18), not a new general reduction.

Every one-site label {i} survives these exact interactions. Its diagonal entry is 2^v_i, so its first nonzero residue has precision v_i+1. Labelled singleton histories realize all T^n vectors on this one fixed graph. Thus for every schedule on the n ordered sites, some formula aligns *all* singleton activation rounds with the chosen rounds, even though the joint matrix is not a product of its site matrices when n≥2 (it forbids adjacent ones). This refutes a universal schedule chosen from topology alone under that penalty. It does not refute a schedule that reads the pins, compresses another statistic, or adapts to the instance.

## Null control: counting is easy here

The total model count is the sum of weighted independent sets, using G_0=1, G_1=1+2^v_1, G_i=G_(i−1)+2^v_i G_(i−2), an O(n) recurrence in ring operations once weights are built. In fact the number of surviving Smith coordinates modulo 2^P is exactly the number of independent sets with sum of valuations <P, because the matrix is diagonal. This profile can be computed by truncating the same recurrence with 2^v_i replaced by z^v_i and summing coefficients; O(nP) scalar additions are enough. Exponentially many labelled histories therefore do not establish an evaluation-time obstruction.

Exact replay tested 4,680 boundary entries by enumerating all free gadget bits for n≤4, T=2 (pins and equality copies eliminated explicitly first); 128 precision profiles against the truncated path recurrence; 98 singleton threshold checks; and 264 local pin/terminal cases through T=11. Next: look for a quotient that controls actual peak state size while ignoring labelled activations, or test coupling in a real paired-incidence/packet contraction rather than infer it from graph structure alone.
