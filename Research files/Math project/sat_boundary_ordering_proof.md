# Exact port orderings and an expander lower bound for the paired SAT boundary table

November 18, 2026

An exact open matrix-product representation of the boundary can require exponentially many channels in every port ordering. This happens for a family of positive cubic clause regions at the checkpoint's paired-packet sample $T=9$, modulo $2^P$ with $P$ linear in the boundary size. The same tables have a linear-size description by local factors after an invertible basis change. An independent contraction checked a full 12-port join at the integer level. The outstanding algorithmic question is the cost of evaluating many joined factors on unrestricted inputs.

## 1. Which boundary table

Start with any simple cubic graph $G$ on $n$ core vertices. Write $b=3n/2$ for its number of edges. Subdivide each edge once, put a positive three-input OR clause at every core and subdividing vertex, and give each subdividing vertex one exposed bit $z_e$. Each internal link carries the following matrix, with the core incidence indexing the row and the subdividing incidence indexing the column.

$$
K=\begin{pmatrix}1&4122609921\\2623493601&13325476321\end{pmatrix},
\qquad v_2(\det K)=8.
$$

This is the earlier four-slot paired layout at $T=9$. The physical table $T_G(z)$ sums the product of link weights over all internal incidence assignments satisfying the clauses with $z$ fixed. Two copies can be completed to an ordinary cubic clause graph by joining their corresponding ports with copies of $K$. The theorem concerns this exposed region and this layout. A solver is free to use a different decomposition. These positive formulas are satisfiable at the ordinary Boolean origin. [Paired-packet calculation and prior checkpoint](https://chatgpt.com/library?file_id=libfile_f880c69117548191a236c6f0ddcdd5ae&account_id=personal)

## 2. An exact local formula

At each port define two new coordinates. Coordinate 0 is the difference between the physical slices at $z=1$ and $z=0$. It forces both internal incidences of the subdividing clause to zero. Coordinate 1 is the slice at $z=1$, which frees both incidences. The inverse change from these new coordinates to the physical slices has matrix
$H=\left(\begin{smallmatrix}-1&1\\0&1\end{smallmatrix}\right)$.
It is invertible over the integers and modulo every power of two.

Let $u_0(x)=K_{x0}$, $u_1(x)=K_{x0}+K_{x1}$, $a_i=u_i(0)$ and $h_i=u_i(0)+u_i(1)$. If exactly $j$ of a core's three incident ports use coordinate 1, the core clause contributes

$$
w_j=h_0^{3-j}h_1^j-a_0^{3-j}a_1^j.
$$

The first term sums all eight core assignments. The second removes the all-zero assignment. Both choices at a subdivider separate its endpoints as a product of unary weights. Consequently the entire transformed table is

$$
F_G(S)=\prod_{v\in V(G)} w_{|S\cap\delta(v)|},\qquad
T_G=H^{\otimes b}F_G,
$$

where $S$ is the set of ports in coordinate 1. The graph and four integer weights describe the table in linear space. Each transformed entry takes $O(n)$ multiplications to evaluate. Recovering an arbitrary physical entry by applying the product of basis changes may still require a large sum.

Direct substitution gives $v_2(w_j)=j$ for $j=0,1,2,3$. It also gives $v_2(w_0w_2-w_1^2)=17$. The latter follows by writing $w_{i+j}=h_0 h_i h_j-a_0 a_i a_j$ for $i,j\in\{0,1\}$. The determinant of this two-by-two matrix is $-h_0a_0(h_0a_1-h_1a_0)^2$, and the squared factor is $(\det K)^2$.

## 3. A witness across a specified cut

Partition the $b$ ports into red and blue. A vertex incident to both colors supplies a pair of incident edges, one red and one blue. Their union is a length-two path. Suppose $k$ such paths use pairwise disjoint sets of core vertices. Keep their $2k$ ports free and set every other transformed coordinate to zero. These restrictions and the local invertible changes used above preserve any upper bound on cut factorization rank.

For one path, the middle core sees two varying coordinates $s,t$. The two outer cores see one each. Its two-by-two contribution is

$$
B_{st}=w_s w_t w_{s+t},\qquad s,t\in\{0,1\}.
$$

Its upper-left entry is the unit $w_0^3$. Its determinant is $(w_0w_1)^2(w_0w_2-w_1^2)$, of valuation $19$. All untouched core factors are units. Hence the restricted cut matrix is a unit times $B^{\otimes k}$. Invertible operations put each $B$ into diagonal form with orders $0,19$ before precision truncation. At precision $P\ge1$ the resulting number of nonzero Smith factors is exactly

$$
L(k,P)=\sum_{j=0}^{\min(k,\lfloor(P-1)/19\rfloor)}{k\choose j}.
$$

This number lower-bounds the cut factorization rank of the full table. For $P\ge19k+1$ it is $2^k$. The proof uses the separate Smith orders throughout, since a determinant alone can vanish even when several channels survive.

For clarity, over $R=\mathbb Z/2^P\mathbb Z$, cut factorization rank means the least inner dimension of a matrix product $UV$. If the Smith form of a matrix has $r$ surviving diagonals, its image has $2^r$ elements killed by 2. If the matrix factors through $k$ coordinates, its image is contained in a module $N$ generated by $k$ columns. Then $|N[2]|=|N/2N|\le2^k$. Hence $r\le k$, and the Smith diagonal itself realizes equality.

## 4. Why reordering cannot avoid the witness

Take a family of simple cubic graphs with uniform edge expansion $h>0$, meaning $|\partial X|\ge h|X|$ when $|X|\le n/2$. Arbitrarily large such graphs exist. The small graphs in the numerical checks require no expansion assumption. [Ellis, *The expansion of random regular graphs*](https://snap.stanford.edu/class/cs224w-readings/ellis11expansion.pdf)

In any port order, color the first $r=\lfloor b/2\rfloor$ edges red and the rest blue. Let $X$ be the vertices with three red incidences and let $M$ be the number of mixed vertices. Then $3|X|\le2r\le3n/2$. Also $2r\le3|X|+2M$. Every edge leaving $X$ meets a mixed vertex, so $h|X|\le3M$. Together these inequalities give

$$
M\ge\frac{2rh}{9+2h}.
$$

Pick one red-blue path centered at each mixed vertex. A given core vertex belongs to at most four chosen paths, since their centers are itself or one of its three neighbors. Greedily retaining vertex-disjoint paths removes at most 12 candidates per retained path. This gives $k\ge M/12\$, linear in $b$. Every ordering therefore has a central cut with at least $2^{\Omega(b)}$ channels at sufficient linear precision. For instance $P=19\lfloor b/2\rfloor+1$ suffices for all the paths at once. The cut has at most $2^{\lfloor b/2\rfloor}$ rows, which also bounds the optimum maximum bond from above. Thus its worst-case growth on this family is $2^{\Theta(b)}$.

The checkpoint's alternative odd-integer interpolation schedule reaches this range. Closing two copies creates $m=5b$ link variables. For the earlier degree bound $D=14m$, the $T=9$ sample (index 4) uses $P=m+1+D+v_2(4!)+v_2((D-4)!)$. This exceeds the sufficient precision above. The observation ties the obstruction to one actual sample of that schedule. It gives no lower bound on the cost of the closed scalar, on other interpolation schedules, or on general SAT.

## 5. The first bit carrying an interaction

Put $A_j=w_j/2^j$. These are odd. The four explicit weights give
$A_0 A_2-A_1^2=0\pmod{2^{15}}$ and $A_0 A_3-A_1 A_2=0\pmod{2^{15}}$.
Thus $A_j=A_0(A_1/A_0)^j\pmod{2^{15}}$. Factoring $2^{2|S|}$ from $F_G(S)$ shows that its remaining odd part agrees with $A_0^n(A_1/A_0)^{2|S|}\pmod{2^{15}}$.

Use $F_G(\varnothing)$, a unit, as the first pivot of any flattening. For a nonempty red subset $U$ and nonempty blue subset $V$, the remaining entry
$F_G(U\cup V)-F_G(U)F_G(V)/F_G(\varnothing)$ is divisible by $2^{15+2(|U|+|V|)}$. Hence every cut has rank 1 through $P=19$. At $P=20$ only singleton pairs can survive in the remainder. Disjoint edges give zero exactly. Two edges sharing a vertex give $w_1^2 w_0^{n-4}(w_0w_2-w_1^2)$, of order 19. The cut rank at $P=20$ therefore equals one plus the binary rank of the cross-cut adjacency matrix of the line graph of $G$. The verifier checked this equality for every computed cut.

## 6. Finite all-order certificates

The new fixtures specify positive signs, $K$, core-oriented links, and every labeled edge in the replay data. The seeded generator adds a simple perfect matching to a cycle. The samples have distinct labeled graphs and are illustrative. The last conversation's 12-port graph and port list were unavailable in its saved checkpoint, so the results below are fresh instances.

| Core vertices | Ports | Generator seed | Best peak at 19 bits | At 20 bits | At 39 bits | At 257 bits | Balanced ranks at 257 bits |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 4 | 6 | 27835 | 1 | 3 | 5 | 6 | 6–8 |
| 6 | 9 | 27837 | 1 | 4 | 7 | 8 | 8–16 |
| 8 | 12 | 27839 | 1 | 4 | 7 | 8 | 8–64 |
| 8 | 12 | 731 | 1 | 5 | 11 | 16 | 8–64 |

For seed 731, precisely one of the 462 balanced splits has rank 8 at 257 bits. No port order can keep every prefix at or under 8. One optimal order, using zero-based indices into the saved edge list, is $11,5,4,9,6,8,7,10,3,2,1,0$. Its successive ranks are $2,4,6,8,8,16,16,16,8,4,2,1$.

Every flattening was reduced modulo $2^{257}$ by pivoting on an entry of minimum valuation, dividing only the odd part by modular inversion. Transposing a cut preserves its Smith orders. For each $P\le257$, count the orders below $P$ to obtain its rank $r_P(S)$. The dynamic program $d(\varnothing)=1$, $d(S)=\max(r_P(S),\min_{i\in S}d(S\setminus\{i\}))$ minimizes the largest prefix rank over every order.

These cut ranks are simultaneously achievable along a fixed order over this ring. For each prefix, take a minimal generating set for the image of its unfolding. Each generator is a combination of suffix columns. Fixing its last prefix bit to either value puts the resulting vector in the previous prefix image. Express each of those two slices in the previous generators to obtain the local MPS core. At the last step use the physical tensor itself as the sole generator. The replay actually constructs these cores at 19, 20 and 257 bits for seed 731 and checks every one of the 4,096 physical entries at each precision.

An independent reference for every physical entry expands only the core OR predicates by inclusion-exclusion. For each core subset it explicitly sums all 16 incidence configurations at each edge block before multiplying and summing. For the six-port $K_4$ case, a further reference explicitly enumerates all $7^4$ allowed core assignments for each boundary entry. On seed 731, summing out all but the first $2,4,6,8,10,12$ physical ports gives optimal widths $2,4,7,8,12,16$ at 257 bits. These are nested marginals of one table. The first pair has $v_2(\det)=19$ with a unit pivot, first visible at 20 bits. Across all pairs of that graph the valuations are 19 (24 pairs), 37 (27 pairs), 38 (9 pairs), and 57 (6 pairs). Pair and construction both matter when comparing a marginal to the earlier reported value of 28.

## 7. A full join and its cost

Joining two physical ports with edge weight $K$ corresponds to $J=H^T K H$ in the transformed coordinates. Its entry orders, row by row, are $(0,1)$ and $(1,2)$. One port join sums four choices against the two incident core factors on either side. This gives an exact local update. Joining many matched ports leaves a graph of factors whose efficient scalar evaluation depends on the graph.

The replay joins the two distinct 12-port fixtures on all corresponding ports. Contraction in physical coordinates, contraction using $J$, and independent elimination on the completed 40-clause, 60-variable graph agree over the integers. The result has 2,054 bits. The odd-integer grid requests 1,736 bits at this sample. The two basis-based controls materialize the boundary vectors and use $O(b2^b)$ arithmetic for the full join. Independent elimination on this fixture had maximum output scope nine. These are exact checks of the join rule. A polynomial-time evaluation bound for arbitrary multiport joins remains open.

## Replay

Python 3.10 or later, standard library, with assertions enabled. From the extracted directory run the three commands in order.

```sh
python verify.py
python certificates.py
python join.py
```

The bundle includes the scripts and their recorded outputs. `results.json` contains the edge lists, Smith orders, marginal determinant valuations, optimal orders and histograms. `certificates.json` contains the explicit physical MPS cores for seed 731, ordered as [site][physical bit][outgoing channel][incoming channel]. `join_result.json` contains the completed integer join and its requested residue. The graph and modular proofs above are written mathematical arguments. This checkpoint contains executable finite validations.
