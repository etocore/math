# Arithmetic on a finite interval from one bit per pair

An unknown map $f$ sends $n$ distinct identifiers onto every integer in a consecutive interval of length $L\ge3$, where length counts the represented integers. Different identifiers can name the same integer. For each unordered pair of distinct identifiers keep the **single bit**

$$
F(x,y)=\mathbf 1_{\{|f(x)-f(y)|>1\}} .
$$

This bit is the OR of the positive-loss saturation bits in [Arithmetic.lean](Arithmetic.lean) at depth one. A nonzero gap greater than one has a prime divisor. A unit gap has none, and equal points give zero loss. Primes through $L-1$ suffice to generate the bits. Omitting a prime $p\le L-1$ makes a gap of $p$ indistinguishable from a unit gap by that pair's OR alone. The decoder never sees the primes, their number, the individual layers or $L$.

## Recovery and sharp tolerance for errors

Assume every integer has at least $m$ identifiers. The received bits may have up to $t$ wrong pairs **incident on each identifier**. Errors are arbitrary and an erroneous unordered pair counts at both endpoints.

**Theorem.** If $2t<m$, the bits determine the classes of identifiers and their consecutive order up to reversal. Two identifiers known to represent $0$ and $1$ fix the coordinates. The bound is best possible uniformly over such windows, even with those marks.

### Decoder

Complement the received bits and put ones on the diagonal. Each true row of this near relation is the indicator of a class and its neighbors. With no noise, equal rows identify aliases, and the graph joining distinct neighboring classes is a path.

With noise, compare full rows by Hamming distance. Link two identifiers when their rows differ in at most $2t$ entries. Aliases always link. Distinct true rows differ in at least $2m$ entries except possibly for an endpoint class and its immediate neighbor. Indeed, nonadjacent classes each witness a difference on their own identifiers. An adjacent interior pair has one further neighboring class on each side witnessing a difference. Thus outside the endpoint exception the observed distance is at least $2m-2t>2t$.

1. **Handle length three.** Look for rows with at most $t$ reported far entries. They occur exactly in the middle class of a three-value window. Every other row has a truly far class contributing at least $m-t>t$ far entries. If such rows exist, remove this middle class and take the two connected components of the remaining links. The comparisons still use the full rows.
2. **Split merged endpoints.** For $L\ge4$ the two exceptional pairs of classes are disjoint. Each link component consists of one class or an endpoint merged with its neighbor. Within each component, separate out all identifiers with at most $t$ reported near entries outside it. In an isolated class this selects nobody because an adjacent class lies outside. In a merged pair it selects exactly the endpoint. Its neighbor has an entire adjacent class outside contributing at least $m-t$ near entries.
3. **Recover the path.** For any two recovered classes, pick an identifier in the first. More than $t$ near reports in the second mean the two classes are adjacent. Otherwise they are far. Traverse the path from either end. The implementation also checks class sizes, path structure and every row's distance to the reconstructed table.

This costs $O(n^3)$ elementary bit operations for row comparisons and $O(n^2)$ table bits. Integer masks allow many comparisons in parallel within a machine word.

### Calibration and arithmetic

Let $i(x)$ be the position of the recovered class of $x$ along the path. Given marks $o,u$ for zero and one, the unique calibrated value is

$$
\widehat f(x)=(i(u)-i(o))(i(x)-i(o)).
$$

The first factor is $1$ or $-1$, so the arbitrary choice of path direction cancels. Now $\widehat f=f$ and all represented sum and product triples are obtained by testing the corresponding coordinate equalities. A result outside the interval has no output identifier. This finite algorithm uses traversal and arithmetic on positions. It gives no uniform first-order formula for the operations from the single bit.

Without marks, shifting or reflecting the interval preserves every bit. With only the origin marked, reflection around it can still exchange positive and negative directions. If $L=2$, the table is identically zero and even two marks cannot assign an extra unmarked identifier to the correct class. A gap in the represented interval can disconnect the path, so the coverage assumption matters.

### Why the error bound cannot be improved

On $[0,2]$ take class sizes $(m+1,m,m)$ and move one unmarked identifier from $0$ to $1$, retaining the marks. Both realizations have minimum multiplicity $m$. Only its $m$ pairs with the last class differ. Make a received word agreeing with one realization on half of these pairs and the other on the remainder, rounding to the nearest integers. It is within $\lceil m/2\rceil$ errors of either realization, even counting total errors. The two assignments disagree on equality and on arithmetic with the marked points.

## How many pair queries are needed?

Even without errors or aliases, deterministic exact recovery may require quadratically many queries. Suppose the values are precisely $0,\ldots,n-1$ with $0,1$ marked, $n\ge3$, and only one-bit pair queries allowed. Let $Q(n)$ be the optimal worst-case number. Then

$$
\left\lfloor\frac{(n-2)^2}{4}\right\rfloor
\ \le\ Q(n)\ \le\
\frac{(n-2)(n-3)}2.
$$

For the upper bound start with $0,1$ and find each successor by testing the unused identifiers against the current one. Infer the last candidate without querying it. Summing $n-3,n-4,\ldots,0$ gives the bound.

For the lower bound maintain all possible paths starting with the two marks. Answer far whenever at least one remaining path avoids that edge, and keep only such paths. A near answer was already forced and removes nothing. Thus only the queried far pairs constrain the final paths. Correct recovery requires a unique path, even if the requested output consists only of the represented additions, since adding the marked unit recovers each successor.

Number the final path in order from $0$ to $n-1$. For each $d=2,\ldots,n-2$, consider the list of chords $(i,i+d)$ with $1\le i\le n-1-d$. The last chord must have been excluded by a far answer. Otherwise reversing the suffix after its first vertex gives another allowable path. Of every two consecutive chords $(i,i+d)$ and $(i+1,i+d+1)$ at least one must have been excluded. Otherwise reversing the segment $i+1,\ldots,i+d$ uses those two edges and preserves all other undirected edges except the two removed ones. Both reversals preserve the marks. There must be at least $\lceil(n-1-d)/2\rceil$ exclusions for that length. Summing these disjoint counts gives the claimed lower bound. The result concerns adaptive access to this pair oracle, not the length of an arbitrary encoding.

## Reproduction

[unit_path.py](experiments/unit_path.py) exposes `recover_path(points, far, errors=t)`, `decode(points, far, origin, unit, errors=t)` and `walk_distinct(points, far, origin, unit)`. The callable `far(x,y)` returns zero or one. The first two functions call it exactly once per unordered pair on valid inputs. The third assumes the noiseless distinct setting of the query bound.

~~~sh
python3 -B experiments/check_unit_path.py
~~~

[The tests](experiments/check_unit_path.py) cover all 2,620 and 140,152 undirected error patterns of maximum degree one on windows of three and four values with three aliases each. They also check 100 scrambled windows of up to 399 identifiers, 5,913 anchored orders for the query algorithm, and sharpness examples for $1\le m\le12$. These are executable checks of the written arguments above.
