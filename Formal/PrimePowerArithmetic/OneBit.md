# Recovering integer arithmetic from one symmetric bit

Imagine a list of opaque identifiers covering the entire integer line. Several identifiers may denote the same integer. For each unordered pair the observer sees just one answer.

> Is the absolute difference a perfect square, including zero?

**With two marks for zero and one, this graph defines equality of values, order, reflection, addition and multiplication on the identifiers. With no marks, it defines a copy of the integer ring on equivalence classes of pairs.** The formulas are first-order. Their lengths are independent of the values being tested. The proofs for both versions run in Lean 4 with Std.

The distinction between the cost of preparing the bit and the information available to the decoder matters. A graph on the entire line can contain infinitely much information. The decoder receives neither a coordinate system nor a table of numerical distances.

## What the displacement observer keeps

In the [earlier model](Arithmetic.lean) the full-loss test at depth $k$ of a prime $p$ is

$$
L_{p,k}(x,y)=[x\ne y]\land[p^k\mid x-y].
$$

The letters $x,y$ in numerical calculations stand for the hidden values. To produce the new bit, ask whether **every hit at an odd depth is followed by a hit at the next depth of that chain**.

$$
E(x,y)=\bigwedge_{p,\ j\ge0}\big(L_{p,2j+1}(x,y)\Rightarrow L_{p,2j+2}(x,y)\big).
$$

At a nonzero gap this is exactly even multiplicity for every prime factor. At zero there are no hits, so the bit is true. Thus it tests square gaps directly from the displacement profile. For example a gap of 36 produces two hits each on the 2-chain and the 3-chain, while a gap of 12 leaves an unmatched hit on the 3-chain. Both are composite, yet this bit tells them apart.

[SquareBit.lean](SquareBit.lean) takes the pairing of odd and following even levels as input to the preprocessor. Even this pairing is intrinsic to a complete anonymous table. Merge identical layer relations, then order the remaining ones by reverse inclusion. The relation for modulus $b$ is contained in the one for $a$ precisely if $a\mid b$, as witnessed by a pair at distance $b$. The result is one chain for each prime, starting at depth one. This chain identification is a mathematical preprocessing argument. Only $E$ goes to the decoder.

## The reconstruction

### 1. Recover four classes

Write $W(x,z)$ for the existence of a two-edge walk in $E$, where loops are allowed. Define

$$
C(x,y)\ \Longleftrightarrow\
  \exists z\,[\neg W(x,z)\land\neg W(y,z)].
$$

**Claim.** $C(x,y)$ holds exactly when $x\equiv y\pmod4$.

Every number outside the class 2 modulo 4 is a difference of squares, by $2k+1=(k+1)^2-k^2$ and $4k=(k+1)^2-(k-1)^2$. Hence if both walks fail, both gaps are 2 modulo 4.

Conversely if $x\equiv y\pmod4$, the single witness

$$
z=x-42+540(y-x)
$$

makes both gaps 2 modulo 4, with $z-x\equiv3\pmod9$ and $z-y\equiv7\pmod{49}$. A two-step expression at residue 2 modulo 4 has to be a sum of squares up to overall sign. A sum of two squares divisible by 3 or 7 is divisible by its square, by checking the square residues. Both walks therefore fail. The formula finds a witness by quantification and needs none of these constants.

### 2. Orient the graph and recognize order

The four classes have a cycle of adjacencies between distinct classes. The class opposite a given one is the unique class unreachable from it by one edge. The marks specify the direction from class 0 to class 1. Keep an edge only if it moves one class forward around the cycle. This defines precisely the jumps

$$
y-x=(2i+1)^2,\qquad i\ge0.
$$

Write $D$ for the directed jumps. The order $x<y$ is equivalent to the existence of a walk of **one through fifteen** directed jumps. Each jump is positive. Conversely, use unit jumps for gaps below eight. For a larger gap write it as $8m+8+r$ with $0\le r<8$. By [Lagrange's four-square theorem](https://mathweb.ucsd.edu/~ssam/notes/lagrange-4sq.pdf), express $m$ as a sum of four squares. For each summand use

$$
8a^2+2=(2a+1)^2+(2a-1)^2.
$$

Those eight jumps and $r$ unit jumps suffice. [FourSquares.lean](FourSquares.lean) proves the four-square theorem directly. Successor is now the next point in the order. Two identifiers name the same value precisely when their $E$-rows agree. Indeed equal rows give identical directed successors, hence equal least forward neighbors.

**Sharper written bound.** The [three triangular numbers theorem](https://archive.lib.msu.edu/crcmath/math/math/t/t306.htm) gives three odd squares for every number $8m+3$. Padding by at most seven ones covers every integer at least three. This improves fifteen to ten, which is optimal for this directed walk test. The gap 42 is 2 modulo 8, so fewer than ten odd squares would require exactly two. Divisibility by 3 but not by 9 rules this out. Lean uses the self-contained fifteen-step version.

### 3. Get reflection from consecutive squares

Write $F(x,y)=s$ when $x<y$ are consecutive forward $D$-neighbors of $s$. Write $G(x,y)=t$ when they are consecutive backward $D$-neighbors of $t$. Both are expressible using $D$ and the order. Consecutive positive odd squares differ by $8d$ for exactly one positive integer $d$ per gap. When $y-x=8d>0$,

$$
F(x,y)=x-(2d-1)^2,\qquad
G(x,y)=y+(2d-1)^2 .
$$

Take $s_1=F(x,y+8)$ and $s_2=F(x,y+16)$, using fixed successor steps. Now $s_1-(s_2+8)=8d$ and

$$
G(s_2+8,s_1)=x-(2d+1)^2+(2d-1)^2=2x-y.
$$

For example, $x=3,y=11$ gives $s_1=-6,s_2=-22$. The common backward-neighbor center of $-14,-6$ is $-5$, the reflection of 11 about 3.

Swapping the input and output handles the reverse direction. Include the identity when $x=y$. This gives reflection on gaps divisible by eight. For arbitrary $y$, try the eight fixed shifts $i=0,\ldots,7$ and ask whether $z-i$ is the restricted reflection of $y+i$ about $x$. This is equivalent to $z=2x-y$.

### 4. Recover the ring

Let $H(x,y)=2x-y$ be the reflection just recovered. Addition is a single equality of compositions,

$$
a+b=c\quad\Longleftrightarrow\quad H(a,H(0,H(b,0)))=H(c,0).
$$

For $n\ge0$ the same neighbor test gives $F(0,8(n+1))=-(2n+1)^2$. To recognize $w=n^2$, use addition to require

$$
F(0,8(n+1))+4w+4n+1=0.
$$

Reflect negative inputs about zero first. Finally $ab=c$ exactly when $(a+b)^2=a^2+b^2+2c$.

## What the two marks buy

The graph is unchanged under every translation and reflection. A translation can move zero. A reflection about zero fixes it and changes the multiplication table, for instance by sending the true triple $(1,1,1)$ to the false triple $(-1,-1,-1)$. Thus two point parameters are necessary to recover the standard ring **on the points themselves** using this symmetric graph. No one-point choice evades the argument because reflection about any marked integer preserves that mark and is a nonidentity map, whereas any ring automorphism of the integers fixes every integer.

With an origin alone, addition survives either orientation. With an origin and any point an odd distance away one can choose an orientation, and the immediate successor supplies the unit. More generally, given any two distinct values, temporarily orient in either direction by a pair of adjacent residue classes and retain the orientation placing the second marked value above the first. This gives coordinates based at the first mark and increasing toward the second.

In fact the only automorphisms of the square graph on distinct integers are $x\mapsto a\pm x$. The images of the two marks determine adjacent classes. Transporting the order formula therefore gives the ordinary order or its reverse. Every monotone or antitone bijection of the two-sided integer path has the asserted form.

### No marks at all

A pair $(x,y)$ represents an integer by its absolute gap $d=|x-y|$. Use the bijection

$$
0,1,2,3,4,5,\ldots\quad\longmapsto\quad 0,-1,1,-2,2,-3,\ldots .
$$

In a formula, quantify an auxiliary pair of points in adjacent classes. Use the first as origin and the direction toward the second class for the orientation. Compute the absolute gap in that frame. The code value $w$ satisfies $2w=d$ or $2w=-(d+1)$, exactly one of which has an integer solution. Compute all the codes in the same temporary frame, then test equality, addition or multiplication. The gaps are invariant under change of frame, so this works with **zero named points**. Every integer has a code. [Unmarked.lean](Unmarked.lean) proves all three relations and surjectivity on arbitrary identifiers covering the line.

Pairs are optimal in the usual parameter-free interpretation by tuples and a definable equivalence relation. On the ordinary integer line translations act transitively. Any nonempty parameter-free domain of single points would be the whole line, and the induced action on any quotient would still be transitive. A copy of the integer ring has a distinguished zero fixed by every automorphism. A transitive action with such a fixed point has only one element. This rules out one-point codes. The lower bound already on distinct integers suffices for any uniform decoder allowing duplicates.

## Exactly what is minimal

- **Alphabet and arity.** One symmetric binary relation is sufficient. A constant answer does not convey arithmetic. Even a finite list of unary colors and named points leaves two unnamed positive integers of the same color interchangeable, which breaks arithmetic. This proves minimal arity for fixed finite relational vocabularies on the original points. It does not give a minimum number of raw probes.
- **Density.** For $n$ consecutive distinct values the square bit is true on $\sum_{j=1}^{\lfloor\sqrt{n-1}\rfloor}(n-j^2)$ unordered off-diagonal pairs, a fraction tending to zero. [Diameter.md](Diameter.md) shows a necessary condition on any distance bit and explains why the allowed distances can be made arbitrarily sparse if one changes the encoding.
- **Choice of bit.** A single bit for a *square-free* gap is much weaker. [Bhardwaj and Tran, Theorem 1.1](https://arxiv.org/pdf/1707.00096#page=2) prove decidability even for the integers with addition, negation, one and the square-free predicate. A square-free difference test is definable there. It cannot interpret full integer arithmetic, which has undecidable first-order theory. This comparison assumes no extra order relation.
- **Prior work.** [Myhill (1950)](https://doi.org/10.2307/2266972) already studied arithmetic from a single binary predicate on positive integers. The issue here is what survives a specific symmetric, translation-invariant compression of displacement observations. We make no historical priority claim.

## Different costs and different questions

| Information retained | What it gives | Limitation |
|---|---|---|
| Whether any prime hits on a nonzero gap | A path, with exact traversal and a [noise-tolerant finite decoder](Window.md) | No fixed first-order definition of addition on the line by [the diameter obstruction](Diameter.md) applied to the complement |
| Whether one prime is common to three points | [First-order recovery from depth one](PrimeOnly.md) | Three points per observation, no higher powers |
| Whether the hits pair off within every chain | First-order recovery from one symmetric bit per pair | Preparing it in general uses arbitrarily deep levels |

For clarity, the first bit is true at gaps larger than one. Its complement is the closed unit neighborhood. With an enumeration of identifiers, start with names for consecutive values $x,y$. Search for an identifier near $y$ and far from $x$. It must be $2y-x$. Repeat in both directions. Even with duplicate names, one can recognize a target by requiring it to be near both adjacent neighbors of a candidate value. [Collapsed.lean](Collapsed.lean) formalizes the local step and duplicate detection.

For the ternary scheme use one bit when at least two of the three pairwise losses saturate at one common layer. Evaluating at $(x,y,y)$ gives the first bit. Add back triples where all values coincide, detected by equal rows. This gives exactly the inclusive prime incidence used by [PrimeRows.lean](PrimeRows.lean). Only first powers are needed.

**Raw-query obstruction.** No algorithm can always decide even the particular addition test on the identifiers $1,1,2$ by finitely many raw layer queries on an arbitrary hidden bijection of the unbounded line. Run it on the identity naming. Let $L>0$ be any multiple of all moduli it queried. Swap the values at names $2$ and $2+L$. Every queried saturation bit is unchanged, including on equal pairs, and the two marks are fixed. The answer flips. Likewise swap $4$ and $4+L$ for the product test $2\cdot2=4$. This argument concerns raw layer queries. Supplying an aggregate oracle, a finite interval, or more information about the naming changes the question.

## Verification map

| File | Lean result |
|---|---|
| [SquareBit.lean](SquareBit.lean) | Paired displacement hits equal the square-gap bit |
| [SquareWalk.lean](SquareWalk.lean) | The common missing two-step witness is congruence modulo four |
| [SquareOrder.lean](SquareOrder.lean) and [FourSquares.lean](FourSquares.lean) | Directed steps, bounded order formula and its full number-theory proof |
| [SquareRing.lean](SquareRing.lean) | Consecutive jumps, reflections, addition, squaring and multiplication |
| [SquareDecode.lean](SquareDecode.lean) | Composition, symmetries, repeated names and gap codes |
| [SquareHidden.lean](SquareHidden.lean) | `recover` and `from_saturation` on abstract identifiers. Inspect the definitions above the proofs to see exactly what the decoder uses |
| [Unmarked.lean](Unmarked.lean) | `arithmetic` and `onto_codes` on pairs, with no named points |

These are semantic proofs of explicit formulas. The optimality arguments, sharper ten-step bound, prime-only exponent argument, noise analysis and literature comparisons are separate written deductions. Run `python3 verify.py` from this directory for the Lean and offline checks.
