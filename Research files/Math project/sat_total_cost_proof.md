# Total work in the ETH manuscript's counting recursion

**Result.** For fixed-density, bounded-width CNFs with linear-size roots, the manuscript's literal first-step enumeration and direct leaf summation have matching worst-case exponential scale \(2^{\Theta(s/\sqrt{\log s})}\), where \(s=n+m\). The upper bound here is the manuscript's stated bound. Two independent arguments supply lower bounds on its specified operations. One applies to every allowed packing of a nonzero, active root. The other constructs a #P-hard family of parent counts and a legal packing for which that many **complete nonzero products** occur at a common noninteger root sample. This second result counts terms after summing every Boolean assignment inside each child and reducing to the requested precision.

| What is measured | What the result establishes |
| --- | --- |
| Work of the stated direct leaf routine | A surviving leaf has more than \(H/32\) Boolean edges, for every packing of a nonzero active root. |
| Root tuples admitted by the weighted budget | Their count reaches \(2^{\Theta(M/\sqrt u)}\) at an odd center on linear-size roots packed by the source's conditional-expectation construction. |
| Root products that remain nonzero | Under the packing constructed below, one scheduled noninteger lift has \(2^{\Theta(M/\sqrt u)}\) distinct nonzero complete products. |
| Best possible algorithm for exact counting or for adding those products | Open. Summing terms individually and enumerating leaf assignments are specific computational choices. |

Here \(M\) is the root edge count, \(\lambda=\lceil\log_2s\rceil\), \(H=\lceil s/\lfloor\sqrt\lambda\rfloor\rceil\), and \(u=\lfloor\lambda/131072\rfloor=\Theta(\log s)\) at sufficiently large active roots. Polynomial factors in \(s\) are absorbed in the exponential notation. The source references below are pinned to commit **4eaee87548250b2682affda7d05d947c05554bae**. [Stated contraction bound](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L26-L49) · [Fixed-density CNF encoding](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L65-L98) · [Previous result on terms that vanish](https://chatgpt.com/library?file_id=libfile_b5e92f2b5eec8191956ae1555e63359f&account_id=personal)

## 1. A large nonzero leaf is unavoidable in the stated recursion

Start at any active root whose contracted value is nonzero at its input precision. At least one queried sample must be nonzero, since the all-zero sample data reconstruct zero. In the sum for such a sample there must be at least one nonzero product. Every factor of that product is a nonzero child, including over the manuscript's ring with zero divisors.

At a parent with \(M'\) edges, the 64 children of one term have \(2M'\) edges in total: each old row port and each old column port goes to exactly one group. At least one of those nonzero children has at least \(M'/32\) edges. Follow such a child. Each step reduces the edge count to at most \(3M'/32\), so the path terminates at a leaf. The parent of that leaf was active and had more than \(H\) edges. The leaf therefore has **more than \(H/32\)** edges and a nonzero scalar.

The stated leaf loop visits all Boolean edge assignments. Thus this one leaf costs at least \(2^{H/32}\) visits, even after deleting zero products and zero children in advance. This covers the previous positive, read-twice hard family under every packing. Together with the published upper estimate, it fixes the asymptotic exponential scale of the literal algorithm. Replacing leaf summation by a different contraction method changes the algorithm covered by this argument. [Sampling and reconstruction](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L250-L269) · [Group construction and shrinkage](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L484-L529) · [Direct leaves and total upper bound](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L558-L609)

## 2. Counting exactly how many tuples a root budget permits

Let \(p=p_t\), and let \(m_j\) be the number of introduced mode variables of weight \(j\). If \(c_h\) is the number of exponent tuples of total weight \(h\), define \(G(z)=\prod_{j<p}(1-z^j)^{-m_j}\). Logarithmic differentiation gives
\[
 c_0=1,\qquad h c_h=\sum_{\ell=1}^h c_{h-\ell}\sum_{j\mid\ell}j\,m_j .
\]
The exact number of admissible tuples is \(\sum_{h=0}^{p-1}c_h\). This is an integer-arithmetic census of the unpruned search space; it needs no recursive calls. The replay compares it with a separate coin-change dynamic program.

For the source's conditional-expectation packing, an order-matching lower bound holds already at \(t=-1\). With \(q=64^a,\ a=2u,\ L=2^a\), the second-moment bound on \(q^2\) label-pair loads implies that the number of edges with unequal coordinate-zero symbols differs from \((1-1/64)M\) by at most \(\sqrt{q^2\,2M\Delta}\le M/q\). Here the packing assumption is \(M\ge 2q^4\Delta\). There are therefore \(\Omega(M)\) mixed edges. At most two slots per packet have within-tile index \(j=0\) at this center; the packet count is at most \(3M/L\). Thus \(\Omega(M/L)\) distinct mixed packets contain a real column with \(j>0\) and its real same-slot crossing row. In each such packet the source introduces one mode per retained weight for the corresponding tile. Choose \(\lfloor cL/\sqrt u\rfloor\) low weights per selected packet and independently give each exponent zero or one. For a sufficiently small absolute \(c>0\), even the all-one choice costs less than \(p_{-1}\), since \(p_{-1}\ge24ML/u\). This gives \(2^{\Omega(M/\sqrt u)}\) candidate tuples against the source upper bound \(2^{O(M/\sqrt u)}\). Actual numerical survival requires a further argument. [Packing loads](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L100-L171) · [Precision](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L250-L264) · [Modes, tuple bound and enumeration](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L414-L482)

## 3. Constructing many fully nonzero products

Fix the center \(t=-1\) and view a sample as \(T=-1+2Lz\). First build an ordinary CNF consisting of distinct unit clauses on private variables. Every literal sign assignment to this template has exactly one satisfying assignment. In the source's encoding, each variable gives a clause row (a pin), a unary all-ones row, and a binary equality column connecting their ports. Later we attach a hard counting component.

### A legal layout

Use \(q^2\) sheets \((A,C)\) indexed by the full labels, and \(B\) unit clauses per sheet, with \(B\) divisible by \(L\). Put label \(A\) on a clause row, \(\phi(A)\) on its unary, and \(C\) on its equality column. The permutation \(\phi\) increments coordinate zero modulo 64. Assign clause rows in batches containing one of every label, followed by unary rows in such batches. The clause rows have disjoint column neighborhoods. Each unary receives a least-loaded row label and avoids matching its shared-column neighbor. With the row labels fixed, assign columns in batches of all \(C\) at fixed \(A\). The variable cost for a column label is proportional to the sum of the assigned loads in classes \((A,C)\) and \((\phi(A),C)\). Each unused label minimizes this sum until the batch completes. These are greedy minimizers of the source objective. Every ordered class now has \(B\) clause ends and \(B\) unary ends.

Fill packets in identical-type pairs. In a pair whose coordinate-zero symbols differ, designate the first packet active for this construction. Write \(k=2^h-1\) for the largest such integer at most \(L/(8\sqrt u)\). In the active packet put clause ends in every odd slot and in exactly \(k\) even slots, chosen as \(0,2,\ldots,2k-2\). Put unary ends in the other even slots. Give the paired packet the complementary roles at each slot. For the remaining packet types, use all clause ends in one packet and all unary ends in its partner. Each ordered class consumes exactly its available numbers of both roles. There is an even number of packets of each type because \(L\mid B\). The usual slot orientation is unchanged.

Make all designated even-slot clauses positive. Also make every other clause positive if its slot \(x>0\), and negative if \(x=0\). This defines the signs of the input CNF. Of the \(M_{\rm unit}=2Bq^2\) unit-component edges, the active packet count is
\[
 P=(1-1/64)M_{\rm unit}/(2L).
\]
In each active packet take the even source tile \(y=2j\). Choose any \(k\)-subset of the \(2k\) even mode indices \(b=2,4,\ldots,4k\) and give each chosen mode exponent one. Put every other exponent at zero. Each candidate is within budget, since its weight is at most \(Pk(4k+1)<p_{-1}\). This produces \(\binom{2k}{k}^{P}=2^{\Theta(M_{\rm unit}/\sqrt u)}\) different tuples.

### Why coefficient extraction does not cancel them

Consider the formal expansion about \(z=0\). The crossed coefficient from even row \(x\) to the \(b\)-th mode of the even tile is
\[
 \frac{\mathcal C(T)}{\mathcal C'(0)}\frac{2^b}{(T+x)^{b+1}}.
\]
It is divisible by \(z\), and its coefficient of \(z\) is \(2^{a+1+b}\) times the odd rational \(-1/(x-1)^{b+1}\), because \(\mathcal C'(-1)/\mathcal C'(0)=-1\). Summing a unary row removes its row form exactly. The \(k\) chosen modes must then come from all \(k\) designated positive rows once each. Odd rows target the other tile. Consequently the lowest coefficient from the selected rows in each active packet contains the permanent of a \(k\times k\) matrix of odd rationals.

**Permanent lemma.** If \(k=2^h-1\) and all entries of a matrix are congruent to 1 modulo 2, its permanent has valuation exactly \(v_2(k!)\). Write the matrix as the all-ones matrix plus an even matrix. In the multilinear expansion, choosing \(j\ge1\) even rows gives contributions divisible by \(2^j(k-j)!\) after assigning their distinct columns. Since \(\binom{k}{j}\) is odd, \(v_2(k!)-v_2((k-j)!)=v_2(j!)<j\). All such contributions have strictly greater valuation than the all-ones term \(k!\). The lemma applies over the rationals with odd denominator. This choice of \(k\) rules out cancellation at the critical order.

It remains to sum the actual column bits. At \(z=0\), an undesignated positive row reads \(-X\) from the preceding slot and hence forces that bit to one. A negative row at slot zero contributes one. Each even source column in an active packet has an odd positive successor, so **all** column bits used by its source modes are fixed to one. The binary column equality simply identifies the two occurrences of its bit. Each remaining free column bit contributes a factor two. Each source factor is now \(S_b=\sum_{j=0}^{L/2-1}j^b\). For positive even \(b\) its valuation is \(a-2\). Indeed for \(n=2^d\), the sums over \(0\le j<n\) are \(2^{d-1}\bmod 2^d\): start at \(d=1\) and pair \(j\) with \(j+2^{d-1}\), using even \(b\).

Let \(E\) be the number of free bits. Put \(K=Pk\). For the **whole product of the closed group contractions**, the coefficient of \(z^K\) on the unit component is nonzero and has exact valuation
\[
 E+\sum_{\text{active packets }p}
 \left[k(a+1)+\sum_{b\ {\rm chosen\ in}\ p} b+v_2(k!)+k(a-2)\right].
\]
All lower coefficients vanish. In particular we have accounted for both summation over internal assignments and possible sign cancellation.

### Retaining a hard parent family

Start with the previous #P-hard positive cubic edge-cover CNF \(G\), with base size \(s_0\). Flip every literal to negative. Complementing all variables preserves the count \(Z(G)\). Place one copy of this cubic formula in every sheet alongside the private unit clauses. Take \(B=2^{\lceil\log_2(s_0+2)\rceil}\) and \(\lambda_*=\lceil\log_2(s_0+2B)\rceil\). Define
\[
 u=\left\lfloor\lambda_* /(131072-24)\right\rfloor,\qquad a=2u,\qquad q=64^a .
\]
Then \(s=q^2(s_0+2B)\) and \(\lceil\log_2 s\rceil=\lambda_*+24u\), giving exactly the required root \(u\). For sufficiently large roots \(L\mid B\). The construction has polynomial size and \(M_{\rm unit}=\Theta(M)=\Theta(s)\). The parent count is \(Z(G)^{q^2}\), from which an integer \(q^2\)-th root recovers the original count. [Cubic parent hardness certificate](https://chatgpt.com/library?file_id=libfile_efde1fa06a1c8191903f19fdb67ce48e&account_id=personal)

Give the cubic component's clauses label \(A\), its degree-two variable rows \(\phi(A)\), and its columns \(C\) in each sheet. The same greedy labeling proof applies when batching vertices of equal degree. The variable rows avoid matching both of their shared-column neighbors. All classes receive the same additional load \(M_0\), the cubic component's base contraction-edge count. Allocate packets separately to the unit and cubic components. This exactly matches the source rounding, since \(2B\) is a multiple of \(L\) and the remaining padded size is \(L\lceil M_0/L\rceil\). Choose zero exponents on every cubic packet.

The cubic part's zero-mode product at \(z=0\) is a positive integer. Each all-negative clause contributes \(1+X_1X_2X_3\), and each variable equality contributes \(1+X_1+X_2+2X_1X_2\), with zero substituted for a missing predecessor. All assignments to its column bits thus contribute positively. Its value is at most \(2^{4M_{\rm hard}}\), by counting its bits and bounding its local factors by 5. This part multiplies the unit component since they share no packets or vertices. Its constant coefficient cannot erase the leading one. The mixed valuation is at most
\[
 4M_{\rm hard}+E+P(2ak+4k^2)<p_{-1}.
\]
Here \(E\le M_{\rm unit}/2\), \(P\le M_{\rm unit}/(2L)\), \(k\le L/(8\sqrt u)\), and the prescribed precision exceeds \(8M(a+1)+24ML/u\). Thus every displayed tuple has a formally nonzero complete product at the actual precision.

### One scheduled noninteger sample witnesses many products at once

Each product is a power series in \(z\) whose degree-\(j\) coefficient is divisible by \(2^j\). This follows for the local kernels by expanding around \(-1\), with factors \(1+2Lz/(-1-d)\) for other grid nodes \(d\), whose linear terms are even. For the selected crossing coefficients the denominator \(x-1+2Lz\) has odd constant, so its reciprocal powers have the same divisibility; the numerator has a leading factor \(2Lz\). Sums, products, coefficient extraction in the modes and Boolean summation preserve the property. Modulo \(2^{p_{-1}}\) the result is therefore a polynomial of degree less than \(p_{-1}\).

For each product, divide the lifted polynomial by its minimum coefficient power of two and reduce modulo 2. The leading-coefficient certificate guarantees a nonzero residue-field polynomial of degree less than \(p_{-1}\). At all but at most \(p_{-1}-1\) of the distinct residue lifts the original complete product is nonzero modulo the requested precision. The source queries \(D+1=M(2L-1)+1\) lifts. At most two are rational integers, and \(p_{-1}=O(ML/u+Ma)=o(D)\). Averaging over the prescribed noninteger list gives **one common sample** at which a \(1-o(1)\) fraction of the \(\binom{2k}{k}^{P}\) products survive. This applies to any prescribed list of the required distinct lifts and the exhibited legal packing. The upper bound on the total budget count gives the matching exponent. [Extension ring](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L10-L55) · [Actual interpolation schedule](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L337-L368) · [Mode coefficients and source forms](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L386-L449)

## 4. What this says about alternative algorithms

Zero pruning alone cannot reduce the enumeration's worst-case exponential order under the exhibited packing. Many different terms can nevertheless have equal values or admit algebraic grouping. The unit component by itself always has exactly one satisfying assignment. On the mixed family its entire contribution to the parent count is also one. An implementation exploiting that fact can dispense with it before forming packets. This is an explicit reason to avoid inferring an inherent time lower bound from the summand count. Likewise, an algorithm can replace Boolean leaf scans. Establishing an optimal worst-case runtime would require an argument about such alternatives. The present result is compatible with the manuscript's subexponential claim and supplies no independent proof of its full ETH conclusion.

## Replaying the exact checks

Use Python 3.10 or later and run the following commands separately in the extracted directory:

~~~sh
python3 replay.py
python3 mixed_check.py
~~~

- The 64-unit-clause control has \(L=4\), eight active packets and two choices per packet. All **256** selected complete products were computed by summing each group's column bits in the extension modulo \(2^{220}\). At the same noninteger lift \(U\), their valuations ran from 70 through 86. Every result also agrees with an independent common-factor computation. All 192 label choices were compared with a second, edge-by-edge greedy score.
- The mixed control added 16 copies of two all-negative cubic clauses sharing three variables. Its ordinary count is \(7^{16}=33{,}232{,}930{,}569{,}601\). At \(U\), the independently contracted cubic background had valuation 12, and all 256 full mixed products survived modulo \(2^{520}\), with valuations 82 through 98.
- A larger \(k=3,\ L=8\) check verified all 20 packet permanents and the pinned-source condition in 32 active packets, certifying the leading coefficients for \(20^{32}\) combinations by factorization. It did not evaluate \(20^{32}\) numerical products.
- The budget census was checked against a second integer dynamic program. The finite examples use reduced grouping and precision parameters. The asymptotic results use the source's radix 64 and its stated precision schedule.
