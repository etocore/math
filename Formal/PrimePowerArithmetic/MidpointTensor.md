# Two cuts determine the cost of changing a congruence

Take three residues modulo $p^n$. Which one is the midpoint? A fixed four-party tensor with a separate linear map for each of the three residues measures the order of the error. The image-size calculation in [ResidueCode](ResidueCode.md) gives the relevant cut. Here we keep the input as a fourth party and also construct the conversions attaining the cut bounds.

**Example.** Let $p>3$, $n=65$ and $h=p^{64}$. Swapping the last two labels changes the required resources even though every pair of distinct labels agrees through 64 digits.

| Ordered labels | Digits satisfying $2b=a+c$ | Anchor rank | Any two leaves vs the rest |
|---|---:|---:|---:|
| $(0,h,2h)$ | 65 | $p^{130}$ | $p^{130}$ |
| $(0,2h,h)$ | 64 | $p^{131}$ | $p^{130}$ |

With the four labels fixed, 131 tensor factors of the first kind produce 130 of the second. This input count is minimal for 130 outputs. The reverse conversion works one for one. For a single output of the second kind from a single input power of the first, exactly $p$ **direct summands** are needed. Direct sums and tensor powers have different costs.

## A common tensor and three independent maps

Let $R=\mathbb Z/p^n$, $n\ge1$. All tensor entries and linear maps may be taken over any field, including characteristic $p$. Arithmetic inside a basis label takes place in $R$. Use an anchor and three leaves in endpoint, endpoint, candidate-midpoint order. Start with

$$
 \sum_{x,y,z\in R} e_{(x,y,z)}\otimes e_{(x,z)}
 \otimes e_{(y,z)}\otimes e_{(x+y,2z)} .
$$

Apply $L_t e_{(u,v)}=e_{u+tv}$ at the three leaves with $t=a,c,b$, respectively. Put $\delta=2b-a-c$ and $r=\min(n,v_p(\delta))$, with $r=n$ for zero. The three labels become

$$
 (X,Y,Z)=(x+az, y+cz, x+y+2bz),\qquad Z-X-Y=\delta z.
$$

The image is exactly $D_r=\{(X,Y,Z)\in R^3:X+Y\equiv Z\bmod p^r\}$. Indeed $\delta R=p^r R$ and once $z$ is chosen the first two equations determine $x,y$. Each fiber has size $p^r$. [MidpointImage.lean](MidpointImage.lean) proves the image criterion for arbitrary integer moduli using the gcd.

The anchor vectors summed over distinct fibers are independent by disjoint support. A map selecting one representative per fiber and killing the others, and a reverse map expanding each representative to its fiber sum, give restrictions both ways with

$$
 T_r=\sum_{d=(X,Y,Z)\in D_r} e_d\otimes e_X\otimes e_Y\otimes e_Z.
$$

Collapsing every member of a fiber to the same vector could instead give zero in characteristic $p$. The specified selection avoids this.

The anchor cut has rank $|D_r|=p^{3n-r}$. At positions $(0,1,1,1)$, the [Gaussian cut formula, Appendix A](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7000-L7048) therefore gives $H=(3n-r)\log_2 p$ for either graph code. Under the additional assumptions in [the filtration calculation](MidpointFrame.md), the normalized variance there equals $9n-2H/\log_2 p$. The tensor calculation below is independent of those assumptions.

## Exact finite conversion theorem

Write $T_r^k$ for a tensor power grouped by party, and $c\cdot T_r^k$ for a direct sum of $c$ copies with the copy index available to **each** party. A restriction is one linear map per party, with no exchange of parties. For $0\le r,s\le n$ and positive integers $k,\ell,c$, define

$$
 A=\ell(3n-s)-k(3n-r),\quad B=2n(\ell-k),\qquad
 C=p^{\max(0,A,B)}.
$$

Then $c\cdot T_r^k$ restricts to $T_s^\ell$ **if and only if** $c\ge C$. In particular the largest output power from one summand is

$$
 \min\left(k,\left\lfloor\frac{k(3n-r)}{3n-s}\right\rfloor\right).
$$

Over the reals or complex numbers the minimum squared Frobenius error divided by the squared target norm is $\max(0,1-c/C)$. The output may have any norm. This statement uses the displayed standard bases.

### Necessary cuts

The anchor cut has one nonzero per row in a unique column. At the cut of the first two leaves against the anchor and last leaf, all $p^{2n}$ rows are nonzero, have disjoint supports, and have $p^{n-r}$ entries each. Ranks multiply under powers and add under direct sums, giving the two bounds $c\ge p^A,p^B$. Each target flattening has equal nonzero singular values. If $c<C$, the binding cut permits at most the fraction $c/C$ of its rank. Projection onto any candidate column space can retain at most that fraction of the squared norm, giving the error lower bound.

### How to certify sufficiency

Partition the target support into $C$ equal parts. For each part, assign every target word a distinct source word. Within that part, each target leaf must be a function of the corresponding source leaf alone. These data are enough. The anchor sends the selected source words to the assigned target words and kills everything else. Each leaf applies its function on basis vectors, extended arbitrarily elsewhere. The copy index chooses the part. Keeping any $c<C$ parts proves the matching error upper bound because each omitted coordinate has coefficient one.

### 1. At least as many input factors, $k\ge\ell$

If $r\le s$, keep only the target words on the first $\ell$ factors and fix the rest to zero using the anchor. Suppose $r>s$. Work in base $p$, least significant digit first. At every position below $r$, **any two** of the digits of $X,Y,Z$ determine the third once the incoming carry is known. The omitted leaf can change at every position. This holds because its coefficient is $1$ or $-1$. Recover it modulo $p$, then compute the next carry. [MidpointDigits.lean](MidpointDigits.lean) proves existence and uniqueness for an arbitrary list of omissions.

On each of the $\ell$ retained factors, keep the low $s$ digits. In positions $s$ through $r-1$, erase one digit per position from the target and complete it by the source congruence. Above these positions keep all digits. The erased target digits are free. There are $\ell(r-s)$ of them.

Each spare factor supplies $3n-r$ independently prescribable digits, for instance both low input strings and all three high strings. Match as many of these slots as possible to the erasures, in a fixed order **before seeing any values**. Omit the leaf of the matched slot at that position, so the missing value can be copied back by the same leaf. Use leaf $Z$ for unmatched positions and store their digits in the direct-sum index. Fix unused supply to zero and fill the low $Z$ digits on spare factors by addition. This is a local decoding of every target. There are

$$
 [\ell(r-s)-(k-\ell)(3n-r)]_+=\max(0,A)
$$

index digits, all independent and uniform across the target support.

### 2. More outputs and weaker or equal congruence, $k<\ell$ and $r\ge s$

Use the preceding erasure rule on $k$ factors with no spares. The index supplies $k(r-s)$ digits and one complete target word for each additional factor. This uses exactly $k(r-s)+(\ell-k)(3n-s)=A\ge B$ digits. Again the parts are equal.

### 3. More outputs and stricter congruence, $k<\ell$ and $r<s$

The low digits of a source word form an addition triple in $G=(\mathbb Z/p^r)^k$. The target uses $J=(\mathbb Z/p^s)^\ell$. A zero exponent means the trivial group. Their logarithmic sizes are $g=kr$ and $j=\ell s$. Each leaf also carries $b=k(n-r)$ or $d=\ell(n-s)$ independent high digits. Thus

$$
 A=2(j-g)+3(d-b),\qquad B=2(j-g)+2(d-b).
$$

**When $b\le d$**, embed $G$ as the multiples of $p^{s-r}$ in the first $k$ coordinates of $J$, with zeros elsewhere. Choose cosets for the first two target lows with representatives $P,Q$. Translate the third low by $P+Q$, so subtracting these representatives preserves addition. Each leaf uses $b$ high digits from its source and fixes the remaining $d-b$ by the index. There are $p^{2(j-g)+3(d-b)}=p^A$ equal parts.

**When $b>d$**, put $q=b-d$. Here $0<q=k(s-r)-(\ell-k)(n-s)\le k(s-r)$. Choose integers $0\le q_i\le s-r$ summing to $q$. Inside $J$ take the subgroup $L$ with factors $p^{s-r-q_i}(\mathbb Z/p^s)$ on the first $k$ coordinates and zero elsewhere. Divide by the indicated powers and reduce modulo $p^r$ to obtain a surjection $\pi:L\to G$ with kernel of size $p^q$.

Choose a pair of cosets of $L$, translating by $P,Q,P+Q$ as above. For each leaf, the low source symbol in $G$ and $q$ of its high digits select an element of its $\pi$-fiber by any fixed bijection. The remaining $d$ digits provide the target highs. The anchor discards triples whose three chosen elements in $L$ fail addition. Every desired target triple survives exactly once because its image under $\pi$ satisfies addition in $G$. This construction needs only the two coset indices. It gives $p^{2(j-g-q)}=p^B$ equal parts and completes the proof.

## Why retaining the anchor matters

If we instead form the **indicator of the image alone** on the three leaves over $\mathbb C$, its tensor rank is $p^r$. Fourier expansion of the congruence indicator gives $p^r$ product terms. Flattening one leaf against the other two has exactly $p^r$ independent rows, one per low residue. This rank increases with $r$, whereas the four-party anchor rank decreases. Forgetting an index changes the conversion question.

## Checks and limits

Run `python3 -B check_midpoint_tensor.py`. It counts 1,366 input label triples. For 237 small power conversions it constructs preimages for 279,378 target terms, checks injectivity in each part, checks leaf locality by building three function tables, and verifies the number and sizes of the parts. The direct-copy theorem and the Frobenius argument are written proofs. The two Lean modules cover the image and the carry decoder. The finite tests do not establish historical priority or prove a general classification of code tensors.

The open arithmetic question is whether the restricted transfer list preserves this extra measurement. The geometric identity here concerns a specified ambient observable. It gives no identification of an unpublished construction and no new bound for abc.
