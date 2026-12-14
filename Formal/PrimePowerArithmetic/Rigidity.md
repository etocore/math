# Four local rules force the weighted-minor formula

This is a direct argument for the single-label case. It starts earlier than the lattice representation. It applies simultaneously to every finite list of integer columns and **arbitrary real offsets**. The proof here is on paper. [check_rigidity.py](check_rigidity.py) tests the reduction independently with rational offsets.

## Statement

Let $p$ be prime. Give each column $v_i$ of an integer matrix $V$ with $r$ rows an offset $\beta_i$. Require all standard basis vectors to be present among the columns. Fix the same admissible label on every column. Suppose a real score $F$ obeys these four rules on such systems.

1. **Normalization.** For the identity matrix with no extra columns, $F(I,\beta)=\sum_i\beta_i$.
2. **Monotonicity.** An integral unimodular row operation followed by arbitrary integral column combinations cannot increase the score if each new offset is at most the offset of each column used with a nonzero coefficient in that combination.
3. **Translation.** Adding $c$ to every offset adds $rc$ to the score.
4. **Prime scaling.** Replacing $(v_i,\beta_i)$ by $(p v_i,\beta_i+1)$ preserves the score when the result is admissible.

These are `diag`, `mono`, `raise` of `v602443` and `prime` of `w988133` in the [December 12 source](https://math.mit.edu/~drew/alpoge-anon-claude/source/index.html), `Arithmetic/project-zeros/src/P/M64137.lean`, lines 127–129 and 152–181. The local family of `v827334` in `M17294.lean` satisfies these rules at primes. See the [source comparison](traces/README.md).

**Claim.** There is exactly one such score. It is

$$
F(V,\beta)=\max_{|B|=r,\ \det V_B\ne0}
\left(\sum_{i\in B}\beta_i-\nu_p(\det V_B)\right).
$$

The determinant of the empty basis is one. In what follows take $r>0$.

## Step 1. Put every data offset in the same unit interval

Translate to make all offsets nonnegative. Keep track of the translation to undo it at the end. Append a spare identity at offset zero. This costs nothing by monotonicity in both directions, copying the original identity columns and then deleting the copies.

Choose an integer $T\ge\max_i\beta_i$. For each original column put $m_i=T-\lfloor\beta_i\rfloor$ and $f_i=\beta_i-\lfloor\beta_i\rfloor$. Apply prime scaling $m_i$ times. The high columns and offsets are now

$$
w_i=p^{m_i}v_i,\qquad T+f_i,\qquad 0\le f_i<1.
$$

The spare identity keeps every step admissible. The high columns generate an integral lattice $L$ satisfying $p^T\mathbb Z^r\subseteq L\subseteq\mathbb Z^r$, because each original identity column is still present up to a power of $p$. By [Smith normal form](https://math.mit.edu/~rstan/papers/snf_survey.pdf), after unimodular row operations we have

$$
L=D\mathbb Z^r,\qquad D=\operatorname{diag}(p^{e_1},\ldots,p^{e_r}),\qquad
0\le e_1\le\cdots\le e_r\le T .
$$

Any unimodular row operation on the high columns is allowed. Restore the spare identity simultaneously by applying the inverse to its column block, whose offsets all coincide. Both directions satisfy monotonicity.

## Step 2. Only a flag modulo $pL$ matters

For each real $s\in[0,1)$ take the subspace

$$
U_s=\operatorname{span}_{\mathbb F_p}\{w_i\bmod pL:f_i\ge s\}
\subseteq L/pL .
$$

Two high-column families generating the same $L$ and giving the same subspaces for every $s$ have equal scores with the spare identity attached. To prove one direction, duplicate each high column, then apply prime scaling to each duplicate. The copies now generate $pL$ at offsets at least $T+1$, higher than every requested offset. A target column at $T+s$ is an integral combination of source columns at offsets at least $T+s$, up to an error in $pL$. Use those copies to correct the error exactly. Monotonicity bounds the target score by the original one. Interchange the families for the reverse inequality, making new duplicates from the new source.

This is where the common label matters. Combining unrelated labels would not be allowed under the source rule.

## Step 3. Lift the flag without disturbing the Smith factors

Use coordinates $D^{-1}w_i\bmod p$ on $L/pL$. Process the columns in decreasing order of $f_i$. Subtract earlier pivot vectors in increasing order of their pivot rows to clear all previous pivots. Discard zero remainders. Otherwise normalize the first nonzero entry to one, say in row $j$, and record $g_j=f_i$. The inputs span, so all $r$ rows acquire pivots.

Arranged by pivot row, these vectors are the columns of a lower unitriangular matrix over $\mathbb F_p$. At each threshold the columns with $g_j\ge s$ span exactly the corresponding flag subspace. Lift the entries below the diagonal to integers, leaving the diagonal equal to one. Denote the lift by $R$. Since the $e_i$ are increasing, $D R D^{-1}$ is integral lower unitriangular, hence unimodular.

The columns of $D R$ at offsets $T+g_j$ generate $L$ and realize the very same flag. Step 2 replaces the high family by them. Apply the inverse of $D R D^{-1}$ on the rows to turn $D R$ into $D$. Undo prime scaling $e_j$ times on each column. The resulting identity has nonnegative offsets $T+g_j-e_j$, so the spare identity can be dropped. Normalization forces the translated value

$$
rT-\sum_j e_j+\sum_j g_j .
$$

This proves uniqueness. It also gives a way to compute the value without enumerating maximal minors.

## Step 4. Identify the unique score

The displayed maximum has normalization, translation and prime scaling immediately. For monotonicity, write the new matrix as $PVQ$ where $P$ is unimodular and $Q$ integral. Expand a nonzero target minor by Cauchy–Binet. Its valuation is at least the smallest valuation of a nonzero term. In that term $\det P$ is a unit and the minor of $Q$ has nonnegative valuation. Some permutation in this minor of $Q$ has a nonzero product, matching each target column to a different source column with at least its offset. Hence the target basis score is bounded by the matched source basis score. Taking the maximum finishes the proof.

## What this gives for the project

For $[I_2\mid(1,a)^\top,(1,b)^\top]$ with offsets $(0,0,k,k)$, $k\ge0$, the local value is $\max(k,2k-\nu_p(a-b))$ for distinct $a,b$ and $k$ for equality. With the rational rank score $J$ at the trivial valuation, the full loss reaches $k>0$ exactly for distinct points with $p^k\mid a-b$. These are the inputs to [Arithmetic.lean](Arithmetic.lean). With $[I_2\mid A]$ the same argument feeds the [torus calculation](Toric.md).

No entropy estimate, Gaussian assumption, tensor transfer theorem or existence of a global object was needed for local uniqueness. This makes the limitation precise. Every model obeying the four rules agrees on these experiments. Distinguishing stronger models requires testing different labels or constraints coupling places. The proof does not identify the author's intended absolute shtuki or establish any global height inequality.
