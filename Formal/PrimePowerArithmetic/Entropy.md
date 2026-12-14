# A sharp half-entropy bound for the minor scores

**Result.** For the equal-label scores and their mixtures under a common random offset vector, the weighted inequality in the source holds with coefficient **one half** on the entropy term and with zero slack. No smaller universal coefficient works for this class. The claim concerns this particular class of scores. The proof below is a written argument using classical matrix scaling and Hadamard's inequality. It carries no claim of priority.

## The precise comparison

Let $V$ be an integer matrix with $r$ rows and the identity among its columns. Let $B$ range over nonsingular sets of $r$ columns and write $d_B=|\det V_B|$. Define

$$
M_0(t)=\max_B \sum_{i\in B}t_i,\qquad
M_p(t)=\max_B\left(\sum_{i\in B}t_i-\nu_p(d_B)\right).
$$

Take an integrable real random vector $Z$ indexed by the columns, of fixed law independent of the input offsets $\beta$. No independence between coordinates is required. Use the **same law** at every place. Put $J(\beta)=\mathbb E M_0(\beta+Z)$ and $\Delta_p(\beta)=\mathbb E M_p(\beta+Z)$. The deterministic case $Z=0$ uses the local score forced in [Rigidity.md](Rigidity.md) and the rational maximum for $J$.

There exist nonnegative weights $w_{ji}$ supported on the nonzero entries of $V$, with row sums one and column sums forming a subgradient of $J$ at $\beta$, such that for every finite prime set $S$,

$$
\sum_{p\in S}\log p\, (J-\Delta_p)
\le \sum_{j,i}w_{ji}\log|V_{ji}|+\tfrac12 H(w),\qquad
H(w)=-\sum_{j,i}w_{ji}\log w_{ji}.
$$

Sum only on positive weights. The same weights work for every $S$. Compare `w492976`, `w082968`, `w049128` and `w988133.star` in [the source archive](https://math.mit.edu/~drew/alpoge-anon-claude/source/index.html), `Arithmetic/project-zeros/src/P/M64137.lean`, lines 139–151 and 173–181. The displayed source inequality has coefficient one and an arbitrary positive slack.

## Proof

**1. Couple the maximizers.** Choose the first global maximizing basis $B$ in a fixed order for each realization. The choice is measurable because there are finitely many bases. Evaluating the local maximum at this same basis gives

$$
0\le M_0-M_p\le\nu_p(d_B),\qquad
\sum_{p\in S}\log p\,(M_0-M_p)\le\log d_B.
$$

Taking expectations bounds the entire left side by $\mathbb E\log d_B$. Also $s_i=\Pr(i\in B)$ is a subgradient. Indeed at $\beta'$ the old basis is still a candidate, giving $J(\beta')\ge J(\beta)+s\cdot(\beta'-\beta)$. This handles ties.

**2. Scale a single determinant.** Fix a selected square matrix $A=V_B$. Set to zero every entry not lying on a nonzero permutation product. All nonzero determinant terms survive, and the remaining support is a union of perfect matchings. Denote the result by $C$. Apply [Sinkhorn–Knopp, 1967](https://msp.org/pjm/1967/21-2/pjm-v21-n2-p14-p.pdf) to the matrix of entrywise squares, which has total support. This gives positive factors $u_j,v_i$ with $q_{ji}=u_j C_{ji}^2 v_i$ doubly stochastic.

The matrix $D=\operatorname{diag}(\sqrt{u}) C \operatorname{diag}(\sqrt{v})$ has every row of norm one. Hadamard's determinant inequality gives $|\det D|\le1$. Therefore

$$
\log|\det A|\le-\tfrac12\left(\sum_j\log u_j+\sum_i\log v_i\right)
=\sum_{j,i}q_{ji}\log|A_{ji}|+\tfrac12 H(q).
$$

The equality follows by multiplying $\log q_{ji}=\log u_j+2\log|A_{ji}|+\log v_i$ by $q_{ji}$ on its support and summing.

**3. Average.** For each basis extend its $q$ by zero outside $B$. Put $w=\mathbb E q$. Its row sums are one, its column sums are $s_i$, and its support is permitted. Concavity gives $\mathbb E H(q)\le H(w)$. Combine the three bounds.

## Sharpness with just two columns in addition to the identity

Take $V=[I_2\mid A]$, with $A$ having rows $(1,1)$ and $(1,-1)$. Give the identity zero offsets and the last two columns offsets two. Use $Z=0$ and $S=\{2\}$. Then $J=4$ and $\Delta_2=3$ since $|\det A|=2$ and all mixed bases score at most two.

The global maximizer is unique, forcing column sums $(0,0,1,1)$. Every allowed positive entry therefore sits on an entry of absolute value one. The size term vanishes, and $H(w)\le 2\log 2$. The left side is $\log 2$. A coefficient below $1/2$ fails even with arbitrarily small positive slack. Equal weights on the four entries of $A$ attain equality.

## What this changes

The local law and the entropy comparison can both be obtained in this restricted setting without the full tensor construction. Even a whole family of correlated random offsets passes the comparison. So matching this inequality does not identify a unique global model. The harder question is whether the source's filtration operations across different labels admit the common random-offset representation required by Step 1. The argument neither assumes that for the full source nor supplies the simultaneous prime-avoidance step in [the abc argument](Compression.md).

[check_entropy.py](check_entropy.py) verifies exact two-row specializations and the sharp example independently of numerical logarithms. For $A$ with rows $(a,b),(c,d)$, let $u=|ad|$ and $v=|bc|$. Taking diagonal weights $u/(u+v)$ and off-diagonal weights $v/(u+v)$ makes the right side exactly $\log(u+v)$, including the case of one vanishing product by continuity.
