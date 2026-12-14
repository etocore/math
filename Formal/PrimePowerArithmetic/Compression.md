# Rational abc · grouping repeated prime factors

**Scope.** The checked Lean results concern one quantitative input to rational abc. The height inequality and the number-field cases remain outside this proof.

## A sharper estimate for pairwise coprime factors

A prime-power layer profile for a positive integer $x$ tells us the exponent $v=v_p(x)$ of every prime dividing it. The radical retains only the first layer. Fix $r\ge1$. We want
$$
x=w\prod_{k=1}^{r}u_k^k,\qquad \gcd(u_i,u_j)=1\quad (i\ne j).
$$
For each prime with $v>0$ choose $1\le k\le r$ and $q\ge1$ with $kq\le v$. Place $p^q$ in $u_k$ and $p^{v-kq}$ in $w$. The score $(k-1)q$ measures how much of the excess exponent $v-1$ was retained. The residual factor $w$ may share primes with the $u_k$.

Write $v=rm+t$, $0\le t<r$. Choose
$$
(k,q)=
\begin{cases}
(r,m)& t\le m,\\
(\lfloor v/(m+1)\rfloor,m+1)&t>m.
\end{cases}
$$
In the first case $m>0$ and $v-1\le(r+1)m$. In the second case the unused depth $v-kq$ is at most $m$, so the score loses at most $2m$ out of $v-1\ge(r+1)m$. In both cases
$$
(r+1)(k-1)q\ \ge\ (r-1)(v-1).
$$
Multiplying by $\log p$ and summing proves
$$
C_r(x):=\sum_{k=1}^r(k-1)\log u_k
\ \ge\ \frac{r-1}{r+1}\big(\log x-\log\operatorname{rad}x\big).
$$

For comparison, the [MIT source archive](https://math.mit.edu/~drew/alpoge-anon-claude/source/index.html), under `Arithmetic/project-11/src/P/`, states `w475321` in `M41697.lean:87–89` and proves it as `w533247` in `M63695.lean:48ff`. The lower bound there is
$(1-2/r)\log x-\log\operatorname{rad}x$.
Our guaranteed lower bound increases by
$2\log x/(r(r+1))+2\log\operatorname{rad}x/(r+1)$.
An individual assignment in the source may do better than our rule. Retaining the higher score of both assignments preserves the new guarantee. For $r=1200,v=1201$ the source rule scores $1198$ and the new rule scores $1199$. This improves a local estimate. No change in the final abc constant follows here.

For odd $r\ge3$, $v=r+2$ forces a loss of at least two. If $q=1$ use $k\le r$. If $q=2$ at least one depth is unused by parity. If $q\ge3$ the loss is at least $q-1$. Thus the fraction $(r-1)/(r+1)$ is sharp for those $r$ in this model. The source takes even $r=600j$ and sharpness there is a separate question.

## What changes when one prime can occur twice

The [OpenAI manuscript, lines 1504–1532](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L1504-L1532) allows overlapping prime support among the integer factors. Give $m$ copies of the prime to group $r$, and one copy to group $t$ when $t>0$. This attains $v-\lceil v/r\rceil$ exactly. Indeed every group contributes at most $(r-1)/r$ times the depth it consumes, and the integral upper bound is attained. For $r=3,v=5$ the optimum rises from 2 to 3. In the split assignment, only group $r$ can share primes with another group.

## The remaining global step

For a coprime positive triple $a+b=c$, set $H=\log c$, $R=\log\operatorname{rad}(abc)$ and $j\ge2$. If $R\le(1-1/j)H$, then the sum of the three compressed scores satisfies
$$
C_r(a)+C_r(b)+C_r(c)\ \ge\
\frac{r-1}{r+1}\left(\log a+\log b+\frac{H}{j}\right).
$$
An upper estimate strictly below this threshold for all sufficiently large $H$ would exclude such triples. The local calculation gives no such upper estimate.

The source uses a different route to the contradiction. These references all use the same archive and directory.

- `M53227.lean:43–65,89–105` uses the three factorizations in `w970533`. `M41697.lean:96–108` states the constrained data, large-height conclusion `w252312` and implication `w466079`.
- `M56484.lean:90–101` requires pairwise coprime integer evaluations within each row. Its conclusion provides a prime avoiding a specified nonzero integer, with simultaneous vanishing on a space of Witt-coordinate polynomials. `M03901.lean:62–91` uses this with the integer $bc$ and derives a nonvanishing contradiction. Whether the overlap above can be accommodated without losing the size bound is a concrete next question.
- `M09223.lean:24–31,49–54`, `M12451.lean:20,34–35`, `M95433.lean:17–27` and `M51623.lean:25–35` connect this argument to `../Statements/AbcInequalityRationals.lean:15–18,28–30,40`. The stated multiplier for exponent $1+1/(n+1)$ is a tower of three twos above $12n+90$.

## Verification

- Run `lean -DwarningAsError=true Compression.lean` with Lean 4.32.1. The file imports only Std. `capture` proves the individual estimate, `total` its finite sum with natural weights, `sharp` the odd case and `dominates` the comparison rule. `split_exact` and `optimal` prove attainment and optimality with overlaps. The assembly of prime factors and real logarithms above is a pen-and-paper argument.
- Run `python3 check_compression.py` using Python 3.10 or newer. It compares 262,144 local assignments, tests the odd obstruction and verifies the reconstructed factorization and radical inequality in 18,000 cases by integer powers. Neither test imports an external proof.
