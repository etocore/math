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

For odd $r\ge3$, $v=r+2$ forces a loss of at least two. If $q=1$ use $k\le r$. If $q=2$ at least one depth is unused by parity. If $q\ge3$ the loss is at least $q-1$. Thus the fraction $(r-1)/(r+1)$ is sharp for those $r$ in this model. The source takes even $r=600j$. The next section identifies sharp cases there.

## Two even budgets and infinitely many sharp cases

Use the coprime assignment above and optimize the score $G=(k-1)q$ over $1\le k\le r$, $1\le q$, $kq\le v$. The largest fraction of $v-1$ that can be guaranteed uniformly in $v$ depends on $r$.

| Budget $r$ | Exact fraction | Worst depth $v$ | Attaining $(k,q)$ | Score |
|---|---|---|---|---|
| 600 | $300/301$ | 603 | $(301,2)$ | 600 |
| 1200 | $1199/1201$ | 12011 | $(1091,11)$ | 11990 |

The first budget used directly for rational abc in the cited source is $r=1200$. The general lower bound is sharp here. To see how to find a candidate, set $v=(r+1)m+1$. For $q=m$, taking $k=r$ gives equality in the general bound. For $q=m+1$ the remainder must equal $m$ to avoid a better score, which requires $m+1\mid r-1$. For $r=1200$, take $m=10$ since $1199=11\cdot109$. Check all alternatives with $q\le20$ by evaluating $(\min(r,\lfloor v/q\rfloor)-1)q$. Larger $q$ give at most $v-q\le11990$. This proves optimality at this depth.

For comparison, $r=600$ allows a modest improvement. At $v=603$, a single copy gives at most 599, two give at most 600, and $q\ge3$ gives at most $603-q\le600$. To guarantee $300/301$ for every depth, write $v=600m+t$ with $0\le t<600$. For $m\ge600$ choose $(k,q)=(600,m)$. The desired bound is equivalent to $300(t-1)\le299m$, which holds since $t\le599$. For $1\le v<360000$, an exhaustive check finds a witness among $q\in\{m,\ldots,m+6\}$ with $q>0$ and $k=\min(600,\lfloor v/q\rfloor)$.

Run `lean -DwarningAsError=true Even.lean` to verify both upper bounds, attaining witnesses and the large-depth argument in Lean 4.32.1. The remaining finite check for 600 uses `python3 check_even.py`. It covers all 359,999 positive depths below 360,000. The first successful offsets $q-m=0,1,2,3,4,5,6$ occur 180000, 179273, 708, 13, 2, 2 and 1 times respectively.

### Nine residue classes of the source parameter

The same obstruction works infinitely often. Set $r=600j$ and suppose
$$
j\equiv3\pmod7,\qquad j\not\equiv5,9\pmod{11}.
$$
For every such $j$, take $v=6r+7$. The choice $(k,q)=(r,6)$ gives exactly $6(r-1)$. If $q\le6$, increasing $k$ cannot improve it. If $q\ge13$ use $v-q\le6(r-1)$. For $7\le q\le12$ a larger score would require $q+(v\bmod q)<13$.

- At $q=7$ the remainder is 6 because $r\equiv1\bmod7$.
- At $q=8,9,10,12$ the remainder is 7 because each divides $3600$.
- At $q=11$ the remainder is $(3j+7)\bmod11$. It is zero or one exactly in the two excluded classes.

This proves exact sharpness on nine classes modulo 77 by the Chinese remainder theorem. It makes no assertion that these are all sharp classes. See `sharp_progression` and `attained_progression` in [Even.lean](Even.lean). With `capture` they show that changing how each prime is assigned independently to a single group cannot improve the worst-case fraction there. A stronger argument could still exploit simultaneous restrictions on $a,b,c$.

## What changes when one prime can occur twice

The [OpenAI manuscript, lines 1504–1532](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L1504-L1532) allows overlapping prime support among the integer factors. Give $m$ copies of the prime to group $r$, and one copy to group $t$ when $t>0$. This attains $v-\lceil v/r\rceil$ exactly. Indeed every group contributes at most $(r-1)/r$ times the depth it consumes, and the integral upper bound is attained. For $r=3,v=5$ the optimum rises from 2 to 3. In the split assignment, only group $r$ can share primes with another group.

## The remaining global step

See [the common-frame calculation](CommonFrame.md) for the exact rank of the base intersection in the residue argument and the compatibility test for several shears.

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
