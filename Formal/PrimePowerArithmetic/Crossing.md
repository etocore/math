# What the square explains about the arithmetic proofs

**Reading of the evidence, December 15, 2026.** The best candidate I can locate for a common arithmetic definition is a system of filtrations with Gaussian rank laws, linked to all primes by one bound on their combined losses. It is constructed from a tensor obstruction. The [Witt paths](WittPaths.md) explain how much arithmetic survives in a particular local block. Earlier midpoint examples test how much survives after further restrictions.

## Public evidence and its limits

- In the [December 7 announcement](https://x.com/__alpoge__/status/2130080183470411888) ([mirror](https://nitter.gq/__alpoge__/status/2130080183470411888)), Alpöge mentions a key definition and lists a candidate for absolute shtuki among the results. The post does not equate the two.
- The [Strassen reference](https://x.com/__alpoge__/status/2131996806007664780) is terse. The [December 14 follow-up](https://x.com/__alpoge__/status/2132615618272886987) explicitly indicates relevance of an independently posted OpenAI paper on Euclidean geometry. The numerical deductions below use the separate preprint *Arithmetic tensor geometry* (ATG), pinned at [0a7d702](https://github.com/openai/math/tree/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026).
- [Peter Scholze's December 14 edit](https://mathoverflow.net/questions/518553/would-a-shtuka-over-operatornamespec-bbb-z-prove-effective-results-in-numbe) reports that Alpöge told him the definition of shtukas is absent from the Lean release. Scholze describes his own possible approach separately. [Andrew Sutherland's verification](https://math.mit.edu/~drew/alpoge-anon-claude/) concerns the 41 published statements. Neither identifies the intended definition.
- The [community reading guide](https://github.com/jrobert1430-cyber/alpoge-dec14-reading-guide) already singles out the four-cycle. A [separate source map](https://github.com/futurepaul/bitcoinmath/blob/f62383b94bed8f1b9aa046204716dce232238a28/rhofloor/sketches/blueprints/alien_hunter_6c/ALPOGE_PROOFS_6C.md#L38-L46) discusses both comparison tests. The exercise below is to compare their quantifiers and derive an explicit rate. No claim of priority or historical influence is intended.

## Follow the definitions into arithmetic

The rational $abc$ construction at [M14770:8–10](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M14770.lean#L8-L10) and the [ERH construction](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-zeros/src/P/M44547.lean#L17-L34) both start with `w423685.w549186` and apply `v452872`. The [export audit](traces/README.md) explains the difference between an import and a proof reference. The following are direct source locations in the numbered project.

| Stage | What is supplied | Source |
|---|---|---|
| Crossing | Exponentially many signed boundary networks are needed in a modular approximation test | [M32970:11–34](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M32970.lean#L11-L34), [M91195:9–11](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M91195.lean#L9-L11) |
| Euclidean plane | A minimal functional in a closed family, with a Liouville bound for prime-power representatives | [M19771:13–14](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M19771.lean#L13-L14), [M82827:13–51](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M82827.lean#L13-L51) |
| Filtered model `v827334` | A unit-mass rational model with partition flags, Gaussian intersection laws on the specified pairs, disjoint products and local scores | [M27339:26–32](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M27339.lean#L26-L32), [M17294:38–65](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M17294.lean#L38-L65) |
| Comparison at primes | Multiplying a column by $p$ and increasing its offset by one preserves the local score. One inequality controls all selected primes together | [M64137:173–181](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M64137.lean#L173-L181) |
| Arithmetic structure `v746865` and degree | Lifts, valuation shifts, rank-preserving residue maps, bounds for failures to commute with images and an additive degree | [M27266:64–68](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M27266.lean#L64-L68), [M32461:26–63](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M32461.lean#L26-L63), [M33392:44–58](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M33392.lean#L44-L58), [M35315:13–15](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M35315.lean#L13-L15) |

The Liouville condition explains why primes enter. Integer tensors of controlled size can have different representatives modulo different prime powers. If the combined modulus dominates the sizes by enough, the representatives cannot all have cost far below the given lower bound on the nearby functionals. Passing from this condition to the filtered model requires further theorems in the release.

To see what the model measures, take the columns $(1,b)$ with the same admissible label, shifts $(0,t)$ with $t\ge0$, and $b$ a positive integer. The global integral gives $J=t$ by nesting and centering. The [single-label calculation](Rigidity.md) gives $\Delta_p=\max(0,t-v_p(b))$. Hence

$$
 \sum_p (J-\Delta_p)\ln p=\sum_p \min(t,v_p(b))\ln p .
$$

For $b=12$ this is $\ln 6$ at $t=1$ and $\ln 12$ at $t=2$. Across all columns the `star` inequality bounds the weighted sum of defects for each finite set of primes by one admissible matrix cost plus an arbitrarily small error. The formula for one row is elementary. The constraint on **simultaneously** realizing many rows and primes is the substantive extra condition.

## Comparing two modular tests

**Proposition.** Fix at least two sites, finite dimensions and integral tensors $X,Y$ in the given bases. The unrestricted signed test `w451035` with `w724855.v233276` is equivalent to $X\preceq_{\rm M}Y$ in ATG. This is an equivalence of relations on this domain. It does not identify the two constructions of functionals or the full arithmetic theories.

The definitions are at [M64375:38–82](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M64375.lean#L38-L82) and [ATG 925–949](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L925-L949). Write powers for tensor powers. Signed local maps have entries in $\{-1,0,1\}$. The first test requires, for every $\eta>0$ and real $C\ge1$, for all sufficiently large $n$, uniformly for every real $\theta$, a representation

$$
 \left\|\theta X^n-\sum_{j=1}^J 2^{-h_j} A_j Y^n-Z\right\|_\infty\le e^{-Cn},
 \qquad J\le e^{\eta n}.
$$

Each $A_j$ is a tensor product of signed local maps, $h_j\ge0$ is an integer, and $Z$ is integral. The threshold as a function of $C$ is unrestricted. The ATG test asks for each $\epsilon>0$ and integer $c\ge1$, for all sufficiently large $n$, that

$$
 X^n=P+2^{cn}G+L,\qquad G\text{ integral},\qquad \|L\|_\infty\le 2^{-cn}.
$$

Here $P$ is a restriction of at most $2^{\epsilon n}$ direct copies of $Y^n$ by dyadic maps whose entries have absolute values and denominators at most $2^{O(n)}$.

**Signed to ATG.** Choose $\eta=\epsilon\ln(2)/2$, $\theta=2^{-cn}$ and $C=2c\ln(2)+1$. Multiply through by $2^{cn}$. The error is at most $e^{-n}2^{-cn}$. Let $M=\max(1,\sum_i|Y_i|)$, so any signed contraction has entries bounded by $M^n$. Choose an integer $D$ with $D\ln 2\ge 2c\ln 2+\eta+\ln M+1$. The sum of the discarded terms with $h_j>Dn$ after scaling has entrywise absolute value at most $e^{-n}2^{-cn}$. Absorb each remaining factor $2^{cn-h_j}$ in one local map on its own summand. The heights are linear, and the two errors together fit the ATG bound.

**ATG to signed.** Fix $\eta,C$, take $\epsilon=\eta/(2\ln 2)$ and choose a positive integer $c$ with $c\ln2\ge C+\ln\max(1,\|X\|_\infty)+1$. Replace $\theta$ modulo one by $m2^{-cn}$, where $m=\lfloor 2^{cn}(\theta-\lfloor\theta\rfloor)\rfloor$. The integral part times $X^n$ and the resulting $mG$ are integral. Rounding and the scaled $L$ together cost at most $2e^{-n}e^{-Cn}$.

On each summand absorb $m2^{-cn}$ in one local map. Group signed binary digits of each local matrix by bit position. Linear height gives $O(n)$ signed matrices per site. For $d$ sites, distributing products costs $O(n^d)2^{\epsilon n}\le e^{\eta n}$ terms eventually. Nonnegative total bit positions give integral tensors because $Y$ is integral. The negative positions are exactly the permitted dyadic weights. The threshold is independent of $\theta$, as required. Compare ATG's related wire-template expansion at [ATG 1344–1411](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1344-L1411).

**Boundary check.** With one symbol at each of two sites, $X=1$ and $Y=1/2$ pass the ATG test by scaling a map by $2^n$. Each signed term has magnitude at most $2^{-n}$, so the signed test fails at $\theta=1/2$ and $\eta<\ln2$. Integrality matters. The release's monotonicity requirement at [M64375:134–139](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M64375.lean#L134-L139) indeed uses integral inputs. We have not proved a polynomial threshold in $C$ for the restricted variant.

## An explicit lower bound for both four-cycle tests

This deduction uses two results from ATG as inputs, [Euclidean flats for modular comparison](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1279-L1281) in dimension two and **Modular approximation of shared labels** at [ATG 2024–2064](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2024-L2064). Its authors already use the shared-center and entropy argument for opposite terminals at [ATG 2492–2523](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2492-L2523). We apply the full theorem, since one test below has just **one bit of divisibility**. We have not independently verified the proofs of the ATG theorems.

With vertices $0,1,2,3$ in cyclic order on the unit square, let
$$
 Y_N(x)=\mathbf 1[x_0=x_2,\ x_1=x_3],\qquad x_i\in[2^N].
$$

A term uses $t$-bit labels on sides $01,23$ and $(N-t)$-bit labels on $03,12$, for any $0\le t\le N$ chosen separately in each term. Multiply four signed local tables and sum over all edge labels to obtain $T_j$. Thus $\|T_j\|_\infty\le 2^{2N}$. Each term has a further factor $2^{-h_j}$ for an arbitrary integer $h_j\ge0$.

**Claim.** In either test of [M32970:24–34](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M32970.lean#L24-L34), for **every** integer $C\ge1$ and **every** $N\ge4096$, a successful approximation requires $J>2^{2N/5}$. More precisely, the lower bound on $\log_2 J$ is $(\sqrt 2-1)N-O(1)$ for the small phase and $(\sqrt 2-1)N-O(\log N)$ for the half phase. These are lower bounds only.

| Test | Phase $2^{-q}$ | Allowed entry error before scaling |
|---|---|---|
| `w026558` | $q=CN$ | $2^{-2CN}$ |
| `w856709` | $q=1$ | $2^{-CN}$ |

### Bound the denominators and the relative error

Suppose a representation succeeds modulo integers, with $J\le 2^N$ since larger $J$ already suffices. Multiply by $2^q$, and discard terms with $h_j>q+5N$. Their total contribution after rescaling is at most $2^N2^{2N}2^{-5N}=2^{-2N}$ at each entry. We now have

$$
 Y_N=Z+G+L,\qquad Z\in 2^{-5N}\mathbb Z,\quad
 G\in 2^q\mathbb Z,\quad \|L\|_\infty\le3\cdot 2^{-N}
$$

entrywise. This includes the original scaled error, at most $2^{-N}$ or $2^{1-N}$ respectively. The integer correction can have arbitrary magnitude.

Put $s=q/(q+5N)$, $d=\lceil\log_2(1/s)\rceil+6$, $m=N-d$. Restrict each **output** to the same $2^m$ symbols, retaining all internal wires. Here $m>0$ for $N\ge4096$. The target becomes $Y_m$ with $2^{4m}$ entries of which $2^{2m}$ are ones. Suppressing the restriction in the notation gives

$$
 \frac{\|L\|_F}{\|Y_m\|_F}\le 3\cdot 2^{-d},\qquad
 \alpha=\log_2\left(1+3\frac{\|L\|_F}{\|Y_m\|_F}\right)
 \le \frac{9}{\ln 2}2^{-d}<s/4.
$$

This output restriction is useful even for $C=1$. It keeps the relative error small compared with the remaining weight $s$ in the half-phase case. In ATG take radix 2, $B=5N$, $Q=q$, $\beta=1-s$ and $\tau=1-\alpha-\beta>3s/4$.

### Use the geometry of the two diagonals

The square has half-perimeter 2. Each shared bit on a pair costs the distance between its ends ([ATG 175–186](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L175-L186)). All allowed products cost $2N$ regardless of the split $t$. The sum is a restriction of their direct sum, so the supremum of the spectral values satisfies $\mathcal P_2(Z)\le 2N+2\log_2 J$ by [ATG 294–300](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L294-L300). Here $J>0$ and $Z\ne0$ as the target has a unit entry and the error is smaller than one.

The target has cost $w=2\sqrt2\,m$. In the ATG excess bound $\chi$, choose the square center. For each diagonal the sum of distances to the center equals its full length. **Both excess costs are consequently zero**, even though the entries of $G$ need not be small. With ternary Shannon entropy $h$ in bits the theorem yields

$$
 \tau\big(2\sqrt2\,m-\mathcal P_2(Z)\big)
 \le 2h(\tau,\alpha,\beta).
$$

Since $h(\tau,\alpha,\beta)=h_2(s)+s h_2(\alpha/s)\le s(\log_2(1/s)+\log_2 e+1)$, putting $u=\log_2(1/s)$ gives
$$
 \log_2 J\ge(\sqrt2-1)N-\sqrt2\,d-\frac{h(\tau,\alpha,\beta)}{\tau}
 \ \ge\ (\sqrt2-1)N-\sqrt2(u+7)-\frac43(u+5/2).
$$

Here $\ln 2>2/3$ by the first four terms of the power series for $-\ln(1-1/2)$. For the small phase $u\le\log_2 6$. For the half phase $u=\log_2(5N+1)$. This proves the asserted rates.

For an explicit common threshold, $u<15+(N-4096)/2048$ for $N\ge4096$ by the value and derivative at 4096 and concavity. Replacing $\sqrt2$ by $3/2$ in the loss gives an intercept at 4096 below $57$ and slope below $0.014$. Both are strictly covered by $(\sqrt2-1-2/5)N>0.014N$. [Exact rational checks](check_witt_paths.py) verify the constants. The source already proves the first existential statement separately. This application gives one choice of exponent and threshold for **both** tests.

### Why individual cut ranks miss the issue

For an individual flattening, a singleton cut of the target has log rank $N$. Each adjacent pair versus the other adjacent pair gives $2N$. Grouping opposite vertices gives zero. For the two extreme resources $t=0,N$ each adjacent cut attains $2N$ on one of them, and the singleton cuts have value $N$ on both. Their direct sum therefore meets every individual cut demand. Its spectral cost is at most $2N+2$, strictly below $2\sqrt2 N$ for $N\ge3$. Allowing a different winning summand at each cut hides the obstruction. ATG discusses this issue at [ATG 561–579](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L561-L579). The release makes the strict four-point inequality explicit at [M64375:150–151](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M64375.lean#L150-L151).

The common midpoint matters here as the center of the two diagonals. Identifying the arithmetic middle of three unlabeled residues, as in [the transfer experiment](TransferSymmetry.md), is a separate question. The [Witt path calculation](WittPaths.md) gives a way to test the additional information supplied by labeled transformations.
