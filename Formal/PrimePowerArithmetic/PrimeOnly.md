# Arithmetic from prime congruences alone

**Theorem.** On a copy of the entire integer line, mark $0$ and $1$. Suppose the only observations are anonymous layers $E_i(x,y)$ for congruence modulo each prime, with every prime represented. Then fixed first-order formulas define the graphs of addition and multiplication on the original points. No observation modulo $p^k$ with $k>1$ is required. Even the layer identifiers can be removed if one keeps the [ternary relation below](#one-bit-per-triple).

The arithmetic construction is a written proof. [Collapsed.lean](Collapsed.lean) and [PrimeRows.lean](PrimeRows.lean) verify the reduction from saturation bits to ternary incidence and the recovery of the prime layers. The key is to recognize the **exponent** of a prime power by looking at prime factors of its two neighbors. We then do arithmetic in one finite field at a time.

## The line and the small layers

All sets of layers below are abbreviations for predicates. Equality or inclusion of two such sets means a universal test on a single layer variable. Layers are compared by equality of their binary relations, so repeating a layer has no effect. We write $p$ for a layer when reasoning about its actual modulus.

Point identifiers may also repeat. Two points coincide when they agree in every layer. If the step-one displacement bit is supplied instead, it says $x\ne y$ and $E_i(x,y)$ together, as in [Arithmetic.lean](Arithmetic.lean). Equality of all bit rows recovers coincidence. For distinct values in the same parity class, test the parity layer against the second value. For opposite parities, test it against a point two units from the first. Adding coincidence back gives the reflexive $E_i$.

Two points are neighbors exactly when **no** layer relates them. Indeed the only integers without a prime divisor are $\pm1$. The layers for 2 and 3 are identifiable by having exactly two and three classes respectively. For three classes, require three pairwise inequivalent witnesses with every point equivalent to one of them. In the three-class layer, orient neighbors by the cycle from the class of $0$ to that of $1$ to the remaining class and back. This defines $S(x,y)$ meaning $y=x+1$. In particular $-1$ is the predecessor of $0$.

## Exponent detection

Fix any layer $q$ other than 2 or 3. Let $P_q$ consist of the points related to $0$ by no layer other than possibly $q$. In integer coordinates this is precisely $\{\pm q^m:m\ge0\}$, including both units. For $x\in P_q$ form

$$
H(x)=\{p:E_p(x,1)\ \lor\ E_p(x,-1)\}.
$$

When $x=\pm q^m$, this is the prime support $H_m$ of $q^{2m}-1$. Take $H_0$ to be all primes.

**Lemma.** $H_m\subseteq H_n$ exactly when $m\mid n$.

Divisibility gives the inclusion by factoring a difference of powers. The zero cases follow because every nonzero integer has finite prime support. For positive $m,n$ suppose we have inclusion but $m\nmid n$. Put $d=\gcd(m,n)$, choose a prime $\ell\mid m/d$ and set

$$
a=q^{2d},\qquad L=1+a+\cdots+a^{\ell-1}.
$$

Every prime $t\mid L$ divides $q^{2m}-1$, hence $q^{2n}-1$. The order of $q$ modulo $t$ divides $2d$, so $a\equiv1\pmod t$. Thus $L\equiv\ell\pmod t$ and $t=\ell$. For odd $\ell$, writing $a=1+b\ell$ gives

$$
L\equiv\ell+b\ell\sum_{j=0}^{\ell-1}j\equiv\ell\pmod{\ell^2}.
$$

For $\ell=2$ the odd square $a$ is $1$ modulo 4, giving $L\equiv2\pmod4$. Thus the only prime factor of $L$ occurs once. This contradicts $L>\ell$.

It follows that $H(x)=H(y)$ exactly when the two exponents agree. Within $P_q$ the other point with the same $H$ is therefore the negative of $x$. From now on $-x$ for $x\in P_q$ abbreviates this definable operation.

## Multiplication on a progression

Let $G_q$ be the points of $P_q$ congruent to $1$ modulo 3. Thus $G_q=\{g^m:m\ge0\}$ where $g$ is the unique choice of $q$ or $-q$ congruent to $1$ modulo 3. For $x=g^a$ and $y=g^b$ use

$$
D_q(x,y)=\{p\ne q:E_p(x,y)\ \lor\ E_p(x,-y)\}.
$$

Away from $q$, this detects the prime factors of $x^2-y^2$. Factoring out $q^{2\min(a,b)}$ gives $H_{|a-b|}$ with $q$ removed. The exponent gap zero still gives all layers except $q$, distinct from every positive gap.

For $x,y,z\in G_q$ impose

$$
D_q(x,1)=D_q(z,y),\qquad D_q(y,1)=D_q(z,x),\qquad
z=1\ \Longrightarrow\ x=y=1 .
$$

With $z=g^c$, the equalities give $a=|c-b|$ and $b=|c-a|$. If $c\ne a+b$, they force $c=b-a=a-b$, hence $c=0$ and $a=b$. The last condition excludes the spurious cases. Conversely $c=a+b$ satisfies all three tests. This defines $z=xy$ on $G_q$.

## Arithmetic modulo a prime and on the whole line

For each layer $p$ other than 2 or 3 choose a layer $q$ different from $2,3,p$ such that **every nonzero class modulo $p$ meets $G_q$**. This condition says that for every point outside the class of $0$ there exists an $E_p$-equivalent point in $G_q$.

Such a choice always exists. The [multiplicative group of the finite field is cyclic](https://www.math.colostate.edu/~pries/467/Judson12.pdf#page=372), so choose a generator $r$ modulo $p$. By the Chinese remainder theorem and [Dirichlet's theorem, Theorem 18.1](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf#page=1), some prime $q$ satisfies $q\equiv r\pmod p$ and $q\equiv1\pmod3$. Its powers cover all nonzero classes. These theorems establish existence only. The formula quantifies over layers and checks the covering condition directly.

- To test $xy\equiv z\pmod p$, if either factor is in the zero class require $z$ in that class. Otherwise take representatives in $G_q$ of the classes of $x,y$, multiply by the preceding formula and test the result against $z$ using $E_p$. Every admissible $q$ gives the same answer.
- To test $x+y\equiv z\pmod p$, if $x$ is in the zero class require $E_p(y,z)$. Otherwise require points $u,v$ with $S(u,v)$, $xu\equiv y$ and $xv\equiv z$ modulo $p$. These exist precisely for the desired sum because $x$ is invertible in the field.

In each case require the test for every $p$ other than 2 or 3. A nonzero error cannot be divisible by infinitely many primes. This defines both integer operations, including signed inputs. The formulas use no variable-length chains and no quantification over sets.

## One bit per triple

Suppose instead that the data consist of the single symmetric relation

$$
R(x,y,z)\quad\Longleftrightarrow\quad
\exists p\ \text{prime with }x\equiv y\equiv z\pmod p .
$$

This convention includes repeated arguments. Point equality is recoverable even with duplicate identifiers. The points $t$ with $\neg R(x,t,t)$ are precisely the neighbors of $x$, and distinct integers have distinct neighbor sets.

Fix $x$ and write $N_{xy}=\{z:R(x,y,z)\}$. Among these rows, the minimal nonempty ones under inclusion are exactly the single prime residue classes through $x$. Indeed each row is a union of such classes, and the class modulo $p$ occurs by taking $y=x+p$. Different primes give incomparable classes through $x$ since the gap $p$ belongs only to the class for $p$. This also rules out the full row $N_{xx}$ as minimal. It suffices to compare rows at the same base. The Lean formulation compares all bases. This gives the same minimal rows, since no congruence class modulo another prime can be contained in a single class modulo this prime, by the Chinese remainder theorem.

Two minimal rows at arbitrary bases have the same modulus exactly when they are equal or disjoint. Distinct moduli give intersecting classes by the Chinese remainder theorem, and the classes cannot coincide since a pair at distance one modulus cannot agree modulo the other. Thus a minimal row at $0$ codes a prime. The relation $E_p(x,y)$ holds when a minimal row at $x$ with that same modulus contains $y$. Substituting these formulas eliminates all layer variables.

## Scope and prior work

The input is an infinite structure with all integer points. The theorem gives definability, with no guarantee of a bounded number of probes on finite data. An ordered adjacent pair can serve as the marked points by measuring coordinates from the first toward the second. This gives a sufficient observation scheme. It does not establish minimality among all possible binary or ternary encodings.

Denis Richard's [1989 paper on successor and coprimeness](https://doi.org/10.2307/2274815) proves definability of all arithmetical relations restricted to signed prime powers. The present language additionally compares arbitrary pairs modulo a common prime. The proof above derives its restricted product directly and makes no claim of historical priority.
