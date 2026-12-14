# Rational abc and the three marked points on the line

The [rational target](https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/AbcInequalityRationals.lean#L15-L40) asks for an explicit multiplier at each exponent $1+1/(n+1)$. Take a primitive positive sum $a+b=c$, ordered so $a\le b$. Put

$$
R=\operatorname{rad}(abc),\qquad A=\operatorname{rad}(a),\qquad D=\operatorname{rad}(bc).
$$

Then $R=AD$. [Abc.lean](Abc.lean) specifies the radical as the least positive integer under divisibility containing every prime of its input. The usual product of distinct primes satisfies this property by unique factorization. The Lean proof constructs the least cover by gcd and proves uniqueness without a product formula.

## What the layers give

At a labelled prime $p$ the first level reads support and the third level detects a cube. In Lean, `reads_cover` and `reads_cubefree` give the precise predicates. The sum itself can be read using `Plus`. Define

$$
E=\prod_p p^{\max(v_p(bc)-2,0)}.
$$

For each $p$ the exponent in $D^2E$ is at least that in $bc$. Since $c\le 2b$,

$$
c^2\le 2bc\le 2D^2E.
$$

The theorem `weighted` allows any positive $E$ containing these excess layers and any split $R=AD$ with $A\mid a$. Two consequences follow.

- If both $b$ and $c$ are cube-free, $E=1$ works by coprimality. Then $c\le\sqrt2 R$ with no restriction on the depth of $a$. See `incidence_abc`.
- For $d=n+1\ge1$, the sufficient condition $E^d\le A^{2d}R^2$ gives $c\le\sqrt2 R^{1+1/d}$. See `depth_budget`. Lean checks the integer inequality after raising to $2d$.

## Why neither shortcut solves the problem

**A fixed linear bound fails.** Take $a=1$, $c=3^{2^n}$ and $b=c-1$. Repeated squaring gives $2^{n+1}\mid b$. Writing $b=2^{n+1}t$ gives $R\le 6t$, so $2^nR<3c$. Theorems `ratio_family` and `no_linear_abc` prove this for every $n$ and rule out every fixed multiplier at exponent one. This is a standard example.

**The sufficient condition also fails with arbitrary slack in the constant.** At $d=3$ let $a=1$, $c=2^{n+2}=4t$, $b=c-1$ and $t=2^n$. Then $A=1$, $R\le 2b<8t$ and every admissible $E$ is divisible by $t$. Thus $E^3/R^2>t/64$. The theorem `budget_obstruction` constructs a counterexample for every proposed constant $K$ in $E^3\le K R^2$. This refutes the proposed route at exponent $4/3$. It leaves abc itself untouched.

**The information lost is explicit.** For minimal $E$, let $U$ be the product of primes occurring exactly once in $bc$. Then $D^2 E=bcU$ by checking each exponent. Consequently

$$
\frac{c^2}{R^2}=\frac cb\frac{E}{A^2 U},\qquad 1<\frac cb\le2.
$$

Keeping $U$ turns the proposed bound into an equivalent formulation of the height problem up to the factor two. This identity is a written calculation. A proof needs an independent reason that the sum constrains the balance between single and repeated factors. [Compression.md](Compression.md) compares two concrete ways to retain information about repeated factors.

## The link with Vojta

Take $x=a/c$ on the projective line and the reduced divisor $B=[0]+[1]+[\infty]$. The height of $x$ is $\log c$. Its reduction hits $B$ at a finite prime exactly when that prime divides $a$, $b$ or $c$. Counting each such prime once gives the truncated sum $N^{(1)}(B,x)=\log R$. The degree of $K_{\mathbb P^1}+B$ is one. With standard height representatives the cube-free case gives

$$
h(x)\le N^{(1)}(B,x)+\tfrac12\log 2 .
$$

Omitting a fixed set of finite primes adds at most the sum of their logarithms to the right side. This is a restricted calculation for the three-point case. The conversion to heights is in prose. See [Vojta on truncated counting](https://library.slmath.org/books/Book37/files/vojta.pdf#page=23). The higher-dimensional inequalities, exceptional sets and the number-field bounds in the source need additional arguments.
