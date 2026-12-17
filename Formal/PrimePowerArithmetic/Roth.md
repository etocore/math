# Effective Roth in degree two

**Scope.** This is an independent Lean 4.32.1 formalization of an elementary [Liouville approximation argument](https://www-users.cse.umn.edu/~garrett/m/mfms/notes_2013-14/04b_Liouville_approx.pdf). It covers either real root of every integer quadratic irreducible over the rationals. It leaves degree three and above, and the subspace theorem, unresolved in this project.

Take integer coefficients with $A\ne0$, a root $t$ of $A t^2 + B t + C = 0$, an integer numerator $x$, and a positive integer denominator $y$. Define

$$
H=|A|+|B|+|C|,\qquad K=H+|A|,\qquad m=n+1,\quad n\ge0.
$$

When $B^2-4AC$ is a nonsquare, the conclusion over the reals is

$$
 y>K^m \quad\Longrightarrow\quad
 \left|t-\frac{x}{y}\right|>y^{-2-1/m}.
$$

For $t^2=2$, one can use $K=4$. A certificate modulo 3 rules out a square discriminant since $8\equiv 2\pmod 3$.

## What Lean proves

`QuadraticRoth.lean` imports only Std. The host of the root is an arbitrary linearly ordered commutative ring equipped with the Lean.Grind instances and decidable strict order. The proof does not need division or fractional powers in that ring.

- `QuadraticRoth.separation` proves $1\le K y |x-ty|$ whenever the integer form $N=Ax^2+Bxy+Cy^2$ is nonzero.
- `QuadraticRoth.square_descent` proves a rational square root of an integer is integral, by descent on the denominator. A zero of $N$ would give $(2Ax+By)^2=(B^2-4AC)y^2$. Thus `noRoot_of_discriminant` rules out all rational roots for a nonsquare discriminant.
- `effectiveQuadraticRoth` uses the no-rational-root premise. `roth_of_discriminant` supplies it from the discriminant, and `sqrtTwo` supplies the explicit quadratic example. Their denominator-cleared conclusion is $1<y(y|x-ty|)^m$.

The estimate follows by writing $e=x-ty$ and $N=e(Ae+y(2At+B))$. At the root, $(2At+B)^2=B^2-4AC\le H^2$. For $|e|\le y$ the second factor has magnitude at most $Ky$, while $|N|\ge1$. For $|e|>y$ the claimed bound follows immediately.

## What the partitions contribute

`PartitionRoth.lean` imports Arithmetic and QuadraticRoth. The formula `squareDiscriminant` uses the reconstructed addition and multiplication relations and two marked points. It asks for witnesses to $B^2=z^2+4AC$, using two doublings. The theorem `PartitionRoth.discriminant_iff` proves this equivalence for the exact full score family, allowing repeated and scrambled identifiers. Its negation gives the integer nonvanishing in `noRoot_from_incidence`. The theorem `roth_from_incidence` combines that input with the independent estimate.

The absence of a witness is a logical condition on the entire structure. Failure to find one in a sample cannot certify it. The real root, numerical size cutoff and ordered-ring estimate are separate inputs to the argument.

## Comparison with the announced target

The [MIT archive](https://math.mit.edu/~drew/alpoge-anon-claude/source/index.html) contains `Arithmetic/project-11/src/Statements/EffectiveRoth.lean`. Its statement allows arbitrary degree $d\ge2$ and uses a coefficient-dependent threshold on the natural logarithm of the denominator.

The following real-number conversion and threshold comparison are mathematical arguments outside the Lean files. Over the reals, take the positive $m$-th root of $1<y(y|x-ty|)^m$ and divide by $y^2$ to obtain the displayed exponent. An irreducible quadratic over the rationals has no rational root. At degree two the source threshold factor $T$ exceeds $m$, directly from its definition. As $H\ge1$ and $K\le2H$, its hypothesis gives

$$
\log y\ge T(1+\log H)>m\log(2H)\ge m\log K.
$$

Consequently the smaller cutoff here suffices throughout the quadratic part of that statement. The usual degree-$d$ norm argument supplies exponent $d$, which no longer yields the required uniform family of exponents in higher degree.

## Reproduction

With the three Lean files on one import path, run the following from their directory.

```sh
lean -DwarningAsError=true -o Arithmetic.olean Arithmetic.lean
lean -DwarningAsError=true -o QuadraticRoth.olean QuadraticRoth.lean
LEAN_PATH=. lean -DwarningAsError=true PartitionRoth.lean
```

The axiom reports for the displayed results list only `propext`, `Classical.choice` and `Quot.sound`.
