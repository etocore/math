# A genus-two family with all rational points determined

For each nonzero integer $d$, let $C_d$ be the smooth projective model of

$$
y^2=(x^2+d)\big((x^2+d)^2+1\big).
$$

**Result.** There are two rational points at infinity. There are no affine rational points unless $-d=m^2$ for an integer $m>0$, in which case the affine points are exactly $(m,0)$ and $(-m,0)$. Thus $d=1$ gives two points in total and $d=-4$ gives four. The algorithm is a sign test and an integer square-root test.

This addresses a restricted instance of [the plane height problem](https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/EffectiveMordell.lean#L35-L52) over the rationals. At any affine point the absolute logarithmic heights are $h(x)=\frac12\log |d|$ and $h(y)=0$. The result supplies neither the general number-field estimate nor the [geometric comparison](https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/EffectiveMordell.lean#L101-L121).

## Arithmetic and geometric arguments

1. The monic sextic is squarefree. Over the complex numbers its roots are given by $x^2=-d,-d+i,-d-i$, three distinct nonzero right sides. A double cover of the projective line branched at six simple roots has genus two by Riemann–Hurwitz. In the infinity chart $t=1/x$, $Y=t^3 y$, the equation becomes $Y^2=(1+dt^2)((1+dt^2)^2+t^4)$. At $t=0$ the values are $Y=\pm1$, both smooth. These geometric identifications are in prose. See [Stoll, section 1](https://www.mathe2.uni-bayreuth.de/stoll/papers/CAR-2014-01.pdf#page=1).
2. Write $x=a/b$ in lowest terms and $y=u/v$ with arbitrary nonzero denominators. Put $A=a^2+db^2$. Clearing denominators gives $(ub^3)^2=A(A^2+b^4)v^2$. Taking absolute values and using the fact that a rational square root of an integer is integral gives a square $|A|(|A|^2+|b|^4)$. Its factors are coprime because $\gcd(A,b)=1$. If $A\ne0$, splitting them into squares gives $r^4+|b|^4=s^2$ with positive coprime bases.
3. The impossibility of this last equation is [Fermat’s classical infinite descent](https://kconrad.math.uconn.edu/ross2008/descent1.pdf). For a primitive solution $x^4+y^4=z^2$ with $x$ odd, Pythagorean parametrization gives $x^2+q^2=p^2$, $y^2=2pq$, $z=p^2+q^2$. A second parametrization gives $q=2uv$, $p=u^2+v^2$. Then $p(uv)=(y/2)^2$. Coprimality forces $p, u, v$ to be squares, yielding a smaller solution with hypotenuse $\sqrt p<z$. This proof and its use here carry no claim of mathematical priority.
4. Hence $A=0$ and $u=0$. Coprimality forces $b=\pm1$, so $a^2=-d$. The converse follows by substitution. The crucial global input is the strict descent. A fixed collection of local congruences by itself does not give this proof.

## Formal scope

- In `Mordell.lean`, `MordellFamily.noQuartic` proves the primitive descent. `rational_iff` verifies both directions of the affine classification for integer fraction representatives, including arbitrary denominators for $y$. `infinity_iff` checks the infinity equation at $t=0$. The integer statements hold even when $d=0$, which is excluded from the smooth genus-two family.
- In `PartitionMordell.lean`, `MordellFamily.Observed.intrinsic` transfers the affine equation and its classification to the anonymous score model using `PartitionGeometry.hidden_ring`. With $0,1$ marked, both sides are predicates in the recovered incidence language. This requires all integer points and all prime-power levels. The quantified predicates are semantic definitions, while the square-root algorithm above uses a numerical parameter $d$.
- Lean 4.32.1 with Std checks both files. From a directory containing all three modules run the following.

```sh
lean -DwarningAsError=true -o Arithmetic.olean Arithmetic.lean
lean -DwarningAsError=true -o Mordell.olean Mordell.lean
LEAN_PATH=. lean -DwarningAsError=true PartitionMordell.lean
```
