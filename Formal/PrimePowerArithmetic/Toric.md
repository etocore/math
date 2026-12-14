# Effective Zilber–Pink on a two-dimensional torus

This note treats one family of data in the [mixed target](https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/ZilberPinkConjecture.lean#L164-L245). It gives an exact count from the determinant displacement for a family of curves, then a polynomial bound for **all closed inputs** for this datum using an established theorem of Beukers and Smyth. These are mathematical arguments. Only the elementary denominator certificate in `Toric.lean` was checked in Lean.

## 1. The exact family

Let $A$ have integer rows $(a,b),(c,d)$ with $D=|ad-bc|>0$. In the complex torus $(\mathbb C^\times)^2$ consider the curve
$$
V_A\colon x^a y^b+x^c y^d=1 .
$$
Take special subvarieties to be connected subtori translated by torsion points, including torsion points themselves and the whole torus. The defect of an irreducible subvariety is the dimension of its smallest special container minus its own dimension. An optimal subvariety of $V$ has strictly smaller defect than every strictly larger irreducible subvariety of $V$.

**Result.** There are exactly $2D$ torsion points on $V_A$. All their coordinates have order dividing $6D$. The optimal subvarieties are these $2D$ points and $V_A$ itself. If each exponent has absolute value at most $\delta$, their number is at most $1+4\delta^2$.

**Proof.** A unimodular monomial change of variables puts the first exponent row in the form $(g,0)$ for $g>0$ and the second in the form $(h,k)$ with $k>0$ and $gk=D$. The equation becomes $Y^k=X^{-h}(1-X^g)$. In the Laurent polynomial ring $\mathbb C[X,X^{-1}]$ the right side has a simple zero at $X=1$. Eisenstein at $X-1$ gives irreducibility in the polynomial variable $Y$ and inverting $Y$ preserves it.

Put $u=x^ay^b$ and $v=x^cy^d$. At a torsion point both have modulus one. The two unit circles $|u|=|1-u|=1$ meet at exactly the two primitive sixth roots. Thus $(u,v)$ consists of those two roots in either order. Each pair has exactly $gk$ preimages by the triangular form. The identities $x^{\det A}=u^dv^{-b}$ and $y^{\det A}=v^a u^{-c}$ imply that every preimage is torsion with the stated order bound.

A one-dimensional special subvariety has infinitely many torsion points. Hence the special hull of $V_A$ is the whole torus, with defect one for $V_A$. Its only proper nonempty irreducible closed subvarieties are points. Only the torsion points have defect zero. In the full ambient torus these are also precisely the atypical components. This proves the result.

**Displacement reading.** In the single-label weighted-minor model use $[I_2\mid A]$ with offsets $0,0,T,T$. For $T>\log_2 D$ and every prime $p$, the two data columns score $2T-\nu_p(D)>T$. Every rival basis scores at most $T$. Thus $J-\Delta_p=\nu_p(D)$ and the exact number of optimal subvarieties is
$$
1+2\prod_p p^{J-\Delta_p}.
$$
This uses the full numerical losses. The anonymous-incidence theorem alone supplies no bound on torsion points. For $A$ with rows $(2,1),(1,-2)$, only the prime $5$ contributes, giving ten torsion points and eleven optimal subvarieties.

## 2. Matching the stated mixed definitions

Use the integral Lie lattice on $e_0,e_1,e_2$ with $[e_0,e_i]=e_i$ for $i=1,2$ and $[e_1,e_2]=0$. Take $w=2e_0$. The abelian ideal $E=\langle e_1,e_2\rangle$ is the grade-two part. Take any permitted rational subspace $U_0\subseteq E$ for the field `D.u`. This is a semidirect product, so Jacobi holds. The adjoint of $w$ has eigenvalues $0,2,2$ and the Killing form has sole nonzero entry $2$ at $(0,0)$. Thus the centrality condition holds. The grade-one part vanishes and the grade-zero direction acts faithfully on grade two, forcing the pure parameter to be zero. The period domain consists of all $\mu(z)=-e_0+z$ for $z\in E_\mathbb C$. It is connected and its frame dimension is two.

Every real automorphism satisfying the specified conditions fixes $E$ pointwise and sends $e_0$ to $e_0+t$ for real $t\in E$. Conversely all such translations qualify. The integral group is $\mathbb Z^2$, so an arithmetic subgroup is a finite-index lattice $\Lambda=B\mathbb Z^2$. The orbit relation amounts to translation by $\Lambda+(U_0)_\mathbb C$. Use torus coordinates $\exp(-2\pi i B^{-1}z)$ componentwise. Quotienting by $(U_0)_\mathbb C$ gives the torus with character lattice
$$
M=\{m\in\mathbb Z^2:m^\top B^{-1}u=0\text{ for all }u\in U_0\}.
$$
This lattice is saturated, so it extends by a complement to a basis of $\mathbb Z^2$. In the case $B=I$, $U_0=0$ this is exactly the torus in Section 1.

**Forms.** The frame equation gives a bottom block $H\in\mathrm{GL}_2(\mathbb C)$ and top row $z^\top H$. The transpose of $1+\mathrm{ad}(t)$ moves the frame parameter to $z-t$. Consequently every form of weight $k$ and index $\chi$ is, on frames, a constant times
$$
\det(H)^{-k}\exp(-2\pi i\,\chi_E^\top z).
$$
For a nonzero form the translation law requires $B^\top\chi_E\in\mathbb Z^2$. Conversely each such formula is analytic on the invertible-bottom-block open set, can be defined as zero off that set, and has constant absolute value along real translations of a given frame. It satisfies the required laws. In any allowed sum the characters agree on $U_0$. Factoring out one nonvanishing character leaves a Laurent polynomial on the quotient. Conversely every Laurent polynomial there is realized with weight zero. Thus closed sets are exactly pullbacks of Zariski closed sets in that torus.

**Specials.** A rational Lie subspace meeting the domain cuts out a rational affine subspace in $z$. Its direction contains $U_0$. Conversely the span of $-e_0+z_0$ and a rational direction containing $U_0$ is a Lie subalgebra for every rational $z_0$. After saturation these are precisely torsion translates of connected subtori, since rational offsets exponentiate to torsion and rational directions exponentiate to subtori. Orbit classes are closed irreducible points on the quotient. Special sets are irreducible and the chain dimension is $2-\dim U_0$. Intersections of two specials are finite unions of disjoint specials, as follows by diagonalizing the combined monomial equations over the integers. An irreducible set contained in both lies in one component. Minimizing dimension therefore gives a least special container.

## 3. Every closed input for this datum

Assume the [size and index bounds](https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/ZilberPinkConjecture.lean#L279-L308) have parameter $s$, so $s\ge3$ and $[\mathbb Z^2:\Lambda]\le s$. For cutoff $\delta$ put $L=2s\delta$. A bound for both the count and the weight needed to cut out each optimal subvariety is
$$
C=1+4L+104L^2 .
$$

Choose a Hermite basis $B$ whose entries are bounded by $s$. The integral exponent vectors $m=B^\top\chi_E$ of any input sum lie in $[-L,L]^2$. Every closed input has some finite cutoff by the Noetherian property and the form description above.

In dimension two, clearing negative exponents gives equations of bidegree at most $(2L,2L)$ and total degree at most $4L$. The full torus and empty set are immediate. Otherwise take a finite defining family of nonzero polynomials. Their gcd has at most $4L$ distinct curve factors. After dividing out the gcd there are at most $16L^2$ common zeros. Indeed if a residual equation is a nonzero constant there are none. Otherwise choose one residual equation and a linear combination of the others sharing none of its finitely many irreducible factors. Such a choice exists over the infinite field $\mathbb C$. Apply [plane Bézout](https://www.math.lsa.umich.edu/~wfulton/CurveBook.pdf) to their homogenizations. This bounds the isolated points outside the curve components.

A point on a special curve cannot be optimal. On a nonspecial curve only torsion points can be optimal. The product of the distinct nonspecial curve factors has Newton polygon inside a square of area $4L^2$. No factor is a torsion coset. By [Beukers and Smyth, *Cyclotomic Points on Curves*, §4.1](https://webhomes.maths.ed.ac.uk/~chris/preprints/beukers_smyth.pdf#page=7), this gives at most $22\cdot4L^2$ torsion points. Together with the component and isolated-point estimates this proves the count.

Each curve component is defined by its factor. Each point is cut out by its two coordinate equations. For $\delta\ge1$ these equations have exponents bounded by $2L$. The corresponding indices $B^{-\top}m$ have numerator bounded by $4sL$ and denominator at most $s$, hence are allowed at weight cutoff $C$. In dimension one all exponent differences are multiples of a primitive generator of $M$. The range of these multiples in a nonconstant equation has width at most $2L$, bounding the number of points. The generator has coordinates at most $2L$ whenever such an equation occurs, so the same cutoff applies. Dimension zero and the case $\delta=0$ are immediate, since a zero cutoff permits no nonempty set of rational indices.

Qualitative atypical finiteness follows as well. For an irreducible special input properly inside the ambient special, the input itself covers every atypical component. For a nonspecial curve in dimension two the only atypical components are torsion points. Point inputs have at most one component, and when the input equals its ambient special there are no atypical components.

Finally put $n=s+\delta+1$. Then $C\le30n^4<2^{n+26}-3\le\mathrm{ack}(26,n)$ by [Mathlib's Ackermann identities](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Computability/Ackermann.html) `ack_three` and `ack_succ_right_le_ack_succ_left`. The middle estimate follows by checking $n=4,5,6$ and bounding the successive fourth-power ratio by $(7/6)^4<2$ thereafter.

## Scope of the checks

- `Toric.lean` checks the adjugate denominator argument on integer angle numerators with Lean 4.32.1 and Std.
- `python3 check_toric.py` checks section 1 over a finite grid of matrices using exact congruences. The geometric arguments, the specialization to the source definitions and the general bound in section 3 are prose proofs.
- This treats the specified semidirect Lie lattice with its arithmetic subgroups and rational quotients. Higher-dimensional mixed data, other pure parts and the separate [height-model target](https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/ZilberPinkHeights.lean#L380-L395) remain outside this calculation. No priority claim is made.
