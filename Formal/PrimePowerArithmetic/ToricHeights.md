# Height check for irreducible inputs at level one

This is a written corollary for the two-torus in [the main note](Toric.md). Fix $U_0=0$, level $N=1$ and the full integral translation group $\Lambda=\Gamma=\mathbb Z^2$. Use $\theta=(1,x,y)$ with the torus coordinates of Section 2. The relevant [height definitions](https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/ZilberPinkHeights.lean#L348-L388) measure degrees and coefficient magnitudes with one auxiliary algebraic parameter.

**Claim.** Assume $V$ is irreducible and closed, and admits the specified integer cutout of size $b$. Then every optimal subvariety has an integer cutout of size at most $242b^6$, and there are at most $1+11b^2$ optimal subvarieties.

**Coordinates.** The three coordinates are forms of weight zero, with integral characters $0,(1,0),(0,1)$ in the two torus directions. They separate translation orbits projectively. Their cone is the open locus $X_0 X_1 X_2\ne 0$. Laurent equations can be cleared and homogenized, so these coordinates realize the stated model at size three.

**Proof.** The parameter condition forces $b\ge1$. A point, the whole torus, or a special irreducible curve has only itself as optimal subvariety. Its own input equations suffice. In the remaining case $V$ is a nonspecial curve. By Section 3 of the main note its proper optimal subvarieties are exactly the torsion points.

Let $\eta$ be the input parameter and $K=\mathbb Q(\eta)$, of degree at most $b$. The cone equations hold at every nonzero scalar multiple of $(1,x,y)$. Expanding in the scalar, some nonzero coefficient polynomial in $K[x,y]$ vanishes on $V$ and has degree at most $b$. Otherwise the cutout would contain the whole torus. The curve is an irreducible component in the torus of that polynomial's zero set. Its factor has Newton polygon area at most $b^2/2$, by the degree triangle. The [Beukers–Smyth bound, §4.1](https://webhomes.maths.ed.ac.uk/~chris/preprints/beukers_smyth.pdf#page=7) gives at most $11b^2$ torsion points.

For a torsion point of order $m$, its coordinates generate the full cyclotomic field of order $m$ over $\mathbb Q$, since they generate the cyclic group of that order. The [cyclotomic degree theorem](https://www-users.cse.umn.edu/~garrett/m/algebra/notes_2023-24/20.pdf) gives degree $\varphi(m)$. Its orbit over $K$ therefore contains at least $\varphi(m)/b$ points. Every conjugate satisfies the original equations and is torsion. Hence $\varphi(m)\le11b^3$.

The product formula for Euler's totient gives $m\le2\varphi(m)^2$. Indeed each prime-power factor of $m/\varphi(m)^2$ is $p^{2-e}/(p-1)^2$ for $p^e$ exactly dividing $m$. This is at most one except for $2^1$, which contributes two. Thus $m\le242b^6$.

Choose a primitive $m$th root $\xi$ as the output parameter, certified by $T^m-1$. Write the coordinates as $\xi^i,\xi^j$ with $0\le i,j<m$. The two homogeneous equations $X_1-T^i X_0=0$ and $X_2-T^j X_0=0$, evaluated at $T=\xi$, cut out this singleton orbit. Their total degrees including the parameter are at most $m$ and all coefficients have magnitude at most one.

**Scope.** The argument covers the irreducible-input portion of the height inequality in these fixed coordinates. A bound on defining equations for arbitrary irreducible components of a reducible input requires additional work. This does not establish the universal model, special-domain equation, level, or height requirements. The proof is independent of the Lean denominator certificate.
