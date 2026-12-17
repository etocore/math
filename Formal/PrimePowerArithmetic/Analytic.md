# Two zeta quotients from partitions of a Galois group

[ArtinReduction.lean](ArtinReduction.lean) checks the incidence-map identities below. Representation theory, Galois theory and the analytic deductions are written arguments. The method explains why the two parts of the [Dedekind target](https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/DedekindConjecture.lean#L10-L24) fit together. It does not independently prove general Artin holomorphy or ERH.

## The graph behind the compositum

Put two number fields $K,M$ in a common finite Galois extension $L/\mathbb Q$. Let $G$ be its group, $H$ the subgroup fixing $K$ and $J$ the subgroup fixing $M$. Set $I=H\cap J$ and $T=\langle H,J\rangle$. Then $L^I=KM$ and $L^T=K\cap M$.

Form a bipartite graph. On the left are cosets $gH$, on the right cosets $gJ$. Each $gI$ joins $gH$ to $gJ$. The connected components correspond to $gT$, since walking in the graph amounts to multiplying on the right by elements of $H$ or $J$. Write $P_U=\mathbb C^{G/U}$ with its permutation action.

Send a pair of vertex functions $(f,h)$ to the edge function $f(gH)-h(gJ)$. The kernel consists exactly of a common value on each connected component. These are `descends`, `on_join` and `kernel` for the two equivalence relations on $G$. Left translation respects both partitions, and `equivariant` checks that pullback commutes with the edge map. Taking $W$ to be its cokernel gives an exact sequence

$$
0\longrightarrow P_T\longrightarrow P_H\oplus P_J
\longrightarrow P_I\longrightarrow W\longrightarrow0.
$$

Thus $W$ is an actual representation with character $\chi_I-\chi_H-\chi_J+\chi_T$, where $\chi_U$ denotes the permutation character. The trivial multiplicity is $1-1-1+1=0$ by transitivity and semisimplicity. By Artin formalism, $L(s,P_U)=\zeta_{L^U}(s)$, including ramified factors. Hence for $\Re s>1$,

$$
L(s,W)\,\zeta_K(s)\zeta_M(s)=\zeta_{KM}(s)\zeta_{K\cap M}(s).
$$

If the nontrivial irreducible constituents have entire Artin functions, the required entire multiplier is $L(s,W)$. For the ordinary quotient with $K/k$ finite, take a Galois closure over $k$ and use the complement of the constants in $P_H$. Its function multiplied by $\zeta_k$ gives $\zeta_K$. Both deductions use the same analytic input. See [Artin L-functions and induction, lectures 23–24](https://mathweb.ucsd.edu/~ebelmont/786-notes.pdf#page=82).

## A concrete nonnormal example

Take $K=\mathbb Q(\sqrt[3]2)$ and $M=\mathbb Q(\zeta_3\sqrt[3]2)$ for a primitive cube root of unity $\zeta_3$. The splitting field has degree six by Eisenstein and the nonreal root of unity. The group is $S_3$, and $H,J$ are distinct transposition subgroups. The three vertices on each side and six edges form a connected six-cycle. Thus $\dim W=6-3-3+1=1$. Its trivial multiplicity is zero, so $W$ is the sign representation. The fixed field of $A_3$ is $\mathbb Q(\sqrt{-3})$.

Here the multiplier is the entire Dirichlet function $L(s,\chi_{-3})$, since the nontrivial quadratic character has conductor three. In this case the compositum identity follows unconditionally from classical abelian theory. Likewise any abelian Galois closure gives only one-dimensional constituents, covered by Hecke theory. See also [Brauer on zeta quotients](https://matwbn.icm.edu.pl/ksiazki/aa/aa24/aa2438.pdf).

## What the argument leaves out

[Artin holomorphy](https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/ArtinHolomorphy.lean#L42-L60) asks for the analytic property used above in full generality. The [ERH target](https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/ExtendedRiemannHypothesis.lean#L8-L14) asks for zero location for the pole-cleared Dedekind zeta function. Entire continuation alone does not locate zeros. Each local Frobenius action on inertia invariants has finite order, so its eigenvalues have modulus one. The Euler determinants cannot vanish at $z=(Nv)^{-s}$ when $\Re s>0$. That local observation gives no convergence of the infinite product in the critical strip. Even the trivial group case of the quotient argument gives only $1$ as multiplier and no information on the zeros of $\zeta_{\mathbb Q}$.
