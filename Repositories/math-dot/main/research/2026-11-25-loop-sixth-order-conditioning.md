# Sixth-order probes resolve the perfectly symmetric loop

November 25, 2026. Same known four-cycle with four observed pendants and 16 independent positive quadratic/quartic edge parameters as the preceding note. At a=λ=1 the quadratic and quartic jets have exact rank 14. **Adding two specified sixth-degree measurements gives full rank 16 even at perfect symmetry.** If only quadratic and quartic jets are used, asymmetry ε in the last cycle coefficient yields two weak singular values Θ(|ε|). With raw boundary energy measured at amplitudes h,2h,3h, the weakest sensitivity is Θ(h⁴|ε|+h⁶) near (h,ε)=(0,0), for the fixed pulse family below and Euclidean norms.

## Sextic term via the hidden optimizers

For a boundary pulse x let d be the linear harmonic edge drops, B the incidence on hidden vertices, L=Bᵀdiag(a)B and W=BL^(-1)Bᵀ. At amplitude t the actual drops are td+O(t³). The leading correction in hidden voltages is −t³ L^(-1)Bᵀz with z_e=λ_e d_e³. At order six the extra quadratic penalty and the quartic first variation have opposite signs, giving
```
E_6(x) = −(1/2) zᵀ W z.
```
Writing k=Wz, differentiation uses ∂_a_f W=−W_:f W_f: and ∂_a_f d_e=−W_ef d_f. At unit a, put D=15d, P=15W, K=P(λ D³), all integer at integer probes and integer λ. The exact Jacobian sextic rows scaled by 2·15⁸ are
```
(a column f)    K_f² + 6 D_f Σ_e λ_e D_e² P_ef K_e
(lambda column f)  −30 K_f D_f³.
```
At λ=1 the previous two integer null vectors, in its edge and parameter order, are
```
v1=( 2,2,-2,-2,-8, 0,8,0, 7,7,-7,-7,-16,  0,16, 0)
v2=(-2,2, 2,-2, 0,-8,0,8,-7,7, 7,-7,  0,-16, 0,16).
```
The sextic rows evaluated on (v1,v2) for x=(1,−2,−2,0), (1,−2,−1,0) are (−3436627500,3730900500), (−3818664000,0). Their integer determinant is 14247055426932000000. Thus these two extra scalars remove the whole symmetric kernel. A certificate needs no full nonlinear solve.

## How the weak directions scale

Keep a=1 and λ_e=1 except λ_8=1+ε. The quartic derivative's a-block variation is εD_8³ times a linear form in the pulse. This spans at most three polynomial directions, one of which (D_8⁴) is already in the unchanged λ-columns. After their elimination the perturbation has rank at most two. Therefore the 16×16 minor from the preceding note is a polynomial in ε of degree at most two. As its rank at zero is at most 14 it has a double zero; the nonzero result at ε=1 proves that it is exactly ε² times the nonzero certified constant. The two small singular values are O(|ε|) by perturbation from the rank-14 matrix. The determinant and bounded other singular values imply both are Ω(|ε|). This also proves local recovery for this entire family with ε≠0 and ε>−1.

For raw measurements, use x=(1,y,z,0), y,z integers from −2 through 2, at each amplitude h,2h,3h. For each x, a fixed invertible linear transform in the three amplitude slots separates the quadratic, quartic and sextic coefficient weights h²,h⁴,h⁶ with uniform O(h⁸) derivative remainder by analyticity. The full jet map at ε=0 has rank 16 by the certificate, so the transformed Jacobian is bounded below in least singular value by c h⁶ for small |ε|,h (before remainder). Its quadratic/quartic rows separately give c' h⁴|ε|. The remainder O(h⁸) is lower order than their maximum. For the upper bound use a unit vector in the fixed symmetric quadratic/quartic kernel: quadratic term zero, quartic O(h⁴|ε|), sextic O(h⁶). Fixed transforms preserve these orders. This establishes the claimed crossover at |ε|≈h², not a claim about global identifiability, unknown topology, or the specific noise of a physical instrument.

To reproduce: use the previous note's exact B,R,P and first two probe points. Compute K=P(D³), form the two integer rows above, and dot with v1,v2; all integer arithmetic. Primary method overlap is higher-order nonlinear Calderón linearization, e.g. [Cârstea et al., Proposition 1.2 and §2](https://arxiv.org/html/2103.05917); the finite loop certificate and specific weak-direction crossover are the results here.
