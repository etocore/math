# Multi-active-flavor projection of the paired seesaw towers

Research note, 9 September 2026. This is a direct algebraic consequence of Lu's
paired moment definitions and is recorded to identify the correct next inverse
problem. It is not claimed as a new result in the literature.

## 1. Exact projected scalar tower

Let there be m active flavors. Put

    x_i=M_i^{-2},
    u_i=sqrt(x_i) y_i in C^m.

Then Lu's normal and anomalous towers can be written

    B_n=sum_i x_i^n u_i u_i^dagger,
    A_n=sum_i x_i^(n-1/2) u_i u_i^T.

For any nonzero complex flavor probe z define

    b_n(z)=z^dagger B_n z,
    a_n(z)=z^dagger A_n conjugate(z).

Writing w_i=z^dagger u_i gives exactly

    b_n(z)=sum_i x_i^n |w_i|^2,
    a_n(z)=sum_i x_i^(n-1/2) w_i^2.                         (1)

Thus every flavor direction produces a one-active-flavor paired tower with
positive normal residues r_i(z)=|w_i|^2 and Majorana/Nambu phases
p_i(z)=w_i^2/|w_i|^2 when w_i is nonzero.

In particular

    |a_1(z)| <= s(z):=sum_i sqrt(x_i)|w_i|^2.               (2)

Equation (2) is just triangle inequality, but it is the exact one-sided input
needed by the phase-robust Hermite support witness in PHASE_ROBUST_SUPPORT.md.

## 2. Directional support certificate

Suppose a chosen baseline has two nearby supports x_-=c-h,x_+=c+h and, after
normalizing by b_0(z), equal projected normal weights in a flavor direction z.
If the two projected anomalous contributions are coherent in the baseline, then
the baseline saturates (2). For finite noisy observations of

    b_0(z),...,b_3(z), a_1(z),

the scalar theorem applies to the projected positive measure

    mu_z=sum_i |u_i^dagger z|^2 delta_{x_i}.

Competing UV spectra may have arbitrary sterile multiplicity and arbitrary complex
Yukawa vectors. Their projected phases need not align. The lower proof still uses
only |a_1(z)|<=s(z).

Consequently a multi-flavor experiment can seek a flavor probe z for which the
projected normal spectrum has appreciable weight in the states of interest and
the baseline anomalous contributions are sufficiently coherent. The certificate
then proves projected normal spectral weight in the target mass bands, not a
unique UV Yukawa matrix.

## 3. The observable Nambu defect and what it does not separate

For each z define

    D_1(z)=b_1(z)b_0(z)-|a_1(z)|^2 >=0.                     (3)

Also define the unobserved positive sqrt moment s(z). Then the identity

    D_1(z)=[b_1 b_0-s^2] + [s^2-|a_1|^2]                   (4)

splits the defect into two nonnegative pieces.

The first is the weighted variance of sqrt(x):

    b_1 b_0-s^2
      =sum_(i<j) r_i r_j (sqrt(x_i)-sqrt(x_j))^2.

The second is phase/Nambu incoherence:

    s^2-|a_1|^2
      =sum_(i<j) 2 r_i r_j sqrt(x_i x_j)
         [1-cos(phi_i-phi_j)].

Thus D_1(z) is an observable measure of combined mass and Nambu-phase geometry.
It cannot by itself distinguish mass splitting from phase misalignment. This is
why a positive defect can reject a single coherent contribution at O(h^2) without
already localizing two separate masses.

## 4. Coherence loss enters the localization margin

Let the baseline directional positive sqrt moment be s_0(z), and define

    gamma_z=|a_1^0(z)|/s_0(z) in [0,1].                     (5)

The phase-robust lower witness replaces the unknown s(z) by the observable lower
bound |a_1(z)|. Relative to a fully coherent baseline it therefore loses

    s_0(z)-|a_1^0(z)|=(1-gamma_z)s_0(z).                    (6)

The Hermite coefficient multiplying this one-sided sqrt information scales like
h^{-4} in the two-band collision. Hence a fixed O(1) coherence loss can overwhelm
the h^4 collision margin. The useful quantity for multi-flavor optimization is
not simply the largest |a_1| or the largest normal rate; it is the combination of
projected spectral weight, collision geometry, noise, and Nambu coherence.

This observation suggests a concrete optimization problem:

    choose z to maximize the certified band-weight margin

subject to the measured covariance of the projected B and A coefficients. A
rescaling z->lambda z must transform the covariance consistently and cannot create
information.

## 5. Relation to exterior-product geometry

For two sterile states, linear independence of their active-flavor Yukawa vectors
is measured by the Gram/exterior invariant

    ||u_1 wedge u_2||^2
      = ||u_1||^2 ||u_2||^2-|u_1^dagger u_2|^2.             (7)

This is distinct from the scalar projected phase defect in (3). Equation (7)
measures whether the active-flavor coupling directions themselves are independent;
D_1(z) measures the mass/phase geometry seen through one probe z.

The next theorem should combine these two sources of information rather than
collapse everything into one scalar kappa. A likely route is to use several probes
z or a matrix-valued polynomial witness and then control the resulting singular
values/exterior powers, paralleling the collision machinery in finite-Weil.

## 6. Claim boundary

- Equations (1)-(7) are algebraic consequences of the paired moment representation.
- The one-direction support theorem is inherited from PHASE_ROBUST_SUPPORT.md after
  projection; no independent multi-flavor minimax theorem is claimed yet.
- No assertion is made that gamma_z or the wedge invariant is directly measured
  without propagating the experimental covariance of A_n and B_n.
- No neutrino dataset or sterile-mass exclusion is analyzed here.