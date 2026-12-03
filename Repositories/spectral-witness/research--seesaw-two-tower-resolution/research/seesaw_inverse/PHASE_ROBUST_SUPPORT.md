# Phase-robust finite-noise support from paired seesaw towers

Research note, 9 September 2026. This note specializes the paired normal/anomalous
moment structure of Jianlong Lu, arXiv:2609.00888, to a finite-noise support
question. Lu's moment definitions and mixed Nambu positivity are prior work. The
finite-noise theorem below is a new derivation in this branch, but no literature
novelty or peer-review claim is made.

## 1. Observation model

For one active flavor, put

    x_i = M_i^{-2} in (0,1],
    r_i = |y_i|^2 x_i >= 0,
    p_i = y_i^2/|y_i|^2, |p_i|=1.

Then

    B_n = sum_i r_i x_i^n,
    A_n = sum_i p_i r_i x_i^(n-1/2).

The normal tower is the moment sequence of the positive measure

    mu = sum_i r_i delta_{x_i}.

The anomalous coefficient A_1 obeys, for arbitrary Majorana phases,

    |A_1| <= S := int sqrt(x) dmu(x).                         (1)

This one-sided inequality is the key point: a lower spectral-support certificate
only needs a lower bound on S, so no common-phase assumption is needed for the
competitor class.

## 2. Baseline and target bands

Fix

    c=1/2, 0<h<=1/8,
    mu_0=(1/2)delta_{c-h}+(1/2)delta_{c+h},

with the two baseline Yukawa squares chosen with a common Majorana phase. Thus

    B_n^0=(1/2)(c-h)^n+(1/2)(c+h)^n,
    A_1^0=(1/2)sqrt(c-h)+(1/2)sqrt(c+h)>0.

Let

    J_-=[c-3h/2,c-h/2],  J_+=[c+h/2,c+3h/2].

A competing seesaw spectrum may have any number of sterile states and arbitrary
Majorana phases. Assume only x_i in (0,1], r_i>=0, and the finite noisy data

    |B_n-B_n^0| <= epsilon,  n=0,1,2,3,
    |A_1-A_1^0| <= epsilon.                                  (2)

The complex modulus is used in the last line. No sterile multiplicity is fixed.

## 3. Phase-robust lower certificate

By the reverse triangle inequality and (1),

    S >= |A_1| >= A_1^0-epsilon.                             (3)

Now reuse only the scalar Hermite construction, not the tree-level angular
matching, from the earlier inverse-EFT witness. Let f(x)=-sqrt(x), and H_f be its
cubic Hermite interpolant at a=c-h,b=c+h. The repeated-node remainder gives

    R(x)=f(x)-H_f(x) >= (5/128)(x-a)^2(x-b)^2                (4)

for 0<x<=1, extended continuously to x=0.

For z=(x-c)/h define

    H_+(z)=(2-z)(1+z)^2/4,
    p_+(z)=H_+(z)-(3/2)(z^2-1)^2.

The exact factorizations

    p_+=(z+1)^2(2z-1)(4-3z)/4,
    1-p_+=(z-1)^2(6z^2+13z+8)/4

show p_+ <= 1_[1/2,3/2] globally; reflect for the left band. Hence

    Q_+(x)=H_+((x-c)/h)-192 R(x)/(5h^4)                     (5)

and its reflection Q_- satisfy Q_+<=1_{J_+}, Q_-<=1_{J_-}.

Because R=-sqrt(x)-H_f(x), the coefficient of sqrt(x) in Q_+ is POSITIVE.
Therefore the one-sided lower bound (3) can be inserted directly. The remaining
terms use only B_0,...,B_3. The same explicit raw-coordinate coefficient estimate
as in the earlier Hermite proof gives total uncertainty cost <1800 epsilon/h^4.
At the common-phase baseline the witness integral is exactly 1/2. Thus every
competitor satisfying (2), with arbitrary phases and arbitrary state count, obeys

    mu(J_+) >= 1/2 - 1800 epsilon/h^4,
    mu(J_-) >= 1/2 - 1800 epsilon/h^4.                       (6)

In particular, if

    epsilon <= h^4/7200,                                    (7)

then each band contains at least 1/4 of the normal spectral weight in the
normalization B_0^0=1.

The conclusion is about normal sterile spectral weight, not a unique sterile
particle count. Multiple states or a continuum-like limit may occupy a band.

## 4. Matching phase-valid obstruction

The classical positive alternative

    mu_3=(1/8)delta_{c-2h}+(3/4)delta_c+(1/8)delta_{c+2h}

avoids both target bands and has

    B_n(mu_3)=B_n(mu_0), n=0,1,2,3.                         (8)

Choose all three alternative Majorana phases equal to the baseline phase. This is
a valid seesaw realization, with |y_i|^2=r_i/x_i. Then

    Delta A_1 = (1/8)[sqrt(c-2h)-4sqrt(c-h)+6sqrt(c)
                      -4sqrt(c+h)+sqrt(c+2h)].              (9)

It is one eighth of the fourth centered finite difference of sqrt(x). On
[c-2h,c+2h] subset [1/4,3/4],

    |(sqrt x)''''| = 15/(16 x^(7/2)) <= 120.

The fourfold integral/mean-value representation gives

    |Delta A_1| <= 15 h^4.                                  (10)

Thus an empty-band, fully seesaw-valid competitor exists at error budget
15 h^4. Combining (7) and (10), if epsilon_* denotes the baseline-centered
threshold for forcing positive normal weight in both bands from
{B_0,B_1,B_2,B_3,A_1}, then

    h^4/7200 <= epsilon_* <= 15 h^4.                         (11)

The constants are deliberately conservative; the matched h^4 scaling is the
content. The lower side allows arbitrary Majorana phases. The upper side needs
only one valid competitor, so choosing common phase is sufficient.

## 5. A second, coarser scale: detecting nontrivial Nambu structure

The mixed-Nambu defect

    D_1=B_1 B_0-|A_1|^2

has the exact pair decomposition recorded in README.md. For the two-state common-
phase baseline with B_0=1,

    D_1^0 = c - [(sqrt(c-h)+sqrt(c+h))/2]^2
          = [c-sqrt(c^2-h^2)]/2
          = O(h^2).                                         (12)

So paired LNC/LNV data can detect failure of a single coherent sterile contribution
at an h^2 scale, parametrically earlier than the h^4 scale needed here to force
two localized mass bands.

This distinction is physical. D_1>0 does NOT by itself prove two different masses:
exactly degenerate sterile states with misaligned Majorana phases also give a
positive defect. It certifies nontrivial mass/phase geometry, not mass splitting
alone.

The h^2 scale is sharp for this coarse task. Let

    s0=A_1^0,
    mu_1=delta_{s0^2}

with a common phase. Then B_0 and A_1 match the two-state baseline exactly, while

    B_1(mu_0)-B_1(mu_1)=D_1^0=O(h^2).                       (13)

Thus data consisting only of B_0,B_1,A_1 cannot uniformly distinguish the
baseline from a single coherent sterile state below an error scale comparable to
D_1^0.

We therefore obtain a two-stage information picture for this canonical collision:

    Nambu/coherence detection:  O(h^2),
    two-band mass localization: O(h^4).

No claim is made here that these constants or exponents are minimax-optimal for
every seesaw observation contract or every flavor geometry.

## 6. Research boundary

- Lu's paired moment towers, positivity, recurrences, and finite-rank matrix-pencil
  reconstruction are prior work.
- Hermite interpolation and finite-difference identities are classical.
- The result above concerns finite noisy coefficients, unrestricted sterile
  multiplicity, and arbitrary competitor Majorana phases in one active flavor.
- It is not yet generalized to the full matrix/flavor problem.
- It is not formalized in Lean and has not been independently reviewed.
- No neutrino dataset or phenomenological sterile-mass bound is used.

The next target is the multi-active-flavor analogue, where the scalar phase defect
is replaced by singular-value/exterior-product geometry of the Yukawa vectors.