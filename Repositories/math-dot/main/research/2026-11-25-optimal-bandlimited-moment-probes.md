# Optimal bounded-band probes when lower moments are unknown

November 25, 2026. Follow-up to the quartic-probe experiment. This is a transfer of **classical optimal-design mathematics**, not a new canonical-moment theorem or an improvement to the order of the two-source resolution law. The new-to-this-work outcome is a closed-form optimal sampling prescription in the local, phase-preserving Fourier observation model under a specified bandwidth and RMS cost.

## The observation model and exact optimum

For an observation frequency ω=Ωx, put x in [-1,1]. Let the normalized sampling distribution ν satisfy Eν x²=r. Equal-precision observations of the complex phase allow a local moment coefficient of order m to be profiled against all lower moment coefficients. The dimensionless information left after projecting out those nuisance directions is
```
J_m(ν) = inf_{deg q<m} Eν |x^m − q(x)|².
```
This is a local linear model: fixed total precision, independently weighted measurements, and unknown lower moment directions in the Taylor expansion. The factors i^j in the Fourier expansion are harmless for a symmetric design: even and odd monomials are orthogonal and the same-parity signs can be absorbed in the real coefficients. If complex-valued nuisance coefficients are allowed the optimum is unchanged, since the real target gives no benefit from the imaginary part of q. The information in physical units is multiplied by Ω^(2m), and by (m!)^(-2) if estimating the raw moment rather than its Taylor coefficient.

For every integer m≥2 and 0≤r≤1,
```
max_{ν: E x²=r} J_m(ν) = 4^(2−m) r(1−r).
```
There is an optimal symmetric (m+1)-frequency design for 0<r<1; support, weights and exact replay follow below. The cases r=0 and r=1 are supported on {0} and on {−1,1}, respectively, and give zero. Edge-only probing famously maximizes an unprofiled raw high moment; it can yield **zero** profiled information because x³=x on its support.

## Upper bound: Hankel pivot and canonical moments

J_m is concave in ν as an infimum of linear functionals and unchanged by reflection, so symmetrize without loss. Let h_m be its squared monic orthogonal-polynomial norm, the Schur complement of the lower-degree Gram block. If that block is singular, ν has at most m−1 support points and J_m=0. More generally any support of size ≤m also gives zero.

Use the Hankel determinant ratio calculation in Holger Dette's [Canonical moments, orthogonal polynomials with application to statistics](https://eldorado.tu-dortmund.de/bitstream/2003/5212/1/14_02.pdf), proof of Theorem 2.8. For canonical moments p_j and q_j=1−p_j on [-1,1] it gives
```
h_m = 4^m p_(2m) ∏_{j=1}^{2m−1} p_j q_j .
```
Symmetry gives p_1=1/2 and p_2=r because with mean zero the admissible second moments run from 0 to 1. Each further interior factor is at most 1/4 and p_(2m)≤1. This yields the upper bound. The unconstrained r=1/2 Chebyshev case is classical; Dette §3.4 and [Dette–Melas–Shpilev](https://arxiv.org/abs/1205.6283) locate the overlap with polynomial model discrimination. This use of a prescribed second moment is a specialization of the known canonical-coordinate formula itself, not a priority claim. The Fourier source-collision prior is [Liu–Ammari](https://arxiv.org/abs/2212.00536), which concerns the cubic separation law, not the proposed weighting under the above nuisance model.

## An explicit attaining design

Take the spectral measure at e_0 of the (m+1)×(m+1) symmetric zero-diagonal Jacobi matrix with off-diagonals sqrt(b_j), j=1,…,m. For m=2 put b=(r,1−r). For m≥3 take
```
b_1=r, b_2=(1−r)/2, b_3=…=b_(m−1)=1/4, b_m=1/2 .
```
All are positive on the interior. The elimination pivots of I−J start at 1 and 1−r, are 1/2 thereafter until the last, which is 0. Thus I−J is PSD by an LDL factorization with no division by the final zero. Sign-change conjugation gives I+J PSD as well, so the spectral measure is supported in [-1,1]; it is symmetric by the same conjugacy and its second moment is b_1=r. Irreducibility implies simple eigenvalues and nonzero e_0 coordinates. The monic recurrence P_(j+1)=xP_j−b_j P_(j−1), with P_0=1, P_1=x, gives P_j(J)e_0=sqrt(b_1⋯b_j)e_j for j≤m. This gives J_m=∏b_j, exactly the upper bound.

For m=3, the frequencies are ±Ω and ±Ω sqrt(r/2). Allocate total sampling mass r/(2−r) to the edges and the rest to the inner pair, divided uniformly within each sign pair. Direct certificate: with z=x², a=r/2, the residual after removing linear nuisance has squared norm E[z(z−a−1/2)^2]. The pointwise difference from the affine upper bound a²+(1/4−a)z is (1−z)(z−a)^2. The proposed law is supported on the zeros of that difference, and its residual is orthogonal to x. This also proves uniqueness among symmetric cubic designs for interior r. At r=1/3, matching a uniform scan's RMS, the sharp information is 1/18 versus 4/175 under uniform sampling: 175/72 ≈ 2.43× in squared local signal, or ≈1.56× in amplitude. Both keep the cubic separation exponent.

## Exact finite replay and next proof obligation

The following checks the Gram Schur complement by exact fractions, independently of the canonical-moment formula, for 156 degree/RMS pairs, as well as the cubic masses and the support certificate.

```python
from fractions import Fraction as F

def verify(m,r):
    b = [r,1-r] if m == 2 else [r,(1-r)/2] + [F(1,4)]*(m-3) + [F(1,2)]
    work = [F(1)] + [F(0)]*m
    moments = [F(1)]
    for step in range(2*m):
        nxt = [F(0)]*(m+1)
        for i in range(m):
            nxt[i+1] += work[i]
            nxt[i] += b[i]*work[i+1]
        work = nxt
        moments.append(work[0])
    assert moments[2] == r
    # Schur-complement sequence via exact LDL of the Hankel Gram matrix.
    gram = [[moments[i+j] for j in range(m+1)] for i in range(m+1)]
    for k in range(m):
        pivot = gram[k][k]
        for i in range(k+1,m+1):
            for j in range(k+1,m+1):
                gram[i][j] -= gram[i][k]*gram[k][j]/pivot
    assert gram[m][m] == r*(1-r)/4**(m-2)
    d = F(1)
    for j, x in enumerate(b,1):
        d = 1-x/d
        assert d > 0 if j<m else d == 0
    if m == 3:
        a, p = r/2, r/(2-r)
        assert all(moments[2*k] == p+(1-p)*a**k for k in range(4))

for m in range(2,15):
    for i in range(1,13):
        verify(m, F(i,13))
assert (F(1,18)/(F(1,7)-3*F(1,5)**2)) == F(175,72)
print("156 exact Hankel/Jacobi checks passed; gain 175/72")
```

Next: test and bound loss for nonasymptotic finite-frequency trajectories and realistic frequency-dependent noise. A four-frequency optimal local design need not identify globally separated sources: fixed-band finite samples may alias, and the scalar projection model does not cover nonlinear location constraints, experimental overhead, or more than one target moment. These are separate design questions. The formula is an exact baseline and an obstruction to improving the cubic constant by merely putting all observations at the band edge.
