"""On-shell absorptive amplitude and exact-unitarity audit of a tree error target.

Only the leading imaginary amplitude is computed. The real one-loop amplitude,
exact remainder, and a physical spectral certificate are NOT supplied here.
All enclosures use the pinned light_cut.py integer/Fraction arithmetic.
"""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt
from typing import Sequence

from light_cut import (I, Model, rat, legendre, peval, amplitude_beta,
                       gram_square, pi_interval, gauss_rule, gauss_cauchy_error,
                       real_amplitude_cap)
from multistate_lower import Filter, localized

Matrix = tuple[F, F, F]  # real symmetric entries 11, 12, 22


def sqrt_bounds(x: F, bits: int = 160) -> tuple[F, F]:
    x = rat(x)
    if x < 0 or type(bits) is not int or bits < 16 or bits > 512:
        raise ValueError('nonnegative radicand and integer precision 16..512 required')
    scale = 1 << bits
    k = isqrt((x.numerator << (2*bits)) // x.denominator)
    low = F(k, scale)
    high = low if low*low == x else F(k+1, scale)
    if not low*low <= x <= high*high:
        raise AssertionError('invalid square-root enclosure')
    return low, high


def kinematics(model: Model, beta: F) -> tuple[F, F, F]:
    model.validate(); beta = rat(beta)
    if not 0 <= beta <= model.beta_max:
        raise ValueError('beta outside the validated physical interval')
    a = 2*model.m2
    omega = a*(1+beta*beta)/(1-beta*beta)
    return omega, a+omega, (omega-a)/2  # omega, s, q/2


def angular_polynomial(model: Model, beta: F, degree: int = 20):
    """Uniform real-angle approximation to the complete tree amplitude.

    A0 = sum_j G_j (1/(Delta_j-omega)-2/Delta_j+1/(a_j+b*z)).
    Taylor-expand only the final reciprocal, with b=(s-4m^2)/2 and a_j=M_j^2+b.
    Returns exact monomial matrices and an operator-norm tail valid for all z.
    """
    omega, _, b = kinematics(model, beta)
    if type(degree) is not int or not 0 <= degree <= 32:
        raise ValueError('polynomial degree must be integer 0..32')
    coeff = [[F(0)]*3 for _ in range(degree+1)]
    tail = F(0)
    for mediator in model.mediators:
        d = mediator.delta
        aa = d + 2*model.m2 + b
        ratio = b/aa
        if not 0 <= ratio < 1:
            raise ValueError('nonconvergent propagator expansion')
        constant = 1/(d-omega)-2/d
        for component, value in enumerate(mediator.gram):
            coeff[0][component] += value*constant
            for n in range(degree+1):
                coeff[n][component] += value*(-ratio)**n/aa
        tail += (mediator.gram[0]+mediator.gram[2])*ratio**(degree+1)/(aa*(1-ratio))
    return tuple(tuple(row) for row in coeff), tail


def legendre_moment(degree: int, power: int) -> F:
    """(1/2) integral_-1^1 P_degree(t)*t^power dt, by exact polynomial integration."""
    if type(power) is not int or power < 0:
        raise ValueError('nonnegative integer power required')
    return sum((value/F(power+j+1) for j, value in enumerate(legendre(degree))
                if (power+j) % 2 == 0), F(0))


def partial_wave_matrices(coeff: Sequence[Matrix]) -> tuple[Matrix, ...]:
    if not coeff or len(coeff) > 33:
        raise ValueError('nonempty degree <=32 polynomial required')
    coeff = tuple(tuple(rat(a) for a in row) for row in coeff)
    if any(len(row) != 3 for row in coeff):
        raise ValueError('three symmetric entries per coefficient required')
    return tuple(tuple(sum((legendre_moment(ell,n)*row[j]
                           for n,row in enumerate(coeff)),F(0)) for j in range(3))
                 for ell in range(len(coeff)))


def partial_wave_convolution(coeff: Sequence[Matrix], cosine: F) -> Matrix:
    """Sphere-averaged matrix convolution of a real zonal polynomial with itself.

    If B_l=(1/2)int P_l A, the answer is sum_l (2l+1) B_l^2 P_l(cosine).
    This is NOT an assumption that an amplitude matrix is PSD at all angles.
    """
    cosine = rat(cosine)
    if not -1 <= cosine <= 1:
        raise ValueError('physical scattering cosine required')
    out = [F(0)]*3
    for ell, wave in enumerate(partial_wave_matrices(coeff)):
        fac = (2*ell+1)*peval(legendre(ell),cosine)
        for j, entry in enumerate(gram_square(wave)):
            out[j] += fac*entry
    return tuple(out)


def fixed_energy_cap(model: Model, beta: F) -> F:
    """Uniform operator bound at this energy from the maximal positive tree corner."""
    kinematics(model,beta)
    aa, _, dd = amplitude_beta(model,rat(beta),F(-1))
    return aa+dd


@dataclass(frozen=True)
class AbsorptiveResult:
    entries: tuple[I, I, I]
    beta: F
    cosine: F
    degree: int
    amplitude_tail: F
    absorptive_tail: F


def absorptive_amplitude(model: Model, beta: F, cosine: F = F(1), degree: int = 20):
    """Complete O(alpha^4) imaginary amplitude from the open two-body channels.

    Im A1(s,z) = beta/(16*pi) sum_l (2l+1) B_l(s)^2 P_l(z).
    The polynomial is only a computational approximation with an explicit uniform
    remainder. This does not bound Im(A_exact)-Im(A1).
    """
    beta, cosine = rat(beta), rat(cosine)
    coeff, tail = angular_polynomial(model,beta,degree)
    convolution = partial_wave_convolution(coeff,cosine)
    cap = fixed_energy_cap(model,beta)
    error = beta/(16*pi_interval().lower())*(2*cap*tail+tail*tail)
    factor = beta/(16*pi_interval())
    entries = tuple(factor*v+I.bounds(-error,error) for v in convolution)
    return AbsorptiveResult(entries,beta,cosine,degree,tail,error)


def forward_gauss(model: Model, beta: F, order: int = 12, radius: F = F(4)):
    """Independent forward cut integral with an explicit Gauss/Cauchy remainder."""
    omega, _, b = kinematics(model,beta); radius=rat(radius)
    if radius <= 0: raise ValueError('positive Cauchy radius required')
    cap = F(0)
    for mediator in model.mediators:
        d = mediator.delta; mass2 = d+2*model.m2
        if mass2-b*radius <= 0:
            raise ValueError('complex angle domain reaches pole')
        cap += (mediator.gram[0]+mediator.gram[2])*(1/(d-omega)+1/(mass2-b*radius)+2/d)
    sums = [I.of(0)]*3
    for z,w in gauss_rule(order):
        aa=gram_square(amplitude_beta(model,I.of(beta),z))
        for j in range(3): sums[j] += w*aa[j]
    error = gauss_cauchy_error(order,F(2),radius,cap*cap)
    return tuple(beta/(32*pi_interval())*(v+I.bounds(-error,error)) for v in sums)


def unitary_distance_floor(model: Model, beta: F, degree: int = 20) -> F:
    """Necessary lower bound on sup_z ||A_exact-A0|| for ANY unitary amplitude.

    Fixed-energy optical theorem gives eta >= r0 - beta*M0*eta/(8*pi),
    r0=beta/(32*pi) int ||A0 e1||^2. Dropping the nonnegative E^dagger E term
    is legitimate in this LOWER bound. No perturbative identification of r0 with
    the exact rho is made. Additional final states only strengthen the inequality.
    """
    result=absorptive_amplitude(model,beta,F(1),degree)
    r0=max(F(0),result.entries[0].lower())
    denom=1+rat(beta)*fixed_energy_cap(model,beta)/(8*pi_interval().lower())
    return r0/denom


def projected_tree_cap(model: Model, direction: Sequence[F]) -> F:
    """Bound sup ||A0 u||/||u||; sum rank-one/general PSD mediator bounds.

    All scalar propagator factors on this physical rectangle are nonnegative and
    bounded by their s_max,u=0 value. A fixed rational square-root enclosure is used.
    """
    model.validate()
    if len(direction)!=2: raise ValueError('two channel components required')
    u,v=map(rat,direction); norm2=u*u+v*v
    if norm2==0: raise ValueError('nonzero direction required')
    out=F(0)
    for mediator in model.mediators:
        aa,bb,dd=mediator.gram
        squared=((aa*u+bb*v)**2+(bb*u+dd*v)**2)/norm2
        _, root=sqrt_bounds(squared)
        d=mediator.delta
        maximum=1/(d-model.cutoff)+1/(d+2*model.m2)-2/d
        if maximum<=0: raise ValueError('invalid positive tree corner')
        out+=root*maximum
    return out


def imaginary_leading_cap(model: Model, direction: Sequence[F]) -> F:
    """Uniform bound sup ||Im A1 u||/||u|| from the exact sphere cut convolution."""
    return (model.beta_max/(16*pi_interval().lower())
            *real_amplitude_cap(model)*projected_tree_cap(model,direction))


def low_filter_volume(model: Model, proposal: Filter) -> F:
    """Bound the JOINT weighted cut volume, not independent errors at each moment.

    q is globally <=0 outside its band. Require the entire low interval to be
    above that band. With x=Omega^2/omega^2, use beta<=beta_max and integrate
    -q(x) exactly on [1,(Omega/(2m^2))^2]. Returned volume excludes ||u||^2.
    """
    model.validate()
    if rat(proposal.center)+rat(proposal.half_width)>=1:
        raise ValueError('this specialization requires the band strictly below x=1')
    q,_=localized(proposal.center,proposal.half_width,proposal.zeros)
    end=(model.cutoff/(2*model.m2))**2
    integral=-sum((qr*(end**(r+1)-1)/F(r+1) for r,qr in enumerate(q)),F(0))
    if integral<=0: raise ValueError('nonpositive volume for a nonzero filter')
    return model.beta_max*integral/(32*pi_interval().lower()**2)


def phase_budget(model: Model, proposal: Filter, real_remainder: F,
                 imaginary_remainder: F) -> F:
    """CONDITIONAL low-cut filter error about A0^T A0.

    Inputs must bound Re(A_exact-A0) and Im(A_exact)-Im(A1) in operator norm
    (directional normalized norms suffice), on the full rectangle. No such
    physical remainder bounds are proved by this function.
    """
    real_remainder,imaginary_remainder=map(rat,(real_remainder,imaginary_remainder))
    if min(real_remainder,imaginary_remainder)<0: raise ValueError('negative remainder')
    u,v=map(rat,proposal.direction);norm2=u*u+v*v
    bu=projected_tree_cap(model,proposal.direction)
    iu=imaginary_leading_cap(model,proposal.direction)
    return norm2*low_filter_volume(model,proposal)*(2*bu*real_remainder
               +real_remainder**2+(iu+imaginary_remainder)**2)

@dataclass(frozen=True)
class PhaseWeights:
    """Upper bounds on the four JOINT cut integrals; includes ||u||^2."""
    volume: F
    tree: F
    imaginary: F
    imaginary_squared: F
    panels: int


def phase_weights(model: Model, proposal: Filter, panels: int = 256) -> PhaseWeights:
    """Rigorous endpoint rectangles for energy-dependent phase-aware error weights.

    Only a one-dimensional integral of positive bounds is needed. It is NOT a
    numerical evaluation of unknown higher-loop terms. The in-energy dependence
    is retained before combining the moments, rather than taking unrelated
    worst cases for all moment entries.
    """
    model.validate()
    if type(panels) is not int or not 1 <= panels <= 8192:
        raise ValueError('panel count must be an integer 1..8192')
    if proposal.center+proposal.half_width >= 1 or any(z>=1 for z in proposal.zeros):
        raise ValueError('this positive-bound quadrature requires band and zeros below 1')
    u,v=map(rat,proposal.direction);norm2=u*u+v*v
    if norm2==0:raise ValueError('nonzero direction required')
    q,_=localized(proposal.center,proposal.half_width,proposal.zeros)
    roots=[]
    for p in model.mediators:
        a,b,d=p.gram
        roots.append(sqrt_bounds(((a*u+b*v)**2+(b*u+d*v)**2)/norm2)[1])
    pi=pi_interval().lower(); a=2*model.m2
    width=model.beta_max/panels
    out=[I.of(0)]*4
    for j in range(panels):
        lo=width*j;hi=width*(j+1)
        omega_lo=a*(1+lo*lo)/(1-lo*lo)
        omega_hi=a*(1+hi*hi)/(1-hi*hi)
        xlo=model.cutoff**2/omega_lo**2
        qabs=-peval(q,xlo)
        if qabs<=0:raise ValueError('expected a strictly negative low-region filter')
        # After angle integration, dmu/d beta <= the following rational bound.
        weight=(norm2*width*(model.cutoff/a)**2*hi**2*(1-lo**2)
                /(4*pi*pi*(1+lo**2)**3)*qabs)
        cap=F(0);proj=F(0)
        for p,root in zip(model.mediators,roots):
            fmax=1/(p.delta-omega_hi)+1/(p.delta+a)-2/p.delta
            cap+=(p.gram[0]+p.gram[2])*fmax
            proj+=root*fmax
        imag=hi/(16*pi)*cap*proj
        for k,value in enumerate((F(1),proj,imag,imag*imag)):
            out[k]+=I.of(weight*value)
    return PhaseWeights(*(a.upper() for a in out),panels)


def joint_phase_penalty(weights: PhaseWeights, real_remainder: F,
                        imaginary_remainder: F) -> F:
    """Conditional functional error bound with a computed leading imaginary part.

    Requires real and residual-imaginary amplitude bounds supplied independently.
    The special input (0,0) bounds just the leading-imaginary squared contribution,
    not all one-/two-/three-loop corrections to the low-energy spectral integral.
    """
    r,j=map(rat,(real_remainder,imaginary_remainder))
    if min(r,j)<0:raise ValueError('negative amplitude remainder')
    return 2*weights.tree*r+weights.volume*(r*r+j*j)+2*weights.imaginary*j+weights.imaginary_squared
