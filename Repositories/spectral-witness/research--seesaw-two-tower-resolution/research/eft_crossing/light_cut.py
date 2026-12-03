"""Leading light two-particle cut with rigorous rational quadrature enclosures.

No third-party dependencies. All acceptance arithmetic is integer/Fraction.
This encloses a specified perturbative integral, NOT the exact QFT remainder.
See LIGHT_CUT_CALCULATION.md for normalization and error proofs.
"""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from typing import Sequence

BITS = 192
SCALE = 1 << BITS


def rat(x: int | F) -> F:
    if type(x) is int or isinstance(x, F):
        return F(x)
    raise ValueError('integer/Fraction required; no float or bool')


def ceildiv(a: int, b: int) -> int:
    return -((-a) // b)


@dataclass(frozen=True)
class I:
    """Closed interval, endpoints integers on a fixed dyadic grid."""
    lo: int
    hi: int

    def __post_init__(self):
        if type(self.lo) is not int or type(self.hi) is not int or self.lo > self.hi:
            raise ValueError('invalid integer interval')

    @classmethod
    def of(cls, x: int | F) -> I:
        q = rat(x)
        return cls((q.numerator*SCALE)//q.denominator,
                   ceildiv(q.numerator*SCALE, q.denominator))

    @classmethod
    def bounds(cls, a: int | F, b: int | F) -> I:
        a, b = rat(a), rat(b)
        if a > b:
            raise ValueError('reversed interval')
        return cls(I.of(a).lo, I.of(b).hi)

    def lower(self) -> F: return F(self.lo, SCALE)
    def upper(self) -> F: return F(self.hi, SCALE)
    def mid(self) -> F: return F(self.lo+self.hi, 2*SCALE)
    def radius(self) -> F: return F(self.hi-self.lo, 2*SCALE)
    def contains(self, x: int | F) -> bool:
        x = rat(x)
        return self.lower() <= x <= self.upper()

    def __add__(self, other):
        b = other if isinstance(other, I) else I.of(other)
        return I(self.lo+b.lo, self.hi+b.hi)
    __radd__ = __add__
    def __neg__(self): return I(-self.hi, -self.lo)
    def __sub__(self, other): return self + (-other if isinstance(other,I) else -rat(other))
    def __rsub__(self, other): return -self + other
    def __mul__(self, other):
        b = other if isinstance(other, I) else I.of(other)
        products = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return I(min(products)//SCALE, ceildiv(max(products),SCALE))
    __rmul__ = __mul__
    def inv(self):
        if self.lo <= 0 <= self.hi:
            raise ValueError('division interval contains zero')
        return I((SCALE*SCALE)//self.hi, ceildiv(SCALE*SCALE,self.lo))
    def __truediv__(self, other):
        b = other if isinstance(other, I) else I.of(other)
        return self*b.inv()
    def __rtruediv__(self, other): return self.inv()*other
    def __pow__(self, n):
        if type(n) is not int or n < 0:
            raise ValueError('nonnegative integer power required')
        a, out = self, I.of(1)
        while n:
            if n & 1: out = out*a
            a, n = a*a, n//2
        return out


def peval(coeffs, x):
    out = x*0
    for q in reversed(coeffs): out = out*x+q
    return out


@lru_cache(maxsize=None)
def legendre(n: int) -> tuple[F, ...]:
    if type(n) is not int or n < 0 or n > 32:
        raise ValueError('Legendre order must be 0..32')
    if n == 0: return (F(1),)
    if n == 1: return (F(0),F(1))
    p, q = legendre(n-1), legendre(n-2)
    out = [F(0)]*(n+1)
    for j,a in enumerate(p): out[j+1] += F(2*n-1,n)*a
    for j,a in enumerate(q): out[j] -= F(n-1,n)*a
    return tuple(out)


@lru_cache(maxsize=None)
def gauss_rule(n: int) -> tuple[tuple[I,I], ...]:
    """Isolate all Legendre roots by signs; enclose their exact Gauss weights."""
    if type(n) is not int or not 2 <= n <= 16 or n % 2:
        raise ValueError('even Gauss order in 2..16 required')
    p = legendre(n); dp = tuple(j*p[j] for j in range(1,len(p)))
    brackets = []
    left = F(-1); fl = peval(p,left)
    for j in range(1,2049):
        right = F(-1)+F(j,1024); fr = peval(p,right)
        if fr == 0:
            raise ValueError('grid root needs a separate exact-root branch')
        if fl*fr < 0: brackets.append((left,right,fl))
        left, fl = right, fr
    # n disjoint sign changes in a degree-n polynomial establish exhaustiveness.
    if len(brackets) != n: raise ValueError('not all roots isolated')
    rule = []
    for lo,hi,flo in brackets:
        while hi-lo > F(1,1 << (BITS+16)):
            mid = (lo+hi)/2; fm = peval(p,mid)
            if fm == 0: lo=hi=mid; break
            if flo*fm < 0: hi=mid
            else: lo,flo=mid,fm
        x = I.bounds(lo,hi)
        derivative = peval(dp,x)
        weight = 2/((1-x*x)*derivative*derivative)
        if weight.lo <= 0: raise ValueError('weight positivity not enclosed')
        rule.append((x,weight))
    return tuple(rule)


@lru_cache(maxsize=None)
def pi_interval() -> I:
    """Machin identity, with exact alternating-series remainder bounds."""
    def atan(q: F, n: int):
        s = sum(((-1)**j*q**(2*j+1)/F(2*j+1) for j in range(n)), F(0))
        nxt = (-1)**n*q**(2*n+1)/F(2*n+1)
        return I.bounds(min(s,s+nxt), max(s,s+nxt))
    return 16*atan(F(1,5),100)-4*atan(F(1,239),30)


@dataclass(frozen=True)
class Mediator:
    delta: F              # M^2 - 2 m^2
    gram: tuple[F,F,F]    # g g^T entries 11,12,22; PSD may include degenerate copies


@dataclass(frozen=True)
class Model:
    m2: F
    cutoff: F            # Omega, with Lambda^2 = Omega
    beta_max: F
    mediators: tuple[Mediator, ...]

    def validate(self):
        m2, cut, b = map(rat,(self.m2,self.cutoff,self.beta_max))
        if m2 <= 0 or not 0 < b < 1 or cut <= 2*m2:
            raise ValueError('invalid threshold/cutoff')
        if b*b != (cut-2*m2)/(cut+2*m2):
            raise ValueError('beta endpoint does not represent the cutoff')
        # This executable specializes to an energy range with no four-light states.
        if 2*m2+cut >= 16*m2:
            raise ValueError('cutoff reaches four-light threshold')
        if not self.mediators:
            raise ValueError('nonempty mediator family required')
        for p in self.mediators:
            delta = rat(p.delta); a,b0,d = map(rat,p.gram)
            if delta <= cut:
                raise ValueError('integration reaches a heavy pole')
            if a<0 or d<0 or a*d<b0*b0:
                raise ValueError('non-PSD coupling matrix')
        return self


def benchmark_model(alpha=F(1,10), kappa=F(1,8)) -> Model:
    """Rational-square AP: three poles with exact rational x and g g^T."""
    alpha,kappa=rat(alpha),rat(kappa)
    if alpha <= 0 or not 0 <= kappa <= F(1,4):
        raise ValueError('invalid benchmark couplings')
    roots = (F(959,1435),F(5,7),F(1087,1435))
    weights = (F(3,16),F(5,8),F(3,16))
    out = []
    for y,w,z in zip(roots,weights,(-2,0,2)):
        delta=1/y; factor=alpha**2*delta**3*w
        out.append(Mediator(delta,(factor,factor*kappa*z,factor*(kappa*z)**2)))
    return Model(F(3,10),F(1),F(1,2),tuple(out)).validate()


def amplitude_beta(model: Model, v, zeta):
    """Physical s and u exchange plus the full chosen contact -2K; K0=0."""
    a = 2*model.m2
    vv = v*v
    out = [v*0 for _ in range(3)]
    for p in model.mediators:
        mass2=p.delta+a
        sprop=(1-vv)/(mass2*(1-vv)-2*a)
        uprop=(1-vv)/(mass2*(1-vv)+a*vv*(1+zeta))
        f=sprop+uprop-2/p.delta
        for j,g in enumerate(p.gram): out[j] += g*f
    return tuple(out)


def gram_square(a: Sequence):
    x,y,z = a
    return (x*x+y*y, y*(x+z), y*y+z*z)


def rational_integrand(model: Model, r: int, v, zeta):
    """pi^2 times the L_r integrand after omega -> beta substitution."""
    if type(r) is not int or r<0: raise ValueError('nonnegative moment order required')
    a=2*model.m2; vv=v*v
    factor=(model.cutoff/a)**(2*r+2)*vv*(1-vv)**(2*r+1)/(8*(1+vv)**(2*r+3))
    return tuple(factor*q for q in gram_square(amplitude_beta(model,v,zeta)))


def analytic_bounds(model: Model, r: int, radius_beta=F(1,10), radius_angle=F(4)):
    """Cauchy sup bounds for each entry of the rational (pi^2-scaled) integrand."""
    model.validate()
    rb,rz=rat(radius_beta),rat(radius_angle)
    if rb<=0 or rz<=0: raise ValueError('positive Cauchy radii required')
    a=2*model.m2; b=model.beta_max; u=b+rb
    if u>=1: raise ValueError('beta disk reaches kinematic poles')
    bound_b=F(0); bound_z=F(0)
    for p in model.mediators:
        mass2=p.delta+a; trace=p.gram[0]+p.gram[2]
        ds=p.delta-a-mass2*u*u
        du=mass2*(1-u*u)
        ds_z=p.delta-a-mass2*b*b
        du_z=mass2*(1-b*b)-a*b*b*rz
        if min(ds,du,ds_z,du_z)<=0: raise ValueError('Cauchy disk reaches a propagator pole')
        bound_b += trace*((1+u*u)/ds+(1+u*u)/du+2/p.delta)
        bound_z += trace*(1/ds_z+1/du_z+2/p.delta)
    pref=(model.cutoff/a)**(2*r+2)/8
    mb=pref*u*u*(1+u*u)**(2*r+1)/(1-u*u)**(2*r+3)*bound_b**2
    mz=pref*b*b*bound_z**2
    return mb,mz


def gauss_cauchy_error(n: int, length: F, radius: F, sup: F) -> F:
    """Gauss remainder plus |f^(2n)| <= (2n)! M/R^(2n)."""
    return (length**(2*n+1)*F(factorial(n)**4, (2*n+1)*factorial(2*n)**2)
            *sup/radius**(2*n))


@dataclass(frozen=True)
class CutResult:
    entries: tuple[tuple[I,I,I], ...]
    quadrature_errors: tuple[F, ...]  # before division by pi^2
    order: int
    panels: int


def integrate_cut(model: Model, max_order=6, n=12, panels=16) -> CutResult:
    """Enclose every entry of L_0,...,L_max_order. Not an all-loop error budget."""
    model.validate()
    if type(max_order) is not int or not 0<=max_order<=10:
        raise ValueError('moment order must be 0..10')
    if type(panels) is not int or not 1<=panels<=128:
        raise ValueError('panel count must be 1..128')
    rule=gauss_rule(n)
    sums=[[I.of(0) for _ in range(3)] for _ in range(max_order+1)]
    length=model.beta_max/panels
    a=2*model.m2
    for panel in range(panels):
        center=(panel+F(1,2))*length
        for node,weight in rule:
            v=center+(length/2)*node
            vv=v*v
            base=(model.cutoff/a)**2*vv*(1-vv)/(8*(1+vv)**3)
            advance=(model.cutoff/a)**2*(1-vv)**2/(1+vv)**2
            integ=[I.of(0) for _ in range(3)]
            for angle,wangle in rule:
                square=gram_square(amplitude_beta(model,v,angle))
                for j in range(3): integ[j] += wangle*square[j]
            factor=base*weight*(length/2)
            for r in range(max_order+1):
                for j in range(3): sums[r][j] += factor*integ[j]
                factor=factor*advance
    result=[]; errs=[]
    pi2=pi_interval()**2
    for r in range(max_order+1):
        mb,mz=analytic_bounds(model,r)
        e=(2*panels*gauss_cauchy_error(n,length,F(1,10),mb)
           +model.beta_max*gauss_cauchy_error(n,F(2),F(4),mz))
        errs.append(e)
        result.append(tuple((q+I.bounds(-e,e))/pi2 for q in sums[r]))
    return CutResult(tuple(result),tuple(errs),n,panels)


def tree_moments(model: Model, max_order=6):
    out={(r,t):F(0) for r in range(max_order+1) for t in ('11','12','22')}
    for p in model.mediators:
        x=model.cutoff**2/p.delta**2
        for r in range(max_order+1):
            for t,g in zip(('11','12','22'),p.gram):
                out[r,t] += model.cutoff**2*g/p.delta**3*x**r
    return out


def real_amplitude_cap(model: Model) -> F:
    """Upper operator bound on the real physical integration rectangle (K0=0).

    Each scalar propagator sum is positive and maximized at s_max,u=0.
    The trace at that corner bounds the norm uniformly.
    """
    return sum(((p.gram[0]+p.gram[2])*(1/(p.delta-model.cutoff)
                  +1/(p.delta+2*model.m2)-2/p.delta) for p in model.mediators), F(0))


def residual_volume_bound(model: Model, r: int) -> F:
    """If ||A_exact-A_tree|| <= eta on the rectangle, delta L_r <= V_r(2Amax eta+eta^2).

    Uses beta <=1, exact integration of omega^(-2r-3), and lower pi bound.
    This conditional envelope does NOT establish eta for this theory.
    """
    a=2*model.m2; cut=model.cutoff
    return ((cut/a)**(2*r+2)-1)/(16*pi_interval().lower()**2*(2*r+2))
