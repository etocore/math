"""Tree-level scalar EFT matching checks. Exact rational arithmetic only.

Research calculation, not the version-1 checker. No real collider input,
loop bound, or new Lean verification is implied.
"""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction as Q
from math import comb, isqrt
from typing import Iterable

S2 = tuple[Q, Q, Q]
ZERO: S2 = (Q(0), Q(0), Q(0))


def plus(a: S2, b: S2) -> S2:
    return tuple(x + y for x, y in zip(a, b))


def scale(t: Q, a: S2) -> S2:
    return tuple(t * x for x in a)


def psd(a: S2) -> bool:
    return a[0] >= 0 and a[2] >= 0 and a[0] * a[2] >= a[1] ** 2


def norm_at_most(a: S2, e: Q) -> bool:
    return e >= 0 and psd((e-a[0], -a[1], e-a[2])) and psd((e+a[0], a[1], e+a[2]))


def rank_one(weight: Q, a: Q, b: Q) -> S2:
    if weight < 0:
        raise ValueError('negative residue weight')
    return weight*a*a, weight*a*b, weight*b*b


@dataclass(frozen=True)
class Atom:
    x: Q
    w: S2

    def __post_init__(self) -> None:
        if not 0 <= self.x <= 1 or not psd(self.w):
            raise ValueError('support or residue positivity violated')


def moments(atoms: Iterable[Atom], count: int = 5) -> list[S2]:
    atoms = tuple(atoms)
    if count < 1:
        raise ValueError('positive moment count required')
    return [tuple(sum((a.x**r * a.w[i] for a in atoms), Q(0)) for i in range(3)) for r in range(count)]


def baseline(h: Q, k: Q) -> tuple[Atom, ...]:
    if not 0 < h <= Q(1,4) or not 0 <= k <= Q(1,4):
        raise ValueError('outside declared parameter box')
    return (Atom(Q(1,2)-h, rank_one(Q(1,2), Q(1), -k)),
            Atom(Q(1,2)+h, rank_one(Q(1,2), Q(1), k)))


def five_state(h: Q, k: Q) -> tuple[Atom, ...]:
    baseline(h, k)
    a, b, c = Q(8,5)*h, Q(12,25), Q(1,2)
    s, A, B = h*h, a*a, b*b
    L = A+B-2*s
    tau = L/(B-A)
    p, q = s*(B-s)/(A*L), s*(A-s)/(B*L)
    za, zb = k*tau*a/h, k*tau*b/h
    return (Atom(c-a, rank_one(p/2, Q(1), -za)),
            Atom(c+a, rank_one(p/2, Q(1), za)),
            Atom(c, rank_one(1-p-q, Q(1), Q(0))),
            Atom(c-b, rank_one(q/2, Q(1), zb)),
            Atom(c+b, rank_one(q/2, Q(1), -zb)))


def three_state(h: Q, k: Q) -> tuple[Atom, ...]:
    baseline(h, k)
    return (Atom(Q(1,2)-2*h, rank_one(Q(1,8), Q(1), -2*k)),
            Atom(Q(1,2), rank_one(Q(3,4), Q(1), Q(0))),
            Atom(Q(1,2)+2*h, rank_one(Q(1,8), Q(1), 2*k)))


def sqrt_bounds(x: Q, bits: int = 180) -> tuple[Q, Q]:
    if x < 0 or type(bits) is not int or not 1 <= bits <= 4096:
        raise ValueError('invalid square-root request')
    n = isqrt((x.numerator << (2*bits)) // x.denominator)
    lo = Q(n, 1 << bits)
    hi = lo if lo*lo == x else Q(n+1, 1 << bits)
    assert lo*lo <= x <= hi*hi
    return lo, hi


def angular_scalar_bounds(atoms: Iterable[Atom], bits: int = 180) -> tuple[Q, Q]:
    """Outward rational bounds on integral sqrt(x) dSigma_11."""
    lo = hi = Q(0)
    for a in atoms:
        l, u = sqrt_bounds(a.x, bits)
        lo += a.w[0]*l
        hi += a.w[0]*u
    return lo, hi


def padd(a, b):
    out = [Q(0)]*max(len(a),len(b))
    for i,x in enumerate(a): out[i] += x
    for i,x in enumerate(b): out[i] += x
    return trim(out)


def pmul(a, b):
    out = [Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): out[i+j] += x*y
    return trim(out)


def pscale(a, k):
    return trim([k*x for x in a])


def trim(a):
    a = list(a)
    while len(a)>1 and a[-1]==0: a.pop()
    return a


def peval(a, x):
    out = Q(0)
    for y in reversed(a): out = out*x+y
    return out


def compose_affine(a, slope, intercept):
    out, p = [Q(0)], [Q(1)]
    for y in a:
        out = padd(out, pscale(p,y))
        p = pmul(p, [intercept,slope])
    return out


def bernstein_coefficients(p):
    n = len(p)-1
    return [sum((p[j]*Q(comb(k,j),comb(n,j)) for j in range(k+1)),Q(0)) for k in range(n+1)]


def hermite_minus_sqrt(alpha: Q, beta: Q) -> list[Q]:
    """Cubic H matching -sqrt(x) and its derivative at alpha^2,beta^2."""
    if not 0 < alpha < beta <= 1:
        raise ValueError('ordered positive interpolation roots required')
    a,b=alpha,beta
    d=2*a*b*(a+b)**3
    return [-a*a*b*b*(a*a+3*a*b+b*b)/d,
            -(a**4+3*a**3*b+7*a*a*b*b+3*a*b**3+b**4)/d,
            (2*a*a+a*b+2*b*b)/d, -1/d]


def verify_hermite_residual(alpha: Q, beta: Q) -> bool:
    """Exact identity and sufficient Bernstein proof of a whole-interval bound."""
    H=hermite_minus_sqrt(alpha,beta)
    R=[Q(0)]*7
    R[1]=-1
    for i,a in enumerate(H): R[2*i]-=a
    a,b=alpha,beta
    d=2*a*b*(a+b)**3
    roots=pmul(pmul([-a,1],[-a,1]),pmul([-b,1],[-b,1]))
    T=[a*a+3*a*b+b*b,2*(a+b),Q(1)]
    exact=pscale(pmul(roots,T),1/d)
    if trim(R)!=exact: return False
    denominator=pmul(pmul([a,1],[a,1]),pmul([b,1],[b,1]))
    slack=padd(pscale(T,1/d),pscale(denominator,-Q(5,128)))
    return min(bernstein_coefficients(slack))>=0


def angular_witness(alpha: Q, beta: Q, side: int) -> tuple[list[Q], Q]:
    """Coefficients of a band minorant using powers 0..3 and sqrt(x).

    Requires rational square roots of the baseline nodes in this specialization;
    not a universal automatic proposal algorithm for arbitrary inputs.
    """
    if side not in (-1,1): raise ValueError('side must be -1 or +1')
    if alpha*alpha+beta*beta!=1: raise ValueError('benchmark center must be 1/2')
    h=(beta*beta-alpha*alpha)/2
    if not 0<h<=Q(1,8): raise ValueError('benchmark gap out of range')
    if not verify_hermite_residual(alpha,beta):
        raise ValueError('exact global residual certificate failed')
    card=compose_affine([Q(1,2),Q(3,4),Q(0),-Q(1,4)], Q(side)/h,-Q(side,2)/h)
    multiplier=Q(192,5)/h**4
    return padd(card,pscale(hermite_minus_sqrt(alpha,beta),multiplier)), multiplier


def witness_value_bound(coeffs, sqrt_coeff, observed: list[S2], angular: Q, errors: list[Q], angular_error: Q) -> Q:
    if len(observed)!=len(coeffs) or len(errors)!=len(coeffs) or min(errors+[angular_error])<0:
        raise ValueError('measurement/error dimensions or signs invalid')
    value=sum((q*y[0] for q,y in zip(coeffs,observed)),Q(0))+sqrt_coeff*angular
    penalty=sum((abs(q)*e for q,e in zip(coeffs,errors)),Q(0))+abs(sqrt_coeff)*angular_error
    return value-penalty


def uv_atom(delta: Q, g: tuple[Q,Q], ref: Q = Q(1)) -> Atom:
    """Exact forward matching x=ref^4/delta^2; W=ref^4 gg^T/delta^3."""
    if delta<=0 or ref<=0: raise ValueError('positive gap and reference required')
    return Atom(ref**4/delta**2, rank_one(ref**4/delta**3,*g))


def tree_amplitude(nu: Q, t: Q, heavy: list[tuple[Q, tuple[Q,Q]]], contact_offset: S2 = ZERO) -> S2:
    """Crossing-even amplitude; delta=M^2-2m_light^2. No widths or loops."""
    out=scale(-2,contact_offset)
    for delta,g in heavy:
        if delta<=0: raise ValueError('positive heavy gap required')
        ds,du=delta+t/2-nu,delta+t/2+nu
        if ds==0 or du==0: raise ValueError('on a tree pole')
        out=plus(out,scale(1/ds+1/du-2/delta,rank_one(Q(1),*g)))
    return out


def raw_derivative_coefficient(n: int, t_order: int, heavy: list[tuple[Q,tuple[Q,Q]]]) -> S2:
    """Coefficient [nu^n t^j] for n>0 from both propagator series."""
    if n<=0 or t_order<0: raise ValueError('n>0 and j>=0 required')
    if n%2: return ZERO
    factor=2*Q((-1)**t_order)*Q(comb(n+t_order,t_order),2**t_order)
    out=ZERO
    for delta,g in heavy:
        out=plus(out,scale(factor/delta**(n+t_order+1),rank_one(Q(1),*g)))
    return out


def remainder_bound(c0: S2, z: Q, last_order: int) -> Q:
    """Conservative trace-based norm bound for the reduced forward series."""
    if not psd(c0) or not 0<=z<1 or last_order<0:
        raise ValueError('positive measure and subthreshold z required')
    return z**(last_order+1)/(1-z)*(c0[0]+c0[2])
