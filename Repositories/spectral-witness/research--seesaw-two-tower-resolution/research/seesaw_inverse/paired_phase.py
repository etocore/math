"""Exact research certificates for paired seesaw data; not Lean verified.

Positive normal measure, 0 < x <= 1, and unit anomalous phases are assumptions.
The finite bound consumes observations and a checked witness proposal, not hidden
states. Complex numbers are pairs of Fractions; no binary floats are accepted.
"""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt
from typing import Mapping, Sequence

C = tuple[F, F]
ZERO: C = (F(0), F(0))
ONE: C = (F(1), F(0))


def rat(x: int | F) -> F:
    if type(x) is int or isinstance(x, F):
        return F(x)
    raise ValueError('expected int/Fraction, not float or bool')


def zcheck(z: C) -> C:
    if not isinstance(z, (tuple, list)) or len(z) != 2:
        raise ValueError('complex rational pair required')
    return rat(z[0]), rat(z[1])


def za(z: C, w: C) -> C:
    return z[0]+w[0], z[1]+w[1]


def zs(s: F, z: C) -> C:
    return s*z[0], s*z[1]


def zc(z: C) -> C:
    return z[0], -z[1]


def zm(z: C, w: C) -> C:
    return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]


def norm2(z: C) -> F:
    return z[0]**2+z[1]**2


def zd(z: C, w: C) -> C:
    if norm2(w) == 0:
        raise ValueError('zero complex denominator')
    return zs(1/norm2(w), zm(z, zc(w)))


def sqrt_bounds(x: F, bits: int = 100) -> tuple[F, F]:
    x = rat(x)
    if x < 0 or type(bits) is not int or not 16 <= bits <= 4096:
        raise ValueError('invalid root/precision')
    n, d = isqrt(x.numerator), isqrt(x.denominator)
    if n*n == x.numerator and d*d == x.denominator:
        return F(n,d), F(n,d)
    scale = 1 << bits
    k = isqrt(x.numerator*scale*scale//x.denominator)
    return F(k,scale), F(k+1,scale)


def modulus_upper(z: C) -> F:
    return sqrt_bounds(norm2(z))[1]


def unit(z: C) -> C:
    z = zcheck(z)
    if norm2(z) != 1:
        raise ValueError('unit phase required')
    return z


@dataclass(frozen=True)
class State:
    root: F
    weight: F
    phase: C

    def validate(self) -> None:
        t,r=rat(self.root),rat(self.weight)
        unit(self.phase)
        if not 0<t<=1 or r<0:
            raise ValueError('positive inverse mass <=1 and nonnegative weight required')


def moments(states: Sequence[State], max_b: int = 3,
            a_orders: Sequence[int] = (0,1,2)) -> tuple[dict[int,F],dict[int,C]]:
    if type(max_b) is not int or max_b<0 or any(type(n) is not int or n<0 for n in a_orders):
        raise ValueError('nonnegative integral orders required')
    B={n:F(0) for n in range(max_b+1)}
    A={n:ZERO for n in a_orders}
    for st in states:
        st.validate(); t,r,p=rat(st.root),rat(st.weight),zcheck(st.phase)
        for n in B: B[n] += r*t**(2*n)
        for n in A: A[n] = za(A[n],zs(r*t**(2*n-1),p))
    return B,A


@dataclass(frozen=True)
class Witness:
    left: F
    right: F
    beta: C
    d: C

    def validate(self) -> None:
        a,b=rat(self.left),rat(self.right)
        beta,d=zcheck(self.beta),zcheck(self.d)
        if not 0<a<b<=1:
            raise ValueError('distinct support centers in (0,1] required')
        if 2*d[0]+norm2(beta)!=a+b or norm2(d)!=a*b:
            raise ValueError('radial polynomial identity does not hold')


def propose(left_root: F, right_root: F, left_phase: C, right_phase: C) -> Witness:
    """Untrusted construction; the finite checker rechecks its algebraic identity."""
    a,b=rat(left_root),rat(right_root)
    pm,pp=unit(left_phase),unit(right_phase)
    if not 0<a<b<=1: raise ValueError('ordered roots required')
    beta=zd((b*b-a*a,F(0)),za(zs(b,pp),zs(-a,pm)))
    d=za((a*a,F(0)),zs(-a,zm(beta,pm)))
    w=Witness(a*a,b*b,beta,d); w.validate()
    return w


def polynomial_coefficients(w: Witness, side: int):
    w.validate()
    if side not in (0,1) or type(side) is not int:
        raise ValueError('side must be zero or one')
    a,b=w.left,w.right; h=(b-a)/2
    other=b if side==0 else a
    beta,d=w.beta,w.d
    K=1/(2*h*h)+8*norm2(beta)/h**4
    L=[other**2/(4*h*h),-other/(2*h*h),1/(4*h*h)]
    E=[norm2(d),norm2(beta)-2*d[0],F(1)]
    qb=[l-K*e for l,e in zip(L,E)]
    qa={1:zs(-2*K,zm(beta,zc(d))),2:zs(2*K,beta)}
    return qb,qa,K


@dataclass(frozen=True)
class BandResult:
    lower: F
    score: F
    penalty: F
    left: F
    right: F
    cap: F


def band_bound(B: Mapping[int,F], A: Mapping[int,C], eB: Mapping[int,F],
               eA: Mapping[int,F], w: Witness, side: int) -> BandResult:
    """Universal lower normal weight from B0,B1,B2,A1,A2 and absolute errors.

    eA is a complex-modulus error, not an error on just one component. Results
    <=0 are inconclusive. Acceptance does not establish validity of the budgets.
    """
    qb,qa,_=polynomial_coefficients(w,side)
    score,penalty=F(0),F(0)
    for n,q in enumerate(qb):
        if n not in B or n not in eB: raise ValueError('missing normal input/error')
        v,e=rat(B[n]),rat(eB[n])
        if e<0: raise ValueError('negative error')
        score+=q*v;penalty+=abs(q)*e
    for n,q in qa.items():
        if n not in A or n not in eA: raise ValueError('missing anomalous input/error')
        v,e=zcheck(A[n]),rat(eA[n])
        if e<0: raise ValueError('negative error')
        score+=zm(q,v)[0];penalty+=modulus_upper(q)*e
    center=w.left if side==0 else w.right
    radius=(w.right-w.left)/4; cap=F(25,16)
    return BandResult((score-penalty)/cap,score,penalty,center-radius,center+radius,cap)


def accepts_claim(B,A,eB,eA,w,side,claim:F) -> bool:
    return rat(claim)<=band_bound(B,A,eB,eA,w,side).lower


def residual(B: Mapping[int,F], A: Mapping[int,C], w: Witness) -> F:
    w.validate();d,beta=w.d,w.beta
    return B[2]+(norm2(beta)-2*d[0])*B[1]+norm2(d)*B[0] \
        -2*zm(beta,za(A[2],zs(-1,zm(zc(d),A[1]))))[0]


def point_score(st: State, w: Witness, side: int) -> F:
    B,A=moments([st],2,(1,2)); qb,qa,_=polynomial_coefficients(w,side)
    return sum(q*B[n] for n,q in enumerate(qb))+sum(zm(q,A[n])[0] for n,q in qa.items())


def baseline(root_parameter: F = F(0)) -> list[State]:
    """Rational-square symmetric nodes; p+-=(a+-ib)^2, a^2+b^2=1."""
    v=rat(root_parameter)
    a,b=(1-v*v)/(1+v*v),2*v/(1+v*v)
    pm,pp=zm((a,-b),(a,-b)),zm((a,b),(a,b))
    return [State(F(20,29),F(1,2),pm),State(F(21,29),F(1,2),pp)]


def scale_parameter(states: Sequence[State]) -> F:
    if len(states)!=2: raise ValueError('two baseline states needed')
    h=(states[1].root**2-states[0].root**2)/2
    tau2=norm2(za(states[1].phase,zs(-1,states[0].phase)))/4
    return h*h*(h*h+tau2)


def old_prefix_alternative() -> tuple[list[State],list[State]]:
    """Exact rational example: same B0..B3,A1; empty bands; different A0,A2.

    It realizes the aggregate phase by three actual unit phases at each of four
    mass locations. No contraction is mislabeled as a single Yukawa phase.
    """
    ref=baseline(F(1,2048)); _,aa=moments(ref)
    tt=[F(19,29),F(39,58),F(41,58),F(43,58)]
    rr=[F(249,30415),F(222191,2020480),F(268841,353920),F(5613,45920)]
    sm=sum(r*t for r,t in zip(rr,tt)); z=zs(1/sm,aa[1])
    co,si=ref[1].phase
    total=(1-z[0])/(1-co);diff=z[1]/si
    mix=[(total-diff)/2,1-total,(total+diff)/2]
    if min(mix)<0 or sum(mix)!=1: raise ArithmeticError('invalid phase mixture')
    phases=[ref[0].phase,ONE,ref[1].phase]
    out=[State(t,r*weight,p)for t,r in zip(tt,rr)for weight,p in zip(mix,phases)]
    return ref,out


def a0_tail(delta: C, root: F) -> list[State]:
    """Match A0 exactly while other positive-order effects vanish as root ->0.

    Cost in total Yukawa norm grows as (abs(Re delta)+abs(Im delta))/root.
    No perturbative/collective coupling bound is asserted.
    """
    delta=zcheck(delta);root=rat(root)
    if not 0<root<=1: raise ValueError('tail root in (0,1] required')
    out=[]
    for value,direction in zip(delta,(ONE,(F(0),F(1)))):
        if value:
            out.append(State(root,root*abs(value),zs(F(1 if value>0 else -1),direction)))
    return out


def add_a0_repair(reference:Sequence[State], alternative:Sequence[State],eps:F):
    eps=rat(eps)
    if eps<=0: raise ValueError('positive budget required')
    _,a=moments(reference);_,b=moments(alternative)
    delta=za(a[0],zs(-1,b[0]));cost=abs(delta[0])+abs(delta[1])
    root=F(1,1000) if cost==0 else min(F(1,1000),eps/(4*cost))
    return list(alternative)+a0_tail(delta,root),root,cost
