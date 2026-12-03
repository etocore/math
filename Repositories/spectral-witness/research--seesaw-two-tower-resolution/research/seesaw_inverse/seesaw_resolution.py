"""Exact algebra for a one-active-flavor specialization of paired seesaw moments.

Research utility only. It does not reconstruct experimental neutrino parameters.
All acceptance-style arithmetic here is Fraction-based. Generic square roots are
handled only through explicit rational enclosures; no floating values establish a
claim.
"""
from __future__ import annotations
from fractions import Fraction as F
from math import comb, isqrt
from typing import Sequence

Phase = tuple[F, F]
State = tuple[F, F, F, Phase]


def _f(x) -> F:
    if isinstance(x, bool):
        raise ValueError("bool is not a scalar")
    return x if isinstance(x, F) else F(x)


def _phase(p: Phase) -> Phase:
    a, b = map(_f, p)
    if a*a + b*b != 1:
        raise ValueError("phase must have unit modulus")
    return a, b


def validate(states: Sequence[State]) -> None:
    if not states:
        raise ValueError("at least one sterile state required")
    for x, sx, r, p in states:
        x, sx, r = map(_f, (x, sx, r))
        _phase(p)
        if x <= 0 or sx <= 0 or sx*sx != x or r < 0:
            raise ValueError("require x>0, supplied positive exact sqrt(x), r>=0")


def cadd(z: tuple[F,F], w: tuple[F,F]) -> tuple[F,F]:
    return z[0]+w[0], z[1]+w[1]


def cmul(z: tuple[F,F], w: tuple[F,F]) -> tuple[F,F]:
    return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]


def cscale(a: F, z: tuple[F,F]) -> tuple[F,F]:
    return a*z[0], a*z[1]


def cabs2(z: tuple[F,F]) -> F:
    return z[0]*z[0]+z[1]*z[1]


def normal_moment(states: Sequence[State], n: int) -> F:
    validate(states)
    if type(n) is not int or n < 0:
        raise ValueError("n must be nonnegative integer")
    return sum((r*x**n for x, sx, r, p in states), F(0))


def anomalous_moment(states: Sequence[State], n: int) -> tuple[F,F]:
    validate(states)
    if type(n) is not int or n < 0:
        raise ValueError("n must be nonnegative integer")
    out=(F(0),F(0))
    for x,sx,r,p in states:
        out=cadd(out,cscale(r*x**n/sx,_phase(p)))
    return out


def nambu_defect(states: Sequence[State], q: int) -> F:
    if type(q) is not int or q < 1:
        raise ValueError("q must be integer >=1")
    a=anomalous_moment(states,q)
    return normal_moment(states,q)*normal_moment(states,q-1)-cabs2(a)


def pairwise_defect(states: Sequence[State], q: int) -> F:
    validate(states)
    if type(q) is not int or q < 1:
        raise ValueError("q must be integer >=1")
    total=F(0)
    for i in range(len(states)):
        xi,si,ri,pi=states[i]
        ai,bi=_phase(pi)
        for j in range(i+1,len(states)):
            xj,sj,rj,pj=states[j]
            aj,bj=_phase(pj)
            cos_delta=ai*aj+bi*bj
            bracket=(si-sj)**2 + 2*si*sj*(1-cos_delta)
            total += ri*rj*(xi*xj)**(q-1)*bracket
    return total


def binomial_normal(k: int, c: F, h: F, parity: int) -> list[tuple[F,F]]:
    if type(k) is not int or k < 1 or parity not in (0,1):
        raise ValueError("invalid k/parity")
    c,h=_f(c),_f(h)
    out=[]
    for j in range(2*k+1):
        if j%2==parity:
            x=c+(j-k)*h
            if x <= 0:
                raise ValueError("support must be positive")
            out.append((x,F(comb(2*k,j),2**(2*k-1))))
    return out


def scalar_moment(measure: Sequence[tuple[F,F]], n: int) -> F:
    if type(n) is not int or n < 0:
        raise ValueError("bad moment order")
    return sum((r*x**n for x,r in measure),F(0))


def common_phase_anomalous_gap_stencil(c: F, h: F, n: int, values: Sequence[F]) -> F:
    c,h=_f(c),_f(h)
    if type(n) is not int or n < 0 or len(values)!=5:
        raise ValueError("bad inputs")
    v=list(map(_f,values))
    return (v[0]-4*v[1]+6*v[2]-4*v[3]+v[4])/8


def sqrt_interval(x: F, bits: int=160) -> tuple[F,F]:
    """Dyadic enclosure of sqrt(x), exact when x is a rational square."""
    x=_f(x)
    if x < 0 or type(bits) is not int or bits < 8:
        raise ValueError("require x>=0 and bits>=8")
    if x == 0:
        return F(0),F(0)
    rn=isqrt(x.numerator); rd=isqrt(x.denominator)
    if rn*rn == x.numerator and rd*rd == x.denominator:
        s=F(rn,rd)
        return s,s
    scale=1 << bits
    q=(x.numerator*scale*scale)//x.denominator
    lo_int=isqrt(q)
    lo=F(lo_int,scale)
    while (lo+F(1,scale))**2 <= x:
        lo += F(1,scale)
    while lo*lo > x:
        lo -= F(1,scale)
    if lo*lo == x:
        return lo,lo
    return lo,lo+F(1,scale)


def canonical_normal_two(c: F, h: F) -> list[tuple[F,F]]:
    c,h=_f(c),_f(h)
    if c-h <= 0 or c+h > 1:
        raise ValueError("bad support")
    return [(c-h,F(1,2)),(c+h,F(1,2))]


def canonical_normal_three(c: F, h: F) -> list[tuple[F,F]]:
    c,h=_f(c),_f(h)
    if c-2*h <= 0 or c+2*h > 1:
        raise ValueError("bad support")
    return [(c-2*h,F(1,8)),(c,F(3,4)),(c+2*h,F(1,8))]


def canonical_a1_interval(measure: Sequence[tuple[F,F]], bits: int=160) -> tuple[F,F]:
    lo=F(0); hi=F(0)
    for x,r in measure:
        if r < 0:
            raise ValueError("positive normal residues required")
        a,b=sqrt_interval(x,bits)
        lo += r*a; hi += r*b
    return lo,hi


def phase_robust_band_lower(h: F, eps: F) -> F:
    h,eps=_f(h),_f(eps)
    if h <= 0 or h > F(1,8) or eps < 0:
        raise ValueError("require 0<h<=1/8 and eps>=0")
    return F(1,2)-F(1800)*eps/h**4


def support_lower_budget(h: F) -> F:
    h=_f(h)
    if h <= 0 or h > F(1,8):
        raise ValueError("require 0<h<=1/8")
    return h**4/F(7200)


def support_upper_budget(h: F) -> F:
    h=_f(h)
    if h <= 0 or h > F(1,8):
        raise ValueError("require 0<h<=1/8")
    return F(15)*h**4


def two_state_common_phase_defect(c: F, sqrt_minus: F, sqrt_plus: F) -> F:
    c,sm,sp=map(_f,(c,sqrt_minus,sqrt_plus))
    if sm <= 0 or sp <= 0 or (sm*sm+sp*sp) != 2*c:
        raise ValueError("supplied roots must have average squared support c")
    a1=(sm+sp)/2
    return c-a1*a1


def coherent_single_from_a1(a1: F) -> list[tuple[F,F]]:
    a1=_f(a1)
    if a1 <= 0 or a1 > 1:
        raise ValueError("require 0<a1<=1")
    return [(a1*a1,F(1))]


def baseline_centered_defect_lower(c: F, a1_abs: F, eps: F) -> F:
    c,a1_abs,eps=map(_f,(c,a1_abs,eps))
    if eps < 0 or 1-eps < 0 or c-eps < 0 or a1_abs < 0:
        raise ValueError("invalid baseline/error range")
    return (1-eps)*(c-eps)-(a1_abs+eps)**2
