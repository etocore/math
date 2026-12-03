"""Exact polynomial-filter witnesses; research, not a formally verified checker.

The finite bound receives measurements and a proposed filter, never hidden atoms.
The observation/error assumptions are supplied, not inferred from arithmetic.
"""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction as F
from math import comb, factorial
from typing import Mapping, Sequence


def rational(x: int | F) -> F:
    if type(x) is int or isinstance(x, F):
        return F(x)
    raise ValueError("expected an integer or Fraction, not float/bool")


def add(a: Sequence[F], b: Sequence[F]) -> list[F]:
    out = [F(0)] * max(len(a), len(b))
    for i, x in enumerate(a): out[i] += x
    for i, x in enumerate(b): out[i] += x
    return trim(out)


def trim(p: Sequence[F]) -> list[F]:
    out = list(p)
    while len(out) > 1 and out[-1] == 0: out.pop()
    return out


def scale(p: Sequence[F], s: F) -> list[F]:
    return trim([s * a for a in p])


def mul(a: Sequence[F], b: Sequence[F]) -> list[F]:
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): out[i+j] += x*y
    return trim(out)


def evaluate(p: Sequence[F], x: F) -> F:
    out = F(0)
    for a in reversed(p): out = out*x + a
    return out


def affine(p: Sequence[F], offset: F, slope: F) -> list[F]:
    out, power = [F(0)], [F(1)]
    for a in p:
        out = add(out, scale(power, a))
        power = mul(power, [offset, slope])
    return out


def localized(a: F, d: F, zeros: Sequence[F]) -> tuple[list[F], F]:
    """Return (1-(x-a)^2/d^2)*ell(x)^2 and an in-band ell^2 bound.

    Outside the closed band the polynomial is nonpositive. Inside, it is
    bounded above by the returned positive multiplier, for EVERY real x.
    """
    a, d = rational(a), rational(d)
    if d <= 0: raise ValueError("positive band half-width required")
    ell, cap = [F(1)], F(1)
    for b in zeros:
        b = rational(b)
        if a == b: raise ValueError("filter zero coincides with band center")
        ell = mul(ell, [-b/(a-b), 1/(a-b)])
        cap *= (1+d/abs(a-b))**2
    loc = [1-a*a/(d*d), 2*a/(d*d), -1/(d*d)]
    return mul(loc, mul(ell, ell)), cap


@dataclass(frozen=True)
class Filter:
    center: F
    half_width: F
    zeros: tuple[F, ...]
    direction: tuple[F, F]


@dataclass(frozen=True)
class Bound:
    score: F
    penalty: F
    cap: F
    projected_lower: F
    trace_lower: F


def band_bound(entries: Mapping[tuple[int, str], F], errors: Mapping[int, F],
               proposal: Filter) -> Bound:
    """Conditional bound from full matrices or required scalar-only entries.

    For a full measured matrix, errors[r] is its operator-norm bound. For a
    scalar-only order, the direction must use only that diagonal entry and
    errors[r] is its absolute bound. Missing required data are rejected.
    """
    if len(proposal.direction) != 2: raise ValueError("two-component direction required")
    u, v = map(rational, proposal.direction)
    norm2 = u*u + v*v
    if norm2 == 0: raise ValueError("nonzero direction required")
    p, cap = localized(proposal.center, proposal.half_width, proposal.zeros)
    score, penalty = F(0), F(0)
    terms = (("11", u*u), ("12", 2*u*v), ("22", v*v))
    for r, coefficient in enumerate(p):
        if coefficient == 0: continue
        if r not in errors: raise ValueError(f"missing error bound at order {r}")
        error = rational(errors[r])
        if error < 0: raise ValueError("negative error bound")
        value = F(0)
        for component, weight in terms:
            if not weight: continue
            if (r, component) not in entries:
                raise ValueError(f"unmeasured required entry {(r, component)}")
            value += weight * rational(entries[r, component])
        score += coefficient * value
        penalty += abs(coefficient) * norm2 * error
    lower = (score-penalty)/cap
    return Bound(score, penalty, cap, lower, lower/norm2)


def accepted_claim(entries, errors, proposal: Filter, claimed_trace: F) -> bool:
    return rational(claimed_trace) <= band_bound(entries, errors, proposal).trace_lower


def nodes(k: int) -> list[F]:
    if type(k) is not int or k < 2: raise ValueError("k must be an integer >=2")
    return [F(2*i+1-k) for i in range(k)]


def weights(k: int) -> list[F]:
    nodes(k)
    return [F(comb(2*k, 2*i+1), 2**(2*k-1)) for i in range(k)]


def filters(k: int, h: F, kappa: F, kind: str) -> list[Filter]:
    zz = nodes(k); h, kappa = rational(h), rational(kappa)
    if not 0 < h <= F(1,4*k) or not 0 <= kappa <= F(1,4):
        raise ValueError("outside theorem parameter box")
    xx = [F(1,2)+h*z for z in zz]
    out = []
    for i, z in enumerate(zz):
        if kind == "scalar":
            out.append(Filter(xx[i], h/2, tuple(x for j,x in enumerate(xx) if j!=i), (F(1),F(0))))
        elif kind == "channel":
            j = max((j for j in range(k) if j!=i), key=lambda j: abs(zz[j]-z))
            u = (kappa*zz[j]/(zz[j]-z), -1/(zz[j]-z))
            out.append(Filter(xx[i], h/2, tuple(x for n,x in enumerate(xx) if n not in (i,j)), u))
        else: raise ValueError("unknown filter kind")
    return out


def constants(k: int) -> tuple[list[F], list[F], F]:
    """Explicit uniform raw-coordinate costs and sufficient c_k>0.

    Proof: h^d ||p((x-c)/h)||_1 <= sum_l |p_l|(1+c)^l H^(d-l), h<=H.
    This finite calculation supplies constants, not a proof by parameter grid.
    """
    zz, ww, H = nodes(k), weights(k), F(1,4*k)
    ds, dc = [], []
    for i, z in enumerate(zz):
        ps, _ = localized(z,F(1,2),[a for j,a in enumerate(zz) if j!=i])
        j = max((j for j in range(k) if j!=i), key=lambda j:abs(zz[j]-z))
        pc, _ = localized(z,F(1,2),[a for n,a in enumerate(zz) if n not in (i,j)])
        d = 2*k
        ds.append(sum(abs(a)*F(3,2)**l*H**(d-l) for l,a in enumerate(ps)))
        d = 2*k-2
        norm_cap = (1+zz[j]**2/16)/(zz[j]-z)**2
        dc.append(norm_cap*sum(abs(a)*F(3,2)**l*H**(d-l) for l,a in enumerate(pc)))
    ck = min([w/(4*d) for w,d in zip(ww,ds)]+[w/(4*d) for w,d in zip(ww,dc)])
    return ds,dc,ck


# Generator and countermodel utilities below are NOT used by band_bound.
Atom = tuple[F, F, tuple[F,F]]  # location, nonnegative scalar weight, coupling


def interlacing(k: int,h:F,kappa:F,parity:int) -> list[Atom]:
    nodes(k); h,kappa=rational(h),rational(kappa)
    if not 0<h<=F(1,4*k) or not 0<=kappa<=F(1,4) or parity not in (0,1):
        raise ValueError("invalid model parameters")
    return [(F(1,2)+(j-k)*h,F(comb(2*k,j),2**(2*k-1)),(F(1),kappa*(j-k)))
            for j in range(2*k+1) if j%2==parity]


def missing_fifth_model(h:F,kappa:F) -> list[Atom]:
    h,kappa=rational(h),rational(kappa)
    if not 0<h<=F(1,12) or not 0<=kappa<=F(1,4): raise ValueError("invalid model parameters")
    zz=[F(-11,4),F(-1),F(-3,4),F(3,4),F(1),F(11,4)]
    ww=[(36+17*h)/784,11*(6-17*h)/196,(92+935*h)/784,
        (92-935*h)/784,11*(6+17*h)/196,(36-17*h)/784]
    return [(F(1,2)+h*z,w,(F(1),kappa*z)) for z,w in zip(zz,ww)]


def moment_entries(atoms: Sequence[Atom],max_order:int) -> dict[tuple[int,str],F]:
    if type(max_order) is not int or max_order<0: raise ValueError("nonnegative order required")
    out={(r,t):F(0) for r in range(max_order+1) for t in ("11","12","22")}
    for x,w,(u,v) in atoms:
        x,w,u,v=map(rational,(x,w,u,v))
        if not 0<=x<=1 or w<0: raise ValueError("invalid positive spectrum")
        for r in range(max_order+1):
            for t,value in (("11",u*u),("12",u*v),("22",v*v)):
                out[r,t]+=w*x**r*value
    return out


def contract(entries: Mapping[tuple[int,str],F],k:int,completed:bool=True):
    keep={(r,t) for r in range(2*k-1) for t in ("11","12","22")}
    keep.add((2*k,"11"))
    if completed: keep.add((2*k-1,"11"))
    return {key:entries[key] for key in sorted(keep)}


def psd2(a:F,b:F,d:F)->bool:
    return a>=0 and d>=0 and a*d>=b*b


def compatible(entries:Mapping[tuple[int,str],F], errors:Mapping[int,F], atoms:Sequence[Atom])->bool:
    max_order=max(r for r,t in entries)
    truth=moment_entries(atoms,max_order)
    for r in sorted(set(r for r,t in entries)):
        e=rational(errors[r])
        if e<0: raise ValueError("negative error bound")
        keys={(t)for rr,t in entries if rr==r}
        if keys=={"11","12","22"}:
            a,b,d=(truth[r,t]-entries[r,t] for t in ("11","12","22"))
            if not (psd2(e-a,-b,e-d)and psd2(e+a,b,e+d)):return False
        elif keys=={"11"}:
            if abs(truth[r,"11"]-entries[r,"11"])>e:return False
        else: raise ValueError("unsupported observation block")
    return True


def band_trace(atoms:Sequence[Atom],center:F,half_width:F)->F:
    return sum((w*(u*u+v*v) for x,w,(u,v) in atoms if abs(x-center)<=half_width),F(0))


def A(k:int)->F:
    nodes(k)
    return F(factorial(2*k),2**(2*k-1))
