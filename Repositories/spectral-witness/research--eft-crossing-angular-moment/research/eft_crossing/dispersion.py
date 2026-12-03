"""Exact algebra supporting COMMON_SPECTATOR_DISPERSION.md.

This is not a QFT simulator, a dispersion-relation proof, or a loop calculator.
The physical assumptions are stated in the accompanying research note.
All acceptance/comparison operations here use integers and Fractions only.
"""
from __future__ import annotations
from fractions import Fraction as Q
from typing import Mapping, Sequence

Matrix = list[list[Q]]
Entry = tuple[int, str]


def rational(x: int | Q) -> Q:
    if type(x) is int or isinstance(x, Q):
        return Q(x)
    raise ValueError('exact integer or Fraction required')


def matrix(a: Sequence[Sequence[int | Q]]) -> Matrix:
    if not a or not a[0] or any(len(row) != len(a[0]) for row in a):
        raise ValueError('nonempty rectangular matrix required')
    return [[rational(x) for x in row] for row in a]


def outer(v: Sequence[int | Q]) -> Matrix:
    vv = [rational(x) for x in v]
    if not vv:
        raise ValueError('nonempty vector required')
    return [[x*y for y in vv] for x in vv]


def gram(rows: Sequence[Sequence[int | Q]]) -> Matrix:
    a = matrix(rows)
    return [[sum((row[i]*row[j] for row in a), Q(0))
             for j in range(len(a[0]))] for i in range(len(a[0]))]


def quadratic(a: Sequence[Sequence[int | Q]], v: Sequence[int | Q]) -> Q:
    a, v = matrix(a), [rational(x) for x in v]
    if len(a) != len(v) or len(a[0]) != len(v):
        raise ValueError('quadratic-form dimensions disagree')
    return sum((v[i]*a[i][j]*v[j] for i in range(len(v))
                for j in range(len(v))), Q(0))


def partial_crossing(a: Sequence[Sequence[int | Q]], n: int, leg: int) -> Matrix:
    """Pair tensor R_(ij,kl); leg 1 exchanges i,k, leg 2 exchanges j,l.

    This is an index operation, NOT a positive map on arbitrary pair tensors.
    """
    a = matrix(a)
    if type(n) is not int or n < 1 or len(a) != n*n or len(a[0]) != n*n:
        raise ValueError('expected an n^2 by n^2 pair tensor')
    if type(leg) is not int or leg not in (1, 2):
        raise ValueError('crossing leg must be 1 or 2')
    out = [[Q(0) for _ in range(n*n)] for _ in range(n*n)]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    out[n*i+j][n*k+l] = (a[n*k+j][n*i+l] if leg == 1
                                         else a[n*i+l][n*k+j])
    return out


def spectator_block(a: Sequence[Sequence[int | Q]], n: int, chi: int,
                    flavors: Sequence[int]) -> Matrix:
    a = matrix(a)
    if type(n) is not int or n < 1 or len(a) != n*n or len(a[0]) != n*n:
        raise ValueError('invalid pair tensor')
    if type(chi) is not int or not 0 <= chi < n or not flavors:
        raise ValueError('invalid spectator')
    if any(type(b) is not int or not 0 <= b < n for b in flavors):
        raise ValueError('invalid flavor')
    return [[a[n*chi+b][n*chi+d] for d in flavors] for b in flavors]


def cut_kernel(omega: int | Q, nu: int | Q) -> Q:
    """Sum of right/left twice-subtracted kernels, with common 1/pi omitted."""
    omega, nu = rational(omega), rational(nu)
    if omega <= abs(nu):
        raise ValueError('evaluation must be below the selected cut')
    return nu**2 / (omega**2*(omega-nu)) + nu**2 / (omega**2*(omega+nu))


def pole_amplitude(delta: int | Q, nu: int | Q) -> Q:
    delta, nu = rational(delta), rational(nu)
    if delta <= abs(nu):
        raise ValueError('subthreshold pole evaluation required')
    return 1/(delta-nu) + 1/(delta+nu) - 2/delta


def pole_moment(delta: int | Q, coupling_square: int | Q,
                lambda_sq: int | Q, order: int) -> Q:
    delta, g2, ls = map(rational, (delta, coupling_square, lambda_sq))
    if delta <= 0 or g2 < 0 or ls <= 0 or type(order) is not int or order < 0:
        raise ValueError('invalid pole data')
    # rho/pi = g^2 delta_Dirac(omega-delta); Lambda^4 = lambda_sq^2.
    return g2 * ls**(2*order+2) / delta**(2*order+3)


def support_endpoint(lambda_sq: int | Q, omega_min: int | Q) -> Q:
    ls, om = rational(lambda_sq), rational(omega_min)
    if ls <= 0 or om <= 0:
        raise ValueError('positive mass-squared scales required')
    return (ls/om)**2


def ir_power_integral(power: int, lo: int | Q, hi: int | Q) -> Q:
    lo, hi = rational(lo), rational(hi)
    if type(power) is not int or power < 0 or not 0 <= lo < hi:
        raise ValueError('invalid moment integration interval')
    return (hi**(power+1)-lo**(power+1))/(power+1)


def uniform_continuum(lo: int | Q, hi: int | Q, weight: int | Q,
                      direction: Sequence[int | Q], max_order: int) -> dict[Entry, Q]:
    """Synthetic PSD density weight*v v^T dx, not a computed QFT cut."""
    weight = rational(weight)
    vv = [rational(x) for x in direction]
    if weight < 0 or len(vv) != 2 or type(max_order) is not int or max_order < 0:
        raise ValueError('invalid continuum data')
    u, v = vv
    return {(r, label): weight*entry*ir_power_integral(r, lo, hi)
            for r in range(max_order+1)
            for label, entry in [('11',u*u),('12',u*v),('22',v*v)]}


def subtract_ir(observed: Mapping[Entry, Q], estimate: Mapping[Entry, Q],
                measurement_errors: Mapping[int, Q], ir_errors: Mapping[int, Q]
                ) -> tuple[dict[Entry, Q], dict[int, Q]]:
    """Subtract an estimated ENERGY-RESTRICTED IR moment, add both error bounds.

    Does not certify the physical IR estimate or assume the numerical residual
    itself is PSD. A true energy-restricted residual is positive by construction.
    """
    if not observed or set(observed) != set(estimate):
        raise ValueError('identical nonempty sets of measured entries required')
    for r, label in observed:
        if type(r) is not int or r < 0 or label not in ('11', '12', '22'):
            raise ValueError('invalid moment coordinate')
    out = {key: rational(observed[key])-rational(estimate[key]) for key in observed}
    errors = {}
    for r, _ in observed:
        if r not in measurement_errors or r not in ir_errors:
            raise ValueError('missing measurement or IR error')
        a, b = rational(measurement_errors[r]), rational(ir_errors[r])
        if a < 0 or b < 0:
            raise ValueError('negative error budget')
        errors[r] = a+b
    return out, errors


def threshold_tree_factor(delta: int | Q, light_mass_sq: int | Q) -> Q:
    """K0=0, coefficient of g g^T in A_tree(s=4m^2,t=0)."""
    delta, ms = rational(delta), rational(light_mass_sq)
    if ms <= 0 or delta <= 2*ms:
        raise ValueError('need m^2>0 and M^2=delta+2m^2>4m^2')
    return 8*ms**2 / (delta*(delta**2-4*ms**2))
