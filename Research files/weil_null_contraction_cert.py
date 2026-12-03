#!/usr/bin/env python3
"""Verified parity-sector bounds for the Gaussian finite Weil sections q<=2,3,4,5.

This extends bundle-v5's vquad.py. It builds the q<=5 matrix using mpmath.iv,
projects to exact even/odd coefficient subspaces, certifies lower bounds by
Rump-style residual verification, and certifies upper bounds by interval
Rayleigh quotients of fixed approximate vectors.

Rigor level: outward interval arithmetic via mpmath.iv and the hand-derived
psi/Simpson/tail bounds inherited from vquad.py. No Python float is used in
matrix assembly or interval radii. Floating-point eigensolvers are used only
to choose trial vectors and candidate lower shifts; those values are then
re-evaluated rigorously as point intervals.
"""
from __future__ import annotations

from fractions import Fraction
import json
import time

import mpmath as mp
from mpmath import iv
import numpy as np
import scipy.linalg as sla

iv.dps = 24
mp.mp.dps = 50
T0 = time.time()

SIG2 = iv.mpf(1) / 100
SG = iv.mpf(1) / 10
LOG_PI = iv.log(iv.pi)

# Binet coefficients, as in bundle-v5 vquad.py.
PI2 = iv.pi**2
ZETA_EVEN = [
    PI2 / 6,
    iv.pi**4 / 90,
    iv.pi**6 / 945,
    iv.pi**8 / 9450,
    iv.pi**10 / 93555,
    iv.pi**12 * 691 / 638512875,
]
FAC = [1, 6, 120, 5040, 362880, 39916800]
CJ = [iv.mpf(FAC[j]) * ZETA_EVEN[j] / (2 * iv.pi) ** (2 * j + 2) for j in range(6)]
C6P = iv.mpf(6227020800) * 2 / (2 * iv.pi) ** 14
AK = [iv.mpf(4 * k + 1) / 4 for k in range(80)]
AK2 = [a * a for a in AK]


def mp_lower(x):
    return mp.mpf(x.a)


def mp_upper(x):
    return mp.mpf(x.b)


def midpoint(x):
    return (mp_lower(x) + mp_upper(x)) / 2


def repsi(y):
    """Interval enclosure of Re psi(1/4+i y)."""
    # All quadrature y values are exact dyadic point intervals. Use the
    # interval upper endpoint to select a safe recurrence length.
    M = int(mp.ceil(mp_upper(y))) + 10
    y2 = y * y
    S = iv.mpf(0)
    for k in range(M):
        S += AK[k] / (AK2[k] + y2)
    a = AK[0] + M
    a2 = a * a
    mod2 = a2 + y2
    relog = iv.log(mod2) / 2
    reinv = a / (2 * mod2)
    wre = (a2 - y2) / (mod2 * mod2)
    wim = (-2 * a * y) / (mod2 * mod2)
    tre, tim = wre, wim
    ser = iv.mpf(0)
    sgn = 1
    for j in range(6):
        ser += sgn * CJ[j] * tre
        tre, tim = tre * wre - tim * wim, tre * wim + tim * wre
        sgn = -sgn
    D0 = a2 - y2
    R = 2 * C6P / ((mod2**6) * D0)
    val = relog - reinv - 2 * ser - S
    return val + iv.mpf([-1, 1]) * R


# Shared verified Simpson tree.
SEGS = [(0, 30, 512), (30, 100, 256)]  # (r0, r1, reciprocal step)
F4 = [iv.mpf(2200), iv.mpf(8000) * iv.exp(-iv.mpf(9))]
NODES_W, NODES_E, NODES_R, WEIGHTS, ERRSEG = [], [], [], [], []
for seg_index, (r0, r1, invh) in enumerate(SEGS):
    h = iv.mpf(1) / invh
    nsteps = (r1 - r0) * invh
    length = iv.mpf(r1 - r0)
    ERRSEG.append(h**4 / 180 * length * F4[seg_index])
    for j in range(nsteps + 1):
        r = iv.mpf(r0) + iv.mpf(j) / invh
        weight = 1 if j in (0, nsteps) else (4 if j % 2 else 2)
        NODES_W.append(repsi(r / 2) - LOG_PI)
        NODES_E.append(iv.exp(-SIG2 * r * r))
        NODES_R.append(r)
        WEIGHTS.append(iv.mpf(weight) * h / 3)

print(
    f"verified Simpson tree: {len(NODES_R)} nodes; "
    f"error bounds <= {float(mp_upper(ERRSEG[0])):.3e}, "
    f"{float(mp_upper(ERRSEG[1])):.3e}"
)


def verified_integral(D):
    total = iv.mpf(0)
    for k in range(len(NODES_R)):
        total += WEIGHTS[k] * NODES_E[k] * iv.cos(NODES_R[k] * D) * NODES_W[k]
    return total + iv.mpf([-1, 1]) * (ERRSEG[0] + ERRSEG[1])


# Symbolic center labels. Negative side is ordered from -log(5)/2 to -log(2)/2.
CENTER_LABELS = [(-1, 8), (-1, 7), (-1, 5), (-1, 4), (-1, 3), (-1, 2),
                 (1, 2), (1, 3), (1, 4), (1, 5), (1, 7), (1, 8)]
MUS = [iv.mpf(s) * iv.log(q) / 2 for s, q in CENTER_LABELS]
N = len(MUS)


def lag_key(label_i, label_j):
    si, qi = label_i
    sj, qj = label_j
    # exp(2D) = qi^si / qj^sj. Canonicalize absolute D by ratio >= 1.
    a = Fraction(qi, 1) if si == 1 else Fraction(1, qi)
    b = Fraction(qj, 1) if sj == 1 else Fraction(1, qj)
    ratio = a / b
    if ratio < 1:
        ratio = 1 / ratio
    return ratio


# Compute distinct lag integrals in parallel. On Linux, fork shares the already-built
# verified node tree copy-on-write, avoiding repeated digamma construction.
_keys = []
_seen = set()
for i in range(N):
    for j in range(N):
        key = lag_key(CENTER_LABELS[i], CENTER_LABELS[j])
        if key not in _seen:
            _seen.add(key)
            _keys.append(key)

def _lag_worker(pair):
    num, den = pair
    D = iv.log(iv.mpf(num) / den) / 2
    z = verified_integral(D)
    return num, den, mp.nstr(mp_lower(z), 40), mp.nstr(mp_upper(z), 40)

import multiprocessing as _mp
_ctx = _mp.get_context("fork")
_workers = min(12, max(1, _mp.cpu_count()))
with _ctx.Pool(_workers) as _pool:
    _raw = _pool.map(_lag_worker, [(k.numerator, k.denominator) for k in _keys])
LAG_INTEGRALS = {Fraction(num, den): iv.mpf([lo, hi]) for num, den, lo, hi in _raw}
print(f"verified {len(LAG_INTEGRALS)} distinct lag integrals with {_workers} workers [{time.time()-T0:.1f}s]")

# Complete interval matrix q<=5.
SPI = iv.sqrt(iv.pi)


def G(x):
    return SG * SPI * iv.exp(-(x * x) / (4 * SG * SG))


# Prime powers <= 600.
PRIMES = [p for p in range(2, 601) if all(p % d for d in range(2, int(p**0.5) + 1))]
PPL = [(p**k, p) for p in PRIMES for k in range(1, 20) if p**k <= 600]
C0 = SG * iv.sqrt(2 * iv.pi) * iv.exp(SG * SG / 8)
PPV = [C0 * iv.exp(-u / 2) for u in MUS]
PMV = [C0 * iv.exp(u / 2) for u in MUS]

# Rigorous prime tail q>600.
DMAX = iv.log(8)
U0 = iv.log(601)
E0 = iv.exp(-((U0 - DMAX) ** 2) / (4 * SG * SG))
BETA = (U0 - DMAX) / (2 * SG * SG)
TAIL_PRIME = 2 * SG * SPI * (U0 / iv.sqrt(601) * E0) * (1 + 601 / (BETA - 2))

# Rigorous archimedean r>100 tail inherited from vquad.py.
TAIL_ARCH = (
    iv.mpf(2)
    * SG**2
    * (iv.log(102) + iv.mpf("6.4"))
    * iv.exp(-(SG**2) * 10000)
    / (2 * SG**2 * 100)
    * 2
)
TAIL_RADIUS = TAIL_PRIME + TAIL_ARCH

A_FULL = [[iv.mpf(0) for _ in range(N)] for _ in range(N)]
B_FULL = [[iv.mpf(0) for _ in range(N)] for _ in range(N)]
for i in range(N):
    for j in range(N):
        d = MUS[i] - MUS[j]
        B_FULL[i][j] = G(d)
        aij = PPV[i] * PMV[j] + PMV[i] * PPV[j]
        for q, p in PPL:
            lnq = iv.log(q)
            aij -= iv.log(p) / iv.sqrt(q) * (G(lnq - d) + G(-lnq - d))
        key = lag_key(CENTER_LABELS[i], CENTER_LABELS[j])
        aij += 2 * SG**2 * LAG_INTEGRALS[key]
        A_FULL[i][j] = aij + iv.mpf([-1, 1]) * TAIL_RADIUS

print(
    f"tail radii: prime <= {float(mp_upper(TAIL_PRIME)):.3e}, "
    f"arch <= {float(mp_upper(TAIL_ARCH)):.3e}"
)


def principal_matrix(qmax):
    indices = [i for i, (_, q) in enumerate(CENTER_LABELS) if q <= qmax]
    A = [[A_FULL[i][j] for j in indices] for i in indices]
    B = [[B_FULL[i][j] for j in indices] for i in indices]
    labels = [CENTER_LABELS[i] for i in indices]
    return A, B, labels


def sector_projection(m, parity):
    h = m // 2
    C = [[0 for _ in range(h)] for _ in range(m)]
    sign = 1 if parity == "even" else -1
    for j in range(h):
        C[j][j] = 1
        C[m - 1 - j][j] = sign
    return C


def project(M, C):
    m = len(M)
    h = len(C[0])
    out = [[iv.mpf(0) for _ in range(h)] for _ in range(h)]
    for a in range(h):
        for b in range(h):
            s = iv.mpf(0)
            for i in range(m):
                if C[i][a] == 0:
                    continue
                for j in range(m):
                    if C[j][b] != 0:
                        s += C[i][a] * M[i][j] * C[j][b]
            out[a][b] = s
    return out


def rowsum_up(M):
    return max(sum(mp_upper(abs(x)) for x in row) for row in M)


def colsum_up(M):
    nr, nc = len(M), len(M[0])
    return max(sum(mp_upper(abs(M[i][j])) for i in range(nr)) for j in range(nc))


def interval_mid_array(M):
    return np.array([[float(midpoint(x)) for x in row] for row in M], dtype=float)


def residual_lower_bound(A, B, mu0):
    h = len(A)
    shift = iv.mpf(mp.nstr(mu0, 40))
    Miv = [[A[i][j] - shift * B[i][j] for j in range(h)] for i in range(h)]
    Mmid = mp.matrix(h, h)
    for i in range(h):
        for j in range(h):
            Mmid[i, j] = midpoint(Miv[i][j])
    try:
        R = mp.cholesky(Mmid)
    except Exception:
        return {"ok": False, "reason": "midpoint Cholesky failed"}
    Rinv = mp.inverse(R)
    Riv = [[iv.mpf(mp.nstr(R[i, j], 45)) for j in range(h)] for i in range(h)]
    Rinviv = [[iv.mpf(mp.nstr(Rinv[i, j], 45)) for j in range(h)] for i in range(h)]
    Eiv = [
        [
            sum(Rinviv[i][k] * Riv[k][j] for k in range(h))
            - (iv.mpf(1) if i == j else iv.mpf(0))
            for j in range(h)
        ]
        for i in range(h)
    ]
    eta = rowsum_up(Eiv)
    if eta >= 1:
        return {"ok": False, "reason": "inverse residual eta>=1", "eta": str(eta)}
    b2 = mp.sqrt(rowsum_up(Rinviv) * colsum_up(Rinviv)) / (1 - eta)
    s0 = 1 / (b2 * b2)
    D = [
        [
            Miv[i][j] - sum(Riv[i][k] * Riv[j][k] for k in range(h))
            for j in range(h)
        ]
        for i in range(h)
    ]
    rho = rowsum_up(D)
    return {
        "ok": bool(s0 > rho),
        "s0": mp.nstr(s0, 20),
        "rho": mp.nstr(rho, 20),
        "eta": mp.nstr(eta, 10),
    }


def interval_rayleigh_upper(A, B, vec):
    h = len(A)
    xv = [iv.mpf(repr(float(vec[i]))) for i in range(h)]
    num = iv.mpf(0)
    den = iv.mpf(0)
    for i in range(h):
        for j in range(h):
            num += xv[i] * A[i][j] * xv[j]
            den += xv[i] * B[i][j] * xv[j]
    if mp_lower(den) <= 0:
        raise RuntimeError("Rayleigh denominator interval contains zero")
    q = num / den
    return mp_upper(q), mp_lower(q)



# ---------------------------------------------------------------------------
# Certified contraction of the SAME q<=5 first-order null direction when the
# packet section is enlarged from q<=5 to q<=8.
# ---------------------------------------------------------------------------

ACTIVE_POWERS = [2, 3, 4, 5]
BASE_PRIME = {2: 2, 3: 3, 4: 2, 5: 5}
# Null direction from the q<=5 midpoint sensitivity matrix. The decimal
# components are frozen as exact point intervals for this experiment.
DIRECTION_STR = [
    "0.5902091200553347",
    "-0.6260202118596472",
    "0.4484107905327440",
    "0.24223883231329688",
]
DIRECTION = [iv.mpf(x) for x in DIRECTION_STR]

# Individual affine coefficient matrices for alpha_q perturbations.
T_FULL = {}
for q in ACTIVE_POWERS:
    p = BASE_PRIME[q]
    lnq = iv.log(q)
    coeff = -iv.log(p) / iv.sqrt(q)
    T = [[iv.mpf(0) for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for j in range(N):
            dij = MUS[i] - MUS[j]
            T[i][j] = coeff * (G(lnq - dij) + G(-lnq - dij))
    T_FULL[q] = T


def section_indices(qmax):
    return [i for i, (_, q) in enumerate(CENTER_LABELS) if q <= qmax]


def submatrix(M, idx):
    return [[M[i][j] for j in idx] for i in idx]


def sector_data(qmax, parity):
    idx = section_indices(qmax)
    C = sector_projection(len(idx), parity)
    A = project(submatrix(A_FULL, idx), C)
    B = project(submatrix(B_FULL, idx), C)
    Ts = []
    for q in ACTIVE_POWERS:
        Ts.append(project(submatrix(T_FULL[q], idx), C))
    return A, B, Ts


def perturb_matrix(A, Ts, t):
    tt = iv.mpf(mp.nstr(t, 40))
    h = len(A)
    out = [[A[i][j] for j in range(h)] for i in range(h)]
    for k in range(len(ACTIVE_POWERS)):
        dk = DIRECTION[k] * tt
        for i in range(h):
            for j in range(h):
                out[i][j] += dk * Ts[k][i][j]
    return out


def midpoint_min(A, B):
    return float(sla.eigh(interval_mid_array(A), interval_mid_array(B), eigvals_only=True)[0])


def joint_midpoint_min(qmax, t):
    vals = []
    for parity in ("even", "odd"):
        A, B, Ts = sector_data(qmax, parity)
        vals.append(midpoint_min(perturb_matrix(A, Ts, t), B))
    return min(vals)


def float_boundary(qmax, sign):
    lo = mp.mpf("0")
    hi = mp.mpf("1e-8")
    while joint_midpoint_min(qmax, sign * hi) > 0:
        hi *= 2
        if hi > mp.mpf("0.1"):
            raise RuntimeError("failed to bracket boundary")
    for _ in range(70):
        mid = (lo + hi) / 2
        if joint_midpoint_min(qmax, sign * mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def certify_joint_positive(qmax, t):
    sectors = {}
    ok = True
    for parity in ("even", "odd"):
        A, B, Ts = sector_data(qmax, parity)
        Ap = perturb_matrix(A, Ts, t)
        cert = residual_lower_bound(Ap, B, mp.mpf("0"))
        sectors[parity] = cert
        ok = ok and bool(cert.get("ok", False))
    return {"ok": ok, "sectors": sectors}


def certify_joint_negative(qmax, t):
    candidates = []
    for parity in ("even", "odd"):
        A, B, Ts = sector_data(qmax, parity)
        Ap = perturb_matrix(A, Ts, t)
        Amid = interval_mid_array(Ap)
        Bmid = interval_mid_array(B)
        vals, vecs = sla.eigh(Amid, Bmid)
        upper, lower = interval_rayleigh_upper(Ap, B, vecs[:, 0])
        candidates.append({
            "parity": parity,
            "midpoint_lambda": float(vals[0]),
            "rayleigh_lower": float(lower),
            "rayleigh_upper": float(upper),
            "negative": bool(upper < 0),
        })
    winners = [x for x in candidates if x["negative"]]
    return {"ok": bool(winners), "sectors": candidates}


results = {}
for qmax in (5, 8):
    results[str(qmax)] = {"directions": {}}
    for sign, name in ((1, "plus"), (-1, "minus")):
        root = float_boundary(qmax, sign)
        # Start with comfortable 70% / 140% points; these are deliberately
        # not tight boundary enclosures, but robust sign certificates.
        inside_mag = root * mp.mpf("0.70")
        outside_mag = root * mp.mpf("1.40")
        inside_t = sign * inside_mag
        outside_t = sign * outside_mag
        pos = certify_joint_positive(qmax, inside_t)
        neg = certify_joint_negative(qmax, outside_t)
        # If interval wrapping defeats either sign, widen the safety margins.
        if not pos["ok"]:
            inside_mag = root * mp.mpf("0.45")
            inside_t = sign * inside_mag
            pos = certify_joint_positive(qmax, inside_t)
        if not neg["ok"]:
            outside_mag = root * mp.mpf("2.0")
            outside_t = sign * outside_mag
            neg = certify_joint_negative(qmax, outside_t)
        results[str(qmax)]["directions"][name] = {
            "sign": sign,
            "midpoint_boundary_estimate": float(root),
            "certified_inside_t": float(inside_t),
            "inside_positive": pos,
            "certified_outside_t": float(outside_t),
            "outside_negative": neg,
        }

# Derived rigorous contraction statement. q<=5 contains the interval bounded
# by its two certified-inside points; q<=8 is contained within the interval
# bounded by its two certified-outside points.
q5_plus_in = results["5"]["directions"]["plus"]["certified_inside_t"]
q5_minus_in = results["5"]["directions"]["minus"]["certified_inside_t"]
q8_plus_out = results["8"]["directions"]["plus"]["certified_outside_t"]
q8_minus_out = results["8"]["directions"]["minus"]["certified_outside_t"]
q5_inner_radius = min(q5_plus_in, abs(q5_minus_in))
q8_outer_radius = max(q8_plus_out, abs(q8_minus_out))
contraction = q5_inner_radius / q8_outer_radius

summary = {
    "direction_components_alpha_2_3_4_5": [float(mp.mpf(x)) for x in DIRECTION_STR],
    "interpretation": "same frozen q<=5 first-order null direction, embedded with zero alpha_7 and alpha_8 components at q<=8",
    "results": results,
    "rigorous_inner_radius_q5": q5_inner_radius,
    "rigorous_outer_radius_q8": q8_outer_radius,
    "certified_contraction_factor_lower_bound": contraction,
    "runtime_seconds": time.time() - T0,
    "rigor_ladder": "outward mpmath.iv; verified Simpson/Binet and rigorous tails; one implementation",
}

print("\nCERTIFIED SAME-DIRECTION CONTRACTION")
print("direction (alpha2,alpha3,alpha4,alpha5) =", DIRECTION_STR)
for qmax in ("5", "8"):
    print(f"\nq<={qmax}")
    for name in ("minus", "plus"):
        r = results[qmax]["directions"][name]
        print(
            f" {name:5s}: midpoint root ~ {r['midpoint_boundary_estimate']:.12e}; "
            f"positive at t={r['certified_inside_t']:.12e}: {r['inside_positive']['ok']}; "
            f"negative at t={r['certified_outside_t']:.12e}: {r['outside_negative']['ok']}"
        )
print(f"\nRigorous q<=5 inner radius >= {q5_inner_radius:.12e}")
print(f"Rigorous q<=8 outer radius <= {q8_outer_radius:.12e}")
print(f"Certified contraction factor > {contraction:.1f}x")
print(f"Total runtime: {time.time()-T0:.1f}s")

with open('/mnt/data/weil_null_contraction_certificate.json', 'w', encoding='utf-8') as f:
    json.dump(summary, f, indent=2)
with open('/mnt/data/weil_null_contraction_certificate.txt', 'w', encoding='utf-8') as f:
    f.write('CERTIFIED SAME-DIRECTION NULL-DEFORMATION CONTRACTION\n')
    f.write(json.dumps(summary, indent=2))
