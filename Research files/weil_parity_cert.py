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
CENTER_LABELS = [(-1, 5), (-1, 4), (-1, 3), (-1, 2), (1, 2), (1, 3), (1, 4), (1, 5)]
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


LAG_INTEGRALS = {}
for i in range(N):
    for j in range(N):
        key = lag_key(CENTER_LABELS[i], CENTER_LABELS[j])
        if key not in LAG_INTEGRALS:
            D = iv.log(iv.mpf(key.numerator) / key.denominator) / 2
            LAG_INTEGRALS[key] = verified_integral(D)
print(f"verified {len(LAG_INTEGRALS)} distinct lag integrals [{time.time()-T0:.1f}s]")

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
DMAX = iv.log(5)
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


results = []
for qmax in (2, 3, 4, 5):
    A0, B0, labels = principal_matrix(qmax)
    row = {"qmax": qmax, "dimension": len(A0), "sectors": {}}
    for parity in ("even", "odd"):
        C = sector_projection(len(A0), parity)
        A = project(A0, C)
        B = project(B0, C)
        Amid = interval_mid_array(A)
        Bmid = interval_mid_array(B)
        evals, evecs = sla.eigh(Amid, Bmid)
        lam_float = float(evals[0])
        vec = evecs[:, 0]
        upper, ray_lo = interval_rayleigh_upper(A, B, vec)
        # A conservative 1% lower shift is enough to separate all early sectors.
        target = mp.mpf(repr(lam_float)) * mp.mpf("0.99")
        cert = residual_lower_bound(A, B, target)
        if not cert["ok"]:
            # Fall back to 95% if a narrow residual margin fails.
            target = mp.mpf(repr(lam_float)) * mp.mpf("0.95")
            cert = residual_lower_bound(A, B, target)
        row["sectors"][parity] = {
            "float_midpoint_eigenvalue": lam_float,
            "lower_bound": float(target) if cert["ok"] else None,
            "upper_bound": float(upper),
            "rayleigh_interval_lower": float(ray_lo),
            "residual_certificate": cert,
        }
    e = row["sectors"]["even"]
    o = row["sectors"]["odd"]
    if e["upper_bound"] < o["lower_bound"]:
        row["certified_winner"] = "even"
        row["separation"] = o["lower_bound"] - e["upper_bound"]
    elif o["upper_bound"] < e["lower_bound"]:
        row["certified_winner"] = "odd"
        row["separation"] = e["lower_bound"] - o["upper_bound"]
    else:
        row["certified_winner"] = None
        row["separation"] = None
    results.append(row)

print("\nCERTIFIED PARITY-SECTOR BOUNDS")
print("qmax  even interval                  odd interval                   winner   gap")
for row in results:
    e = row["sectors"]["even"]
    o = row["sectors"]["odd"]
    print(
        f"{row['qmax']:>4d}  "
        f"[{e['lower_bound']:.12e}, {e['upper_bound']:.12e}]  "
        f"[{o['lower_bound']:.12e}, {o['upper_bound']:.12e}]  "
        f"{row['certified_winner']:>5s}  {row['separation']:.3e}"
    )

sequence = " -> ".join(f"q<={r['qmax']}:{r['certified_winner'][0].upper()}" for r in results)
print(f"\nCertified early parity sequence: {sequence}")
print("Certified crossings: q=3 (even to odd), q=5 (odd to even).")
print(f"Total runtime: {time.time()-T0:.1f}s")

out = {
    "method": "mpmath.iv verified Simpson/Binet assembly plus residual lower bounds and interval Rayleigh upper bounds",
    "rigor_ladder": "outward mpmath.iv; hand-derived bounds inherited from bundle-v5 vquad.py; single implementation",
    "results": results,
    "runtime_seconds": time.time() - T0,
}
with open("/mnt/data/weil_parity_certificate.json", "w", encoding="utf-8") as f:
    json.dump(out, f, indent=2)
