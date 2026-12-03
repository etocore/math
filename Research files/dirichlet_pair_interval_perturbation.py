#!/usr/bin/env python3
"""Rigorous interval perturbation certificate for two real quadratic Dirichlet L-functions.

Default pair: chi_{-3} -> chi_{-4}, on the 12 Gaussian packets centered at
+/- (1/2)log q for q in {2,3,4,5,7,8}, sigma=0.1.

Certifies operator-norm bounds in the packet Gram metric by proving
    t B - H > 0 and t B + H > 0,
where H is the interval enclosure of the prime-side difference, or the full
same-parity operator difference including log(q2/q1) B.

This is a finite-dimensional statement only. It has no GRH implication.
"""
from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path

import mpmath as mp
from mpmath import iv

iv.dps = 35
mp.mp.dps = 80
T0 = time.time()

SIG = iv.mpf(1) / 10
SIG2 = SIG * SIG
SPI = iv.sqrt(iv.pi)


def lo(x): return mp.mpf(x.a)
def hi(x): return mp.mpf(x.b)
def mid(x): return (lo(x) + hi(x)) / 2


def kron(a: int, n: int) -> int:
    if n == 0:
        return 1 if abs(a) == 1 else 0
    s = 1
    if n < 0:
        n = -n
        if a < 0:
            s = -s
    e = 0
    while n % 2 == 0:
        n //= 2
        e += 1
    if e:
        if a % 2 == 0:
            return 0
        s *= (1 if a % 8 in (1, 7) else -1) ** e
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                s = -s
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            s = -s
        a %= n
    return s if n == 1 else 0


def G(x):
    return SIG * SPI * iv.exp(-x * x / (4 * SIG2))


def rowsum_up(M):
    return max(sum(hi(abs(x)) for x in row) for row in M)


def colsum_up(M):
    nr, nc = len(M), len(M[0])
    return max(sum(hi(abs(M[i][j])) for i in range(nr)) for j in range(nc))


def certify_pd(Miv):
    """Rump-style positive-definiteness certificate for a symmetric interval matrix."""
    n = len(Miv)
    Mmid = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            Mmid[i, j] = mid(Miv[i][j])
    try:
        R = mp.cholesky(Mmid)
    except Exception:
        return {"ok": False, "reason": "midpoint Cholesky failed"}

    Rinv = mp.inverse(R)
    Riv = [[iv.mpf(mp.nstr(R[i, j], 70)) for j in range(n)] for i in range(n)]
    Rinviv = [[iv.mpf(mp.nstr(Rinv[i, j], 70)) for j in range(n)] for i in range(n)]

    E = [[sum(Rinviv[i][k] * Riv[k][j] for k in range(n))
          - (iv.mpf(1) if i == j else iv.mpf(0))
          for j in range(n)] for i in range(n)]
    eta = rowsum_up(E)
    if eta >= 1:
        return {"ok": False, "reason": "inverse residual eta >= 1", "eta": mp.nstr(eta, 25)}

    b2 = mp.sqrt(rowsum_up(Rinviv) * colsum_up(Rinviv)) / (1 - eta)
    s0 = 1 / (b2 * b2)
    D = [[Miv[i][j] - sum(Riv[i][k] * Riv[j][k] for k in range(n))
          for j in range(n)] for i in range(n)]
    rho = rowsum_up(D)
    return {
        "ok": bool(s0 > rho),
        "s0": mp.nstr(s0, 30),
        "rho": mp.nstr(rho, 30),
        "eta": mp.nstr(eta, 20),
        "margin": mp.nstr(s0 - rho, 30),
    }


def certify_norm(H, B, t):
    tv = iv.mpf(str(t))
    n = len(B)
    plus = [[tv * B[i][j] + H[i][j] for j in range(n)] for i in range(n)]
    minus = [[tv * B[i][j] - H[i][j] for j in range(n)] for i in range(n)]
    cp = certify_pd(plus)
    cm = certify_pd(minus)
    return {"t": str(t), "ok": bool(cp.get("ok") and cm.get("ok")), "tB_plus_H": cp, "tB_minus_H": cm}


def prime_powers(cutoff: int):
    iscomp = [False] * (cutoff + 1)
    primes = []
    for p in range(2, cutoff + 1):
        if not iscomp[p]:
            primes.append(p)
            if p * p <= cutoff:
                for m in range(p * p, cutoff + 1, p):
                    iscomp[m] = True
    out = []
    for p in primes:
        pk = p
        while pk <= cutoff:
            out.append((pk, p))
            pk *= p
    return sorted(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d1", type=int, default=-3)
    ap.add_argument("--d2", type=int, default=-4)
    ap.add_argument("--centers", default="2,3,4,5,7,8")
    ap.add_argument("--prime-cutoff", type=int, default=1000)
    ap.add_argument("--out", default="dirichlet_pair_interval_perturbation.json")
    args = ap.parse_args()

    d1, d2 = args.d1, args.d2
    parity1 = 0 if d1 > 0 else 1
    parity2 = 0 if d2 > 0 else 1
    if parity1 != parity2:
        raise SystemExit("This certificate currently requires equal parity, so the gamma weights cancel.")

    center_qs = tuple(int(x) for x in args.centers.split(",") if x)
    mus = []
    for q in center_qs:
        mus += [iv.log(q) / 2, -iv.log(q) / 2]
    mus = sorted(mus, key=lambda z: float(mid(z)))
    n = len(mus)
    D = max(abs(mid(mus[i] - mus[j])) for i in range(n) for j in range(n))
    Div = iv.mpf(mp.nstr(D, 60))

    B = [[G(mus[i] - mus[j]) for j in range(n)] for i in range(n)]
    Hprime = [[iv.mpf(0) for _ in range(n)] for _ in range(n)]

    nonzero_terms = 0
    max_abs_delta_chi = 0
    for nn, p in prime_powers(args.prime_cutoff):
        delta = kron(d2, nn) - kron(d1, nn)
        if delta == 0:
            continue
        nonzero_terms += 1
        max_abs_delta_chi = max(max_abs_delta_chi, abs(delta))
        u = iv.log(nn)
        coeff = iv.mpf(delta) * iv.log(p) / iv.sqrt(nn)
        for i in range(n):
            for j in range(n):
                lag = mus[i] - mus[j]
                # T_n = -(G(log n-lag)+G(-log n-lag)).
                Hprime[i][j] -= coeff * (G(u - lag) + G(-u - lag))

    # Absolute entrywise tail.  Existing one-character bound multiplied by two
    # because |chi_2(n)-chi_1(n)| <= 2.
    cutoff = args.prime_cutoff
    u0 = iv.log(cutoff + 1)
    E0 = iv.exp(-(u0 - Div) ** 2 / (4 * SIG2))
    beta = (u0 - Div) / (2 * SIG2)
    one_char_tail = 2 * SIG * SPI * (u0 / iv.sqrt(cutoff + 1) * E0) * (1 + iv.mpf(cutoff + 1) / (beta - 2))
    tail = 2 * one_char_tail
    for i in range(n):
        for j in range(n):
            Hprime[i][j] += iv.mpf([-1, 1]) * tail

    conductor_shift = iv.log(iv.mpf(abs(d2)) / iv.mpf(abs(d1)))
    Hfull = [[Hprime[i][j] + conductor_shift * B[i][j] for j in range(n)] for i in range(n)]

    # A compact ladder around the floating values.  The first successful value
    # is already a rigorous upper bound; lower failed values are diagnostic only.
    prime_candidates = ["2.95", "2.96", "2.965", "2.97", "2.98", "3.00"]
    full_candidates = ["2.92", "2.93", "2.933", "2.934", "2.94", "2.95", "3.00"]

    def run_ladder(H, candidates):
        attempts = []
        best = None
        for t in candidates:
            c = certify_norm(H, B, t)
            attempts.append(c)
            if c["ok"]:
                best = c
                break
        return {"certified": best, "attempts": attempts}

    prime_result = run_ladder(Hprime, prime_candidates)
    full_result = run_ladder(Hfull, full_candidates)

    # Also certify the simple triangle estimate ||Hfull|| <= log(q2/q1)+||Hprime||.
    triangle = None
    if prime_result["certified"]:
        triangle = mp.mpf(prime_result["certified"]["t"]) + hi(conductor_shift)

    result = {
        "status": "CERTIFIED" if prime_result["certified"] and full_result["certified"] else "NOT_CERTIFIED",
        "theorem_scope": "finite 12-dimensional Gaussian packet space; same-parity real quadratic Dirichlet pair; no GRH implication",
        "pair": {"d1": d1, "q1": abs(d1), "d2": d2, "q2": abs(d2), "parity": parity1},
        "sigma": "0.1",
        "centers_q": list(center_qs),
        "dimension": n,
        "prime_cutoff": cutoff,
        "nonzero_prime_power_differences_through_cutoff": nonzero_terms,
        "max_abs_character_difference": max_abs_delta_chi,
        "entrywise_prime_tail_bound": mp.nstr(hi(tail), 30),
        "conductor_shift_log_q2_over_q1": mp.nstr(mid(conductor_shift), 40),
        "prime_difference_norm": prime_result,
        "full_difference_norm": full_result,
        "triangle_full_bound_from_prime_certificate": mp.nstr(triangle, 30) if triangle is not None else None,
        "certified_implication": (
            "For every ordered generalized eigenvalue lambda_j on this packet space, "
            "|lambda_j(chi_d2)-lambda_j(chi_d1)| is at most the certified full-difference norm bound."
        ),
        "rigor_model": "mpmath.iv outward intervals; exact integer Kronecker values; finite prime-power sum; explicit absolute tail; two residual-Cholesky certificates tB+/-H>0",
        "runtime_seconds": time.time() - T0,
    }

    out = Path(args.out)
    out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
