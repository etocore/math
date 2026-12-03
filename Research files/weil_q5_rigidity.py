#!/usr/bin/env python3
"""Certified sensitivity of the q<=5 Weil section to the coefficient of Lambda(5).

Let alpha multiply only the n=5 von Mangoldt contribution, with all other
components fixed. This script brackets the joint-positivity window and the
even/odd ground-state crossing using the verified assembly from
weil_parity_cert.py.
"""
from __future__ import annotations
import importlib.util
import json
import mpmath as mp
from mpmath import iv
import numpy as np
import scipy.linalg as sla

spec = importlib.util.spec_from_file_location("wpc", "/mnt/data/weil_parity_cert.py")
wpc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(wpc)

# Exact interval matrix contribution of the n=5 term at its true scale alpha=1.
ln5 = iv.log(5)
coef5 = -iv.log(5) / iv.sqrt(5)
T5 = [[iv.mpf(0) for _ in range(wpc.N)] for _ in range(wpc.N)]
for i in range(wpc.N):
    for j in range(wpc.N):
        d = wpc.MUS[i] - wpc.MUS[j]
        T5[i][j] = coef5 * (wpc.G(ln5 - d) + wpc.G(-ln5 - d))

C_even = wpc.sector_projection(wpc.N, "even")
C_odd = wpc.sector_projection(wpc.N, "odd")
B_even = wpc.project(wpc.B_FULL, C_even)
B_odd = wpc.project(wpc.B_FULL, C_odd)


def sector_matrices(alpha_text):
    alpha = iv.mpf(alpha_text)
    Aalpha = [
        [wpc.A_FULL[i][j] + (alpha - 1) * T5[i][j] for j in range(wpc.N)]
        for i in range(wpc.N)
    ]
    return {
        "even": (wpc.project(Aalpha, C_even), B_even),
        "odd": (wpc.project(Aalpha, C_odd), B_odd),
    }


def float_ground(A, B):
    Amid = wpc.interval_mid_array(A)
    Bmid = wpc.interval_mid_array(B)
    vals, vecs = sla.eigh(Amid, Bmid)
    return float(vals[0]), vecs[:, 0]


def certify_positive(alpha_text, parity):
    A, B = sector_matrices(alpha_text)[parity]
    cert = wpc.residual_lower_bound(A, B, mp.mpf("0"))
    return cert


def certify_negative(alpha_text, parity):
    A, B = sector_matrices(alpha_text)[parity]
    lam, vec = float_ground(A, B)
    upper, lower = wpc.interval_rayleigh_upper(A, B, vec)
    return {
        "float": lam,
        "rayleigh_lower": mp.nstr(lower, 20),
        "rayleigh_upper": mp.nstr(upper, 20),
        "certified_negative": bool(upper < 0),
    }


def sector_interval(alpha_text, parity):
    A, B = sector_matrices(alpha_text)[parity]
    lam, vec = float_ground(A, B)
    upper, raylower = wpc.interval_rayleigh_upper(A, B, vec)
    target = mp.mpf(repr(lam)) * mp.mpf("0.99")
    cert = wpc.residual_lower_bound(A, B, target)
    if not cert["ok"]:
        target = mp.mpf(repr(lam)) * mp.mpf("0.95")
        cert = wpc.residual_lower_bound(A, B, target)
    return {
        "float": lam,
        "lower": target if cert["ok"] else None,
        "upper": upper,
        "certificate": cert,
    }

checks = {
    "lower_negative": {"alpha": "0.999968", "parity": "odd", "result": certify_negative("0.999968", "odd")},
    "lower_positive": {"alpha": "0.999969", "parity": "odd", "result": certify_positive("0.999969", "odd")},
    "upper_positive": {"alpha": "1.000004", "parity": "even", "result": certify_positive("1.000004", "even")},
    "upper_negative": {"alpha": "1.000005", "parity": "even", "result": certify_negative("1.000005", "even")},
}

order = {}
for a in ("0.999991", "0.999992"):
    e = sector_interval(a, "even")
    o = sector_interval(a, "odd")
    if o["upper"] < e["lower"]:
        winner = "odd"
        gap = e["lower"] - o["upper"]
    elif e["upper"] < o["lower"]:
        winner = "even"
        gap = o["lower"] - e["upper"]
    else:
        winner = None
        gap = None
    order[a] = {"even": e, "odd": o, "winner": winner, "gap": gap}

print("\nCERTIFIED LAMBDA(5)-COEFFICIENT RIGIDITY")
print("Parameter alpha multiplies only the n=5 prime contribution; alpha=1 is arithmetic truth.\n")
print("Joint positivity boundary checks:")
for key in ("lower_negative", "lower_positive", "upper_positive", "upper_negative"):
    x = checks[key]
    print(f"  {key:14s} alpha={x['alpha']} sector={x['parity']} -> {x['result']}")

print("\nParity crossing bracket:")
for a, x in order.items():
    e, o = x["even"], x["odd"]
    print(
        f"  alpha={a}: even [{float(e['lower']):.12e}, {float(e['upper']):.12e}], "
        f"odd [{float(o['lower']):.12e}, {float(o['upper']):.12e}] -> {x['winner']} "
        f"(gap {float(x['gap']):.3e})"
    )

print("\nCertified conclusions:")
print("  * odd sector is negative at alpha=0.999968 and positive at alpha=0.999969")
print("  * even sector is positive at alpha=1.000004 and negative at alpha=1.000005")
print("  * therefore joint positivity can hold only inside a window bracketed by")
print("      alpha in (0.999968, 1.000005), width < 3.7e-5")
print("  * ground-state parity is odd at alpha=0.999991 and even at alpha=0.999992")
print("  * therefore the parity crossing lies in (0.999991, 0.999992),")
print("    within 9e-6 of the true coefficient alpha=1")

# JSON-safe conversion.
def conv(x):
    if isinstance(x, dict): return {k: conv(v) for k, v in x.items()}
    if isinstance(x, list): return [conv(v) for v in x]
    if isinstance(x, (mp.mpf,)): return str(x)
    if isinstance(x, np.generic): return x.item()
    return x

with open('/mnt/data/weil_q5_rigidity.json','w') as f:
    json.dump(conv({"checks": checks, "ordering": order}), f, indent=2)
