
"""
Targeted finite-section search for negative directions of the localized Weil form.

This is an exploratory numerical instrument, not a proof or disproof of RH.

It implements Masatoshi Suzuki's 2026 continuous screw-function kernel g(t)
and searches finite subspaces made from:
  1. reciprocal-scale phase-locked bump pairs centered at ±(log q)/2
     for prime powers q;
  2. discrete prolate-spheroidal transition modes near the
     time-frequency concentration boundary;
  3. compact chirped modes.

A negative output is only a candidate. It must survive:
  - grid refinement;
  - basis stabilization;
  - independent arithmetic-side evaluation;
  - rigorous interval arithmetic with an explicit error budget.

Dependencies: numpy, scipy, pandas
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Iterable

import numpy as np
import pandas as pd
from scipy import linalg, special
from scipy.linalg import toeplitz
from scipy.signal.windows import dpss


def von_mangoldt_prefix(limit: int):
    """Prefix sums needed for sum_{n<=exp(t)} Lambda(n)/sqrt(n)*(t-log n)."""
    lam = np.zeros(limit + 1, dtype=float)
    is_prime = np.ones(limit + 1, dtype=bool)
    is_prime[:2] = False

    for p in range(2, limit + 1):
        if is_prime[p]:
            if p * p <= limit:
                is_prime[p * p : limit + 1 : p] = False
            log_p = math.log(p)
            power = p
            while power <= limit:
                lam[power] = log_p
                if power > limit // p:
                    break
                power *= p

    indices = np.arange(limit + 1, dtype=float)
    denom = np.sqrt(np.maximum(indices, 1.0))
    a = lam / denom
    b = a * np.log(np.maximum(indices, 1.0))
    return np.cumsum(a), np.cumsum(b), lam


def prime_powers_upto(limit: int) -> list[int]:
    _, _, lam = von_mangoldt_prefix(limit)
    return [n for n in range(2, limit + 1) if lam[n] > 0]


def screw_g_values(t_values: np.ndarray, max_lerch_terms: int = 30000) -> np.ndarray:
    """
    Evaluate Suzuki's continuous screw function g(t), equation (1.3) of
    arXiv:2606.09096, in double precision.

    The Hurwitz-Lerch term is evaluated by its positive series.
    """
    ts = np.abs(np.asarray(t_values, dtype=float))
    result = np.zeros_like(ts)

    positive = ts > 0
    t = ts[positive]
    if t.size == 0:
        return result

    max_n = int(np.floor(np.exp(np.max(t)) + 1e-12))
    prefix_a, prefix_b, _ = von_mangoldt_prefix(max_n)
    cutoffs = np.floor(np.exp(t) + 1e-12).astype(int)

    prime_term = t * prefix_a[cutoffs] - prefix_b[cutoffs]

    # Phi(exp(-2t), 2, 1/4) = sum_{n>=0} exp(-2tn)/(n+1/4)^2.
    z = np.exp(-2.0 * t)
    lerch = np.zeros_like(t)
    z_power = np.ones_like(t)

    for n in range(max_lerch_terms):
        term = z_power / (n + 0.25) ** 2
        lerch += term
        z_power *= z
        if n > 100 and np.max(np.abs(term)) < 1e-15:
            break

    phi_at_one = float(special.polygamma(1, 0.25))
    psi_quarter = float(special.digamma(0.25))

    archimedean = (
        -0.5 * t * (psi_quarter - math.log(math.pi))
        - 0.25 * (phi_at_one - np.exp(-0.5 * t) * lerch)
    )

    result[positive] = (
        -4.0 * (np.exp(0.5 * t) + np.exp(-0.5 * t) - 2.0)
        + prime_term
        + archimedean
    )
    return result


def smooth_bump(x: np.ndarray, center: float, width: float) -> np.ndarray:
    """C-infinity compact bump supported on (center-width, center+width)."""
    z = (x - center) / width
    out = np.zeros_like(x)
    mask = np.abs(z) < 1.0
    out[mask] = np.exp(-1.0 / (1.0 - z[mask] ** 2))
    return out


def build_targeted_basis(
    a: float,
    q_max: int,
    grid_size: int = 600,
    bump_width: float = 0.12,
    dpss_count: int = 12,
):
    """
    Construct weighted-orthonormal zero-mean basis vectors on (-a,a).

    Reciprocal-scale modes are centered at ±log(q)/2, so their autocorrelation
    targets the prime-power lag log(q).
    """
    h = 2.0 * a / grid_size
    x = -a + (np.arange(grid_size) + 0.5) * h

    columns = []

    for q in prime_powers_upto(q_max):
        center = 0.5 * math.log(q)
        if center + bump_width >= a:
            continue

        plus = smooth_bump(x, center, bump_width)
        minus = smooth_bump(x, -center, bump_width)

        odd = plus - minus
        columns.append(odd)

        even = plus + minus
        even -= np.mean(even)
        columns.append(even)

    # Discrete approximations to time-frequency transition modes.
    sequences, concentration = dpss(
        grid_size,
        NW=12,
        Kmax=min(50, grid_size - 1),
        return_ratios=True,
    )
    transition_indices = np.argsort(np.abs(concentration - 0.5))[:dpss_count]
    for index in transition_indices:
        mode = sequences[index].copy()
        mode -= np.mean(mode)
        columns.append(mode)

    # Compact chirps provide highly nonstationary phase.
    window = np.zeros_like(x)
    inside = np.abs(x) < a
    window[inside] = np.exp(-1.0 / (1.0 - (x[inside] / a) ** 2))
    for alpha in (2.0, 4.0, 8.0, 12.0):
        mode = window * np.sin(alpha * x * x + (alpha / 3.0) * x)
        mode -= np.mean(mode)
        columns.append(mode)

    raw = np.column_stack(columns)

    # Weighted SVD produces an L2-orthonormal basis and drops near dependencies.
    u, singular_values, _ = np.linalg.svd(np.sqrt(h) * raw, full_matrices=False)
    rank = int(np.sum(singular_values > 1e-9 * singular_values[0]))
    basis = u[:, :rank] / np.sqrt(h)

    return x, h, basis, rank


def scan_one(
    q_max: int,
    grid_size: int = 600,
    bump_width: float = 0.12,
):
    """
    Return two exploratory minima.

    min_L2:
      smallest eigenvalue of the localized continuous-kernel Weil form
      on the selected L2-orthonormal finite section.

    min_generalized:
      smallest generalized eigenvalue relative to the inverse Neumann
      Laplacian kernel. This approximates the localized Aa Rayleigh quotient.
    """
    a = 0.5 * math.log(q_max) + bump_width + 0.03
    x, h, basis, rank = build_targeted_basis(
        a=a,
        q_max=q_max,
        grid_size=grid_size,
        bump_width=bump_width,
    )

    g_column = screw_g_values(np.arange(grid_size) * h)
    g_kernel = toeplitz(g_column)

    xx = x[:, None]
    yy = x[None, :]
    inverse_neumann_kernel = (
        (xx * xx + yy * yy) / (4.0 * a)
        - np.abs(xx - yy) / 2.0
        + a / 6.0
    )

    weil_matrix = h * h * (basis.T @ g_kernel @ basis)
    denominator_matrix = h * h * (basis.T @ inverse_neumann_kernel @ basis)

    weil_matrix = 0.5 * (weil_matrix + weil_matrix.T)
    denominator_matrix = 0.5 * (
        denominator_matrix + denominator_matrix.T
    )

    min_l2 = float(linalg.eigvalsh(weil_matrix, subset_by_index=[0, 0])[0])
    min_generalized = float(
        linalg.eigh(
            weil_matrix,
            denominator_matrix,
            subset_by_index=[0, 0],
            eigvals_only=True,
        )[0]
    )

    return {
        "q_max": q_max,
        "a": a,
        "grid_size": grid_size,
        "basis_rank": rank,
        "min_L2": min_l2,
        "min_generalized": min_generalized,
    }


def main():
    q_values = [8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096]
    rows = [scan_one(q) for q in q_values]
    frame = pd.DataFrame(rows)
    frame.to_csv("weil_black_swan_scan.csv", index=False)
    print(frame.to_string(index=False))


if __name__ == "__main__":
    main()
