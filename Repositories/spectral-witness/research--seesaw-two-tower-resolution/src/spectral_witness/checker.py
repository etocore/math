"""Conditional two-state enclosure checker. See docs/TRUST.md.

Acceptance uses exact Fraction operations only. Input observations and their
error budgets are hypotheses, not facts verified by this program. The complete
Python checker is NOT yet proved equivalent to the Lean formal core.
"""
from __future__ import annotations

from fractions import Fraction as Q
import json
from pathlib import Path
import re
from typing import Any

from .exact import compress, hankels, mul, pencil_polynomial, root_intervals
from .exact import spd2, sub_scaled, transpose

SCHEMA = "spectral-witness/two-state@1"
MAX_BYTES = 65536
MAX_RATIONAL_CHARS = 1024
FIELDS = frozenset({"schema", "assumed_state_count", "xmax",
    "observed_coefficients", "coefficient_error_budgets", "compression_basis",
    "metric_lower_bound", "discriminant_sqrt_interval", "spectrum_intervals"})


class CertificateError(ValueError):
    """Malformed or mathematically rejected certificate."""


def rational(value: Any) -> Q:
    # Do not silently reinterpret JSON binary floats or booleans as rationals.
    if not isinstance(value, str) or len(value) > MAX_RATIONAL_CHARS:
        raise CertificateError("rational fields must be bounded integer/fraction strings")
    if not re.fullmatch(r"-?(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?", value):
        raise CertificateError("invalid rational literal")
    return Q(value)


def array(value: Any, length: int, name: str) -> list:
    if not isinstance(value, list) or len(value) != length:
        raise CertificateError(f"{name}: expected a list of length {length}")
    return value


def matrix(value: Any, rows: int, cols: int, name: str) -> list[list[Q]]:
    return [[rational(v) for v in array(row, cols, name)]
            for row in array(value, rows, name)]


def _unique_object(pairs: list[tuple[str, Any]]) -> dict:
    out = {}
    for key, value in pairs:
        if key in out:
            raise CertificateError("duplicate JSON field")
        out[key] = value
    return out


def _reject_numeric(value: str) -> None:
    raise CertificateError("JSON noninteger numbers and constants are forbidden")


def loads_certificate(text: str) -> dict:
    if len(text.encode("utf-8")) > MAX_BYTES:
        raise CertificateError("certificate exceeds size limit")
    try:
        value = json.loads(text, object_pairs_hook=_unique_object,
                           parse_float=_reject_numeric, parse_constant=_reject_numeric)
    except (json.JSONDecodeError, RecursionError, ValueError) as exc:
        raise CertificateError(f"invalid certificate JSON: {exc}") from exc
    if not isinstance(value, dict):
        raise CertificateError("expected a JSON object")
    return value


def read_certificate(path: str | Path) -> dict:
    with Path(path).open("rb") as stream:
        data = stream.read(MAX_BYTES + 1)
    if len(data) > MAX_BYTES:
        raise CertificateError("certificate exceeds size limit")
    try:
        return loads_certificate(data.decode("utf-8"))
    except UnicodeError as exc:
        raise CertificateError("certificate must be UTF-8") from exc


def verify_certificate(cert: dict) -> dict:
    """Return exact-string enclosures or raise CertificateError; never fail open."""
    if not isinstance(cert, dict) or set(cert) != FIELDS:
        raise CertificateError("missing or unknown certificate fields")
    if cert["schema"] != SCHEMA:
        raise CertificateError("unsupported schema")
    if type(cert["assumed_state_count"]) is not int or cert["assumed_state_count"] != 2:
        raise CertificateError("this checker assumes exactly two states")
    raw = array(cert["observed_coefficients"], 4, "observed_coefficients")
    if not isinstance(raw[0], list) or len(raw[0]) not in (1, 2):
        raise CertificateError("expected one or two observed channels")
    channels = len(raw[0])
    c = [matrix(v, channels, channels, "coefficient") for v in raw]
    if any(v != transpose(v) for v in c):
        raise CertificateError("coefficient matrices must be symmetric")
    errors = [rational(v) for v in array(cert["coefficient_error_budgets"], 4, "budgets")]
    if min(errors) < 0:
        raise CertificateError("negative error budget")
    xmax = rational(cert["xmax"])
    if xmax <= 0:
        raise CertificateError("support bound must be positive")
    p = matrix(cert["compression_basis"], 2 * channels, 2, "compression_basis")
    beta = rational(cert["metric_lower_bound"])
    lo, hi = [rational(v) for v in array(cert["discriminant_sqrt_interval"], 2, "sqrt")]
    claimed = matrix(cert["spectrum_intervals"], 2, 2, "spectrum_intervals")
    eta0 = max(errors[0] + errors[1], errors[1] + errors[2])
    eta1 = max(errors[1] + errors[2], errors[2] + errors[3])
    h0, h1 = hankels(c)
    s = mul(transpose(p), p)
    b, a = compress(h0, p), compress(h1, p)
    if not (spd2(s) and beta > eta0 and spd2(sub_scaled(b, beta, s))):
        raise CertificateError("metric-floor or rank verification failed")
    poly = pencil_polynomial(a, b)
    try:
        roots = root_intervals(*poly, lo, hi)
    except ValueError as exc:
        raise CertificateError(str(exc)) from exc
    radius = (eta1 + xmax * eta0) / beta
    intervals = [[left - radius, right + radius] for left, right in roots]
    if claimed != intervals:
        raise CertificateError("reported intervals do not match the checked calculation")
    return {
        "status": "accepted",
        "claim": "conditional_two_state_spectral_enclosure",
        "arithmetic": "exact_rational",
        "conditional_on": ["exactly two positive rank-one residue states with lifted rank two",
                           "spectral support 0 <= x <= xmax",
                           "input operator-norm errors bounded by the declared budgets"],
        "radius": str(radius),
        "intervals": [[str(x) for x in row] for row in intervals],
        "disjoint": intervals[0][1] < intervals[1][0],
        "pencil_polynomial": [str(x) for x in poly],
        "formal_status": "two-channel mathematical theorem in Lean; Python/JSON correspondence not yet formalized; require matching revision CI",
    }
