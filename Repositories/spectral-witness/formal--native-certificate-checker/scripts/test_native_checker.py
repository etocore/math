#!/usr/bin/env python3
"""Exercise the real Lean entry point. Python supplies tests, not acceptance.

Invoked explicitly in the native CI job, not by ordinary unit-test discovery.
All accepted native outputs must match Python's exact arithmetic for this
shared two-channel contract. Deliberately unsupported one-channel input rejects.
"""
from fractions import Fraction
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "tests"))
from spectral_witness.checker import verify_certificate
from test_checker import make_exact


def run_case(data: bytes, expected: dict | None, label: str) -> None:
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "certificate.json"
        path.write_bytes(data)
        result = subprocess.run(
            ["lake", "env", "lean", "--run", "NativeMain.lean", str(path)],
            cwd=ROOT, text=True, capture_output=True, timeout=90)
    target = 0 if expected is not None else 2
    if result.returncode != target:
        raise AssertionError(f"{label}: expected exit {target}, got {result.returncode}\n"
                             f"{result.stdout}\n{result.stderr}")
    report = json.loads(result.stdout if target == 0 else result.stderr)
    assert report["status"] == ("accepted" if target == 0 else "rejected"), label
    if expected is not None:
        for key in ["intervals", "radius", "disjoint"]:
            assert report[key] == expected[key], (label, key, report, expected)
    print(f"PASS {label}", flush=True)


def main() -> None:
    count = 0
    def case(data, expected, label):
        nonlocal count
        run_case(data, expected, label)
        count += 1

    for path in sorted((ROOT / "certificates").glob("*.json")):
        data = path.read_bytes()
        case(data, verify_certificate(json.loads(data)), path.name)
    demo = json.loads((ROOT / "certificates/two_state_demo.json").read_text())
    expected = verify_certificate(demo)
    raw = json.dumps(demo)
    case(raw.replace('"xmax"', '"x\\u006dax"').encode(), expected, "escaped key")
    case(raw.replace('/', '\\/').encode(), expected, "escaped fraction slash")
    case(json.dumps(dict(reversed(list(demo.items())))).encode(), expected, "field order")
    for x1, x2 in [(Fraction(1, 2), Fraction(1, 2)),
                   (Fraction(1, 3), Fraction(2, 3)),
                   (Fraction(0), Fraction(1))]:
        cert = make_exact(x1, x2)
        case(json.dumps(cert).encode(), verify_certificate(cert), f"exact-{x1}-{x2}")

    mutations = [
        ("wrong state count", lambda c: c.update(assumed_state_count=3)),
        ("boolean state count", lambda c: c.update(assumed_state_count=True)),
        ("float state count", lambda c: c.update(assumed_state_count=2.0)),
        ("negative budget", lambda c: c.update(coefficient_error_budgets=["-1", "0", "0", "0"])),
        ("negative support", lambda c: c.update(xmax="-1")),
        ("zero support", lambda c: c.update(xmax="0")),
        ("forged floor", lambda c: c.update(metric_lower_bound="100")),
        ("margin equality", lambda c: c.update(metric_lower_bound="1/5000")),
        ("forged roots", lambda c: c.update(discriminant_sqrt_interval=["0", "0"])),
        ("negative sqrt", lambda c: c.update(discriminant_sqrt_interval=["-1", "1"])),
        ("reversed sqrt", lambda c: c.update(discriminant_sqrt_interval=["1", "0"])),
        ("forged interval", lambda c: c["spectrum_intervals"][0].__setitem__(0, "0")),
        ("singular basis", lambda c: c.update(compression_basis=[["1", "1"]] * 4)),
        ("asymmetry", lambda c: c["observed_coefficients"][0][0].__setitem__(1, "1")),
        ("wrong dimensions", lambda c: c.update(compression_basis=[["1", "0"]])),
        ("unknown field", lambda c: c.update(unknown="1")),
        ("missing field", lambda c: c.pop("xmax")),
        ("wrong schema", lambda c: c.update(schema="v2")),
    ]
    for label, mutate in mutations:
        cert = copy.deepcopy(demo)
        mutate(cert)
        case(json.dumps(cert).encode(), None, label)
    for val in ["1/0", "01", "1/-2", "1.0", "1e2", " 1", "--1", "1/01",
                "NaN", "1" * 1025, 1, 0.5, True]:
        cert = copy.deepcopy(demo)
        cert["xmax"] = val
        case(json.dumps(cert).encode(), None, f"bad rational {str(val)[:12]}")
    for data, label in [
        ((raw[:-1] + ', "xmax":"1"}').encode(), "duplicate key"),
        ((raw[:-1] + ', "x\\u006dax":"1"}').encode(), "escaped duplicate key"),
        ((raw + "[]").encode(), "trailing data"),
        (raw.replace('"xmax": "1"', '"xmax": NaN').encode(), "NaN token"),
        (b"\xff", "invalid UTF8"), (b" " * 65537, "oversized"),
        (b"[]", "root array"), (b"null", "root null"),
        (b'{"schema":"x",}', "trailing comma"),
        (b'[' * 100 + b']' * 100, "nesting limit"),
    ]:
        case(data, None, label)
    print(f"Native entry point: {count} cases passed.", flush=True)


if __name__ == "__main__":
    main()
