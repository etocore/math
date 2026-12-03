"""Boundary, forgery, and exact-arithmetic tests. Run without site packages."""
from fractions import Fraction as Q
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from spectral_witness.checker import CertificateError, MAX_BYTES, SCHEMA
from spectral_witness.checker import loads_certificate, rational, read_certificate, verify_certificate
from spectral_witness.exact import compress, hankels, mul, pencil_polynomial
from spectral_witness.exact import root_intervals, spd2, sqrt_bounds, transpose


def fixture(name="two_state_demo.json"):
    return read_certificate(ROOT / "certificates" / name)


def make_exact(x1, x2, p=None):
    """Test-only proposal: known diagonal spectral model, zero input error."""
    c = [[[x1**r, Q(0)], [Q(0), x2**r]] for r in range(4)]
    p = p or [[Q(1), Q(0)], [Q(0), Q(1)], [Q(0), Q(0)], [Q(0), Q(0)]]
    h0, h1 = hankels(c)
    b, a = compress(h0, p), compress(h1, p)
    poly = pencil_polynomial(a, b)
    sb = sqrt_bounds(poly[1]**2 - 4 * poly[0] * poly[2])
    roots = root_intervals(*poly, *sb)
    return {"schema": SCHEMA, "assumed_state_count": 2, "xmax": "1",
            "observed_coefficients": [[[str(v) for v in row] for row in v] for v in c],
            "coefficient_error_budgets": ["0"] * 4,
            "compression_basis": [[str(v) for v in row] for row in p],
            "metric_lower_bound": "1/2", "discriminant_sqrt_interval": list(map(str, sb)),
            "spectrum_intervals": [[str(v) for v in row] for row in roots]}


class CheckerTests(unittest.TestCase):
    def reject(self, change):
        cert = fixture()
        change(cert)
        with self.assertRaises(CertificateError):
            verify_certificate(cert)

    def test_demo(self):
        r = verify_certificate(fixture())
        self.assertEqual(r["status"], "accepted")
        self.assertEqual(r["radius"], "1/1250")
        self.assertTrue(r["disjoint"])
        self.assertEqual(r["intervals"], [["623/2500", "627/2500"], ["1873/2500", "1877/2500"]])

    def test_legacy_example(self):
        r = verify_certificate(fixture("legacy_two_channel.json"))
        self.assertTrue(r["disjoint"])
        for x, (lo, hi) in zip([Q(499, 1000), Q(501, 1000)], r["intervals"]):
            self.assertLessEqual(Q(lo), x)
            self.assertLessEqual(x, Q(hi))

    def test_json_roundtrip(self):
        self.assertEqual(verify_certificate(fixture()),
                         verify_certificate(loads_certificate(json.dumps(fixture()))))

    def test_zero_noise(self):
        r = verify_certificate(make_exact(Q(1, 4), Q(3, 4)))
        self.assertEqual(r["radius"], "0")

    def test_repeated_roots(self):
        r = verify_certificate(make_exact(Q(1, 2), Q(1, 2)))
        self.assertFalse(r["disjoint"])
        self.assertEqual(r["intervals"], [["1/2", "1/2"], ["1/2", "1/2"]])

    def test_rational_congruences(self):
        rng = random.Random(8128)
        for _ in range(100):
            x1, x2 = sorted([Q(rng.randrange(1, 100), 100) for _ in range(2)])
            k = Q(rng.randrange(-5, 6), 3)
            p = [[Q(1), k], [Q(0), Q(1)], [Q(0), Q(0)], [Q(0), Q(0)]]
            r = verify_certificate(make_exact(x1, x2, p))
            for x, (lo, hi) in zip([x1, x2], r["intervals"]):
                self.assertLessEqual(Q(lo), x)
                self.assertLessEqual(x, Q(hi))

    def test_single_channel(self):
        x1, x2 = Q(1, 4), Q(3, 4)
        c = [[[x1**r + x2**r]] for r in range(4)]
        p = [[Q(1), Q(0)], [Q(0), Q(1)]]
        h0, h1 = hankels(c)
        poly = pencil_polynomial(h1, h0)
        sb = sqrt_bounds(poly[1]**2 - 4 * poly[0] * poly[2])
        roots = root_intervals(*poly, *sb)
        cert = make_exact(x1, x2)
        cert.update(observed_coefficients=[[[str(v[0][0])]] for v in c],
                    compression_basis=[[str(v) for v in row] for row in p],
                    metric_lower_bound="1/100",
                    discriminant_sqrt_interval=list(map(str, sb)),
                    spectrum_intervals=[[str(v) for v in row] for row in roots])
        self.assertTrue(verify_certificate(cert)["disjoint"])

    def test_wrong_schema(self):
        self.reject(lambda c: c.update(schema="v0"))

    def test_unknown_field(self):
        self.reject(lambda c: c.update(trust_me=True))

    def test_missing_field(self):
        self.reject(lambda c: c.pop("xmax"))

    def test_state_count(self):
        for value in [1, 3, True, "2", 2.0]:
            with self.subTest(value=value):
                self.reject(lambda c: c.update(assumed_state_count=value))

    def test_negative_budget(self):
        self.reject(lambda c: c.update(coefficient_error_budgets=["-1", "0", "0", "0"]))

    def test_budget_count(self):
        self.reject(lambda c: c.update(coefficient_error_budgets=["0"] * 3))

    def test_support(self):
        for value in ["0", "-1"]:
            self.reject(lambda c: c.update(xmax=value))

    def test_insufficient_floor(self):
        self.reject(lambda c: c.update(metric_lower_bound="1/5000"))

    def test_forged_floor(self):
        self.reject(lambda c: c.update(metric_lower_bound="2"))

    def test_singular_basis(self):
        self.reject(lambda c: c.update(compression_basis=[["1", "1"]] * 4))

    def test_wrong_basis_size(self):
        self.reject(lambda c: c.update(compression_basis=[["1", "0"]]))

    def test_ragged_coefficients(self):
        self.reject(lambda c: c["observed_coefficients"][0][0].append("0"))

    def test_asymmetric_coefficients(self):
        self.reject(lambda c: c["observed_coefficients"][0][0].__setitem__(1, "1"))

    def test_bad_sqrt_witness(self):
        for sb in [["0", "0"], ["-1", "1"], ["1", "0"], ["1", "2"], ["1"]]:
            self.reject(lambda c: c.update(discriminant_sqrt_interval=sb))

    def test_forged_interval(self):
        self.reject(lambda c: c["spectrum_intervals"][0].__setitem__(0, "0"))

    def test_rational_rejections(self):
        for value in [True, 1, 0.5, "1.0", "1e2", "1/0", "1/-2", " 1", "01", "NaN", "1" * 1025]:
            with self.subTest(value=str(value)[:20]), self.assertRaises(CertificateError):
                rational(value)

    def test_json_duplicate(self):
        with self.assertRaises(CertificateError):
            loads_certificate('{"schema":"a","schema":"b"}')

    def test_json_floating_constants(self):
        for literal in ["0.1", "NaN", "Infinity", "-Infinity"]:
            with self.assertRaises(CertificateError):
                loads_certificate('{"x":' + literal + '}')

    def test_json_not_object_or_invalid(self):
        for value in ["[]", "null", "{", "1"]:
            with self.assertRaises(CertificateError):
                loads_certificate(value)

    def test_size_limit(self):
        with self.assertRaises(CertificateError):
            loads_certificate(" " * (MAX_BYTES + 1))

    def test_cli_no_site_packages(self):
        p = subprocess.run([sys.executable, "-S", str(ROOT / "scripts/verify_certificate.py"),
                            str(ROOT / "certificates/two_state_demo.json")], capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(json.loads(p.stdout)["status"], "accepted")

    def test_cli_rejection(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "invalid.json"
            path.write_text('{"schema":"wrong"}')
            p = subprocess.run([sys.executable, "-S", str(ROOT / "scripts/verify_certificate.py"),
                                str(path)], capture_output=True, text=True)
            self.assertEqual(p.returncode, 2)
            self.assertEqual(json.loads(p.stderr)["status"], "rejected")

    def test_sqrt_exact_inequalities(self):
        for n in range(100):
            v = Q(n, 7)
            lo, hi = sqrt_bounds(v, 50)
            self.assertLessEqual(lo * lo, v)
            self.assertLessEqual(v, hi * hi)

    def test_invalid_root_polynomials(self):
        for args in [(0, 0, 0, 0, 0), (-1, 0, 0, 0, 0), (1, 0, 1, 0, 1)]:
            with self.assertRaises(ValueError):
                root_intervals(*map(Q, args))

    def test_proof_claim_is_not_overstated(self):
        r = verify_certificate(fixture())
        self.assertIn("not yet formalized", r["formal_status"])
        self.assertEqual(len(r["conditional_on"]), 3)


if __name__ == "__main__":
    unittest.main()
