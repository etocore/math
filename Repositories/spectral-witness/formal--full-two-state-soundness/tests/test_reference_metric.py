"""Nonzero-error regressions for the reference metric S = P^T P.

These executable tests are not a proof of Python-to-Lean equivalence.
The sheared constants also have a conditional Lean raw-data replay.
"""
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from spectral_witness.checker import CertificateError, read_certificate, verify_certificate
from spectral_witness.exact import det2, mul


class ReferenceMetricTests(unittest.TestCase):
    def fixture(self, name="two_state_demo.json"):
        return read_certificate(ROOT / "certificates" / name)

    def test_sheared_fixture_matches_demo_with_nonzero_budgets(self):
        base = verify_certificate(self.fixture())
        changed = verify_certificate(self.fixture("two_state_sheared.json"))
        self.assertEqual(changed["intervals"], base["intervals"])
        self.assertEqual(changed["radius"], "1/1250")
        self.assertEqual(changed["pencil_polynomial"], ["4", "-4", "3/4"])
        self.assertTrue(changed["disjoint"])

    def test_invertible_basis_changes_preserve_nonzero_error_enclosures(self):
        transforms = [
            [[1, 1], [0, 2]], [[0, 1], [1, 0]],
            [[-2, 3], [1, 4]], [[Q(1, 1000000), 0], [0, 1000000]],
            [[1, 1], [1, Q(1000001, 1000000)]],
        ]
        original = self.fixture()
        expected = verify_certificate(original)
        p = [[Q(v) for v in row] for row in original["compression_basis"]]
        for transform in transforms:
            with self.subTest(transform=transform):
                t = [[Q(v) for v in row] for row in transform]
                determinant_scale = det2(t) ** 2
                self.assertGreater(determinant_scale, 0)
                changed = deepcopy(original)
                changed["compression_basis"] = [[str(v) for v in row] for row in mul(p, t)]
                changed["discriminant_sqrt_interval"] = [
                    str(Q(v) * determinant_scale)
                    for v in original["discriminant_sqrt_interval"]
                ]
                result = verify_certificate(changed)
                self.assertEqual(result["intervals"], expected["intervals"])
                self.assertEqual(result["radius"], expected["radius"])

    def test_sheared_forged_floor_rejected(self):
        bad = self.fixture("two_state_sheared.json")
        bad["metric_lower_bound"] = "2"
        with self.assertRaises(CertificateError):
            verify_certificate(bad)

    def test_sheared_stale_discriminant_rejected(self):
        bad = self.fixture("two_state_sheared.json")
        bad["discriminant_sqrt_interval"] = ["1/2", "1/2"]
        with self.assertRaises(CertificateError):
            verify_certificate(bad)


if __name__ == "__main__":
    unittest.main()
