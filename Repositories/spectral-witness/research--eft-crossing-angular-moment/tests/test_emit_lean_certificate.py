from pathlib import Path
import hashlib
import json
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from emit_lean_certificate import emit
sys.path.insert(0, str(ROOT / "src"))
from spectral_witness.checker import CertificateError, read_certificate


class LeanEmitterTests(unittest.TestCase):
    def source(self, name="two_state_demo.json"):
        path = ROOT / "certificates" / name
        return path.read_bytes(), read_certificate(path)

    def committed_certificates(self):
        return sorted((ROOT / "certificates").glob("*.json"))

    def test_every_committed_certificate_emits(self):
        paths = self.committed_certificates()
        self.assertTrue(paths)
        for path in paths:
            with self.subTest(path=path.name):
                raw = path.read_bytes()
                cert = read_certificate(path)
                text = emit(cert, raw, "FixtureArtifact")
                self.assertIn("certificate_encloses_every_compatible_model", text)
                self.assertIn(hashlib.sha256(raw).hexdigest(), text)

    def test_emits_source_digest_and_endpoint(self):
        raw, cert = self.source()
        text = emit(cert, raw, "DemoArtifact")
        digest = hashlib.sha256(raw).hexdigest()
        self.assertIn(digest, text)
        self.assertIn("namespace DemoArtifact", text)
        self.assertIn("certificate_encloses_every_compatible_model", text)
        self.assertIn("623 / 2500", text)
        self.assertIn("1877 / 2500", text)
        self.assertIn("#print axioms DemoArtifact.certificate_encloses_every_compatible_model", text)

    def test_generation_is_deterministic(self):
        raw, cert = self.source()
        self.assertEqual(emit(cert, raw, "X"), emit(cert, raw, "X"))

    def test_source_digest_binds_exact_bytes(self):
        raw, cert = self.source()
        first = emit(cert, raw, "X")
        second = emit(cert, raw + b"\n", "X")
        self.assertNotEqual(first, second)
        self.assertIn(hashlib.sha256(raw).hexdigest(), first)
        self.assertIn(hashlib.sha256(raw + b"\n").hexdigest(), second)

    def test_rejected_certificate_does_not_emit(self):
        raw, cert = self.source()
        cert["spectrum_intervals"][0][0] = "0"
        with self.assertRaises(CertificateError):
            emit(cert, raw, "Bad")

    def test_forged_floor_does_not_emit(self):
        raw, cert = self.source()
        cert["metric_lower_bound"] = "1000000"
        with self.assertRaises(CertificateError):
            emit(cert, raw, "BadFloor")

    def test_bad_discriminant_witness_does_not_emit(self):
        raw, cert = self.source()
        cert["discriminant_sqrt_interval"] = ["0", "0"]
        with self.assertRaises(CertificateError):
            emit(cert, raw, "BadDisc")

    def test_one_channel_not_yet_formal_artifact(self):
        _, cert = self.source()
        # Keep the schema structurally meaningful enough to reach the emitter's
        # explicit formal-boundary check rather than pretending one channel is proved.
        cert["observed_coefficients"] = [[[row[0]] for row in [m[0]]] for m in cert["observed_coefficients"]]
        cert["compression_basis"] = [["1", "0"], ["0", "1"]]
        with self.assertRaises((CertificateError, ValueError)):
            emit(cert, json.dumps(cert).encode(), "OneChannel")


if __name__ == "__main__":
    unittest.main()
