from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from audit_native_replay import ALLOWED, CORE, REPLAY, audit


class NativeAuditTests(unittest.TestCase):
    def report(self, names, bad_name=None):
        return "\n".join(
            f"'{name}' depends on axioms: "
            f"[{('sorryAx' if name == bad_name else ', '.join(sorted(ALLOWED)))}]"
            for name in sorted(names))

    def test_both_complete_reports(self):
        for names in (CORE, REPLAY):
            audit(self.report(names), names)

    def test_empty_report_rejected(self):
        for names in (CORE, REPLAY):
            with self.assertRaises(ValueError):
                audit("", names)

    def test_new_endpoints_are_enforced(self):
        for name in CORE | REPLAY:
            names = CORE if name in CORE else REPLAY
            with self.subTest(theorem=name), self.assertRaises(ValueError):
                audit(self.report(names, name), names)

    def test_missing_endpoint_rejected(self):
        for name in CORE | REPLAY:
            names = CORE if name in CORE else REPLAY
            with self.subTest(theorem=name), self.assertRaises(ValueError):
                audit(self.report(names - {name}), names)

    def test_duplicate_rejected(self):
        text = self.report(CORE)
        with self.assertRaises(ValueError):
            audit(text + "\n" + text.splitlines()[0], CORE)

    def test_unlisted_rejected(self):
        with self.assertRaises(ValueError):
            audit(self.report(CORE | {"SpectralWitness.Forged"}), CORE)

    def test_multiline(self):
        audit(self.report(CORE).replace(", ", ",\n"), CORE)
