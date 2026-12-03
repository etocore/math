from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from check_axioms import ALLOWED, EXPECTED, MANIFEST, REQUIRED, audit, expected_theorems


class AxiomAuditTests(unittest.TestCase):
    def report(self, axioms):
        return "\n".join(f"'{name}' depends on axioms: [{axioms}]" for name in sorted(EXPECTED))

    def test_standard_axioms(self):
        audit(self.report(", ".join(sorted(ALLOWED))))

    def test_no_axioms(self):
        audit("\n".join(f"'{name}' does not depend on any axioms" for name in EXPECTED))

    def test_missing_output(self):
        with self.assertRaises(ValueError):
            audit("")

    def test_forged_axiom(self):
        for axiom in ["sorryAx", "Lean.ofReduceBool", "Lean.ofReduceNat", "MyAssumedTheorem"]:
            with self.subTest(axiom=axiom), self.assertRaises(ValueError):
                audit(self.report(axiom))

    def test_multiline(self):
        audit(self.report("propext,\nClassical.choice,\nQuot.sound"))

    def test_new_top_level_theorem_is_not_silently_ignored(self):
        name = "SpectralWitness.TwoStateFeatures.two_state_moment_certificate_sound"
        report = self.report("propext")
        report = report.replace(f"'{name}' depends on axioms: [propext]",
                                f"'{name}' depends on axioms: [sorryAx]")
        with self.assertRaisesRegex(ValueError, "unexpected axioms"):
            audit(report)

    def test_missing_new_theorem_fails(self):
        name = "SpectralWitness.TwoStateFeatures.two_state_moment_certificate_sound"
        report = self.report("propext").replace(f"'{name}' depends on axioms: [propext]", "")
        with self.assertRaisesRegex(ValueError, "missing audit output"):
            audit(report)

    def test_all_manifest_theorems_are_checked(self):
        self.assertEqual(EXPECTED, expected_theorems(MANIFEST.read_text(encoding="utf-8")))
        self.assertTrue(REQUIRED <= EXPECTED)
        self.assertGreater(len(EXPECTED), len(REQUIRED))

    def test_duplicate_output_rejected(self):
        report = self.report("propext")
        with self.assertRaisesRegex(ValueError, "duplicate audit output"):
            audit(report + "\n" + report.splitlines()[0])

    def test_unexpected_output_rejected(self):
        with self.assertRaisesRegex(ValueError, "unexpected theorem"):
            audit(self.report("propext") + "\n'Unlisted.theorem' depends on axioms: [propext]")

    def test_manifest_duplicate_rejected(self):
        source = MANIFEST.read_text(encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "duplicate theorem"):
            expected_theorems(source + "\n#print axioms " + sorted(EXPECTED)[0])

    def test_required_theorem_cannot_be_dropped_from_manifest(self):
        name = "SpectralWitness.TwoStateFeatures.two_state_moment_certificate_sound"
        source = MANIFEST.read_text(encoding="utf-8").replace("#print axioms " + name, "")
        with self.assertRaisesRegex(ValueError, "missing required"):
            expected_theorems(source)

    def test_malformed_directive_rejected(self):
        source = MANIFEST.read_text(encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "unsupported audit directive"):
            expected_theorems(source + "\n#print axioms")


if __name__ == "__main__":
    unittest.main()
