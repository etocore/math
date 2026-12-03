from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from check_axioms import ALLOWED, EXPECTED, audit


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
