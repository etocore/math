"""Fail closed on every theorem named in Audit.lean, not a legacy subset.

This checks Lean's printed dependency report; it is not a separate proof kernel.
The CI pipeline must also propagate Lean's own exit status.
"""
from pathlib import Path
import re
import sys

ALLOWED = frozenset({"propext", "Classical.choice", "Quot.sound"})
REQUIRED = frozenset({
    "SpectralWitness.QuadraticWitness.check_sound",
    "SpectralWitness.Symmetric2.sylvester_sound",
    "SpectralWitness.pencil_polynomial_identity",
    "SpectralWitness.demo_roots",
    "SpectralWitness.TwoStateFeatures.det_ne_zero_of_verified_metric",
    "SpectralWitness.TwoStateFeatures.two_channel_raw_certificate_sound",
    "SpectralWitness.TwoStateFeatures.two_state_moment_certificate_sound",
    "SpectralWitness.RawCertificateExamples.sheared_demo_encloses_compatible_states",
})
MANIFEST = Path(__file__).resolve().parents[1] / "Audit.lean"


def expected_theorems(source: str) -> frozenset[str]:
    """Read the deliberately simple manifest format; reject duplicates/drift."""
    names = set()
    for line in source.splitlines():
        line = line.strip()
        if not line.startswith("#print"):
            continue
        match = re.fullmatch(r"#print\s+axioms\s+([A-Za-z_][A-Za-z0-9_.]*)", line)
        if match is None:
            raise ValueError(f"unsupported audit directive: {line}")
        name = match.group(1)
        if name in names:
            raise ValueError(f"duplicate theorem in audit manifest: {name}")
        names.add(name)
    if REQUIRED - names:
        raise ValueError(f"missing required audit declarations: {sorted(REQUIRED - names)}")
    return frozenset(names)


EXPECTED = expected_theorems(MANIFEST.read_text(encoding="utf-8"))


def audit(text: str) -> None:
    found = set()
    pattern = r"'([^']+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)"
    for match in re.finditer(pattern, text, re.DOTALL):
        name, axioms = match.groups()
        if name not in EXPECTED:
            raise ValueError(f"unexpected theorem in audit output: {name}")
        if name in found:
            raise ValueError(f"duplicate audit output: {name}")
        names = {part.strip() for part in (axioms or "").split(",") if part.strip()}
        if names - ALLOWED:
            raise ValueError(f"unexpected axioms for {name}: {sorted(names - ALLOWED)}")
        found.add(name)
    if found != EXPECTED:
        raise ValueError(f"missing audit output: {sorted(EXPECTED - found)}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python -S scripts/check_axioms.py axiom-report.txt")
    try:
        audit(Path(sys.argv[1]).read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise SystemExit(str(exc)) from exc
    print(f"All {len(EXPECTED)} named formal theorems use only the declared standard axioms.")
