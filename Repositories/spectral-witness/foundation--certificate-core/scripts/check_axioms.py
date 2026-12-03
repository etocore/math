"""Fail closed on unexpected axioms for the explicitly named public theorems."""
from pathlib import Path
import re
import sys

EXPECTED = {
    "SpectralWitness.QuadraticWitness.check_sound",
    "SpectralWitness.Symmetric2.sylvester_sound",
    "SpectralWitness.pencil_polynomial_identity",
    "SpectralWitness.demo_roots",
}
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def audit(text: str) -> None:
    found = set()
    pattern = r"'([^']+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)"
    for match in re.finditer(pattern, text, re.DOTALL):
        name, axioms = match.groups()
        if name not in EXPECTED:
            continue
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
        audit(Path(sys.argv[1]).read_text())
    except (OSError, ValueError) as exc:
        raise SystemExit(str(exc)) from exc
    print("All named formal theorems use only the declared standard axioms.")
