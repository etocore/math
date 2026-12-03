#!/usr/bin/env python3
"""Fail closed on native proof dependencies, including every new endpoint."""
from pathlib import Path
import re
import sys

ALLOWED = frozenset({"propext", "Classical.choice", "Quot.sound"})
CORE = frozenset({
    "SpectralWitness.Native.det_toReal",
    "SpectralWitness.Native.subScaled_toReal",
    "SpectralWitness.Native.gram_toReal",
    "SpectralWitness.Native.compressHankel_toReal",
    "SpectralWitness.Native.CertificateV1.check_sound",
    "SpectralWitness.Native.Input.acceptedBytes_sound",
    "SpectralWitness.Native.Replay.utf8_roundtrip",
    "SpectralWitness.Native.Replay.parseBytes_toUTF8",
    "SpectralWitness.Native.Replay.accepted_eq_parseText",
    "SpectralWitness.Native.Replay.parseText_eq_parseChars",
    "SpectralWitness.Native.Replay.demo_checked",
    "SpectralWitness.Native.Replay.sheared_checked",
})
REPLAY = frozenset({
    "SpectralWitness.Native.Replay.demo_chars_encode",
    "SpectralWitness.Native.Replay.sheared_chars_encode",
    "SpectralWitness.Native.Replay.demo_chars",
    "SpectralWitness.Native.Replay.sheared_chars",
    "SpectralWitness.Native.Replay.demo_parsed",
    "SpectralWitness.Native.Replay.sheared_parsed",
    "SpectralWitness.Native.Replay.demo_accepted",
    "SpectralWitness.Native.Replay.sheared_accepted",
    "SpectralWitness.Native.Replay.zero_denominator_rejected",
    "SpectralWitness.Native.Replay.decimal_rational_rejected",
})


def audit(text: str, expected: frozenset[str]) -> None:
    found = set()
    pattern = r"'([^']+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)"
    for name, axioms in re.findall(pattern, text, re.DOTALL):
        if name not in expected or name in found:
            raise ValueError(f"unexpected or duplicate theorem: {name}")
        deps = {s.strip() for s in axioms.split(",") if s.strip()}
        if deps - ALLOWED:
            raise ValueError(f"forbidden dependencies: {name}: {sorted(deps - ALLOWED)}")
        found.add(name)
    if found != expected:
        raise ValueError(f"missing native audit output: {sorted(expected - found)}")


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3) or (len(sys.argv) == 3 and sys.argv[2] != "--core"):
        raise SystemExit("usage: audit_native_replay.py report.txt [--core]")
    expected = CORE if len(sys.argv) == 3 else REPLAY
    audit(Path(sys.argv[1]).read_text(encoding="utf-8"), expected)
    print(f"All {len(expected)} native theorem dependencies passed.")
