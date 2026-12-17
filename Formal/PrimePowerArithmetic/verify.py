"""Verify the independent Lean proofs and run the offline finite checks."""
from pathlib import Path
import os
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
MODULES = ("Arithmetic", "Abc", "Compression", "Even", "QuadraticRoth",
           "PartitionRoth", "Mordell", "PartitionMordell", "Toric",
           "ArtinReduction", "Skolem", "AffineSkolem",
           "ParityMax", "MixedRank", "CommonShear", "PrimeRows", "Collapsed",
           "SquareWalk", "SquareBit", "SquareOrder", "FourSquares", "SquareRing",
           "SquareDecode", "SquareHidden", "Unmarked",
           "MidpointImage", "MidpointDigits", "TransferSymmetry", "WittKernel", "TrajectoryRing", "Orientation", "DistanceFrame", "PrimeGeometry", "Resonance", "Harmonics", "Scaling", "LocalChain", "Echo", "Reference", "Environment", "Calibration", "Tracking", "PacedClock", "Composite")
CHECKS = ("experiments/check_unit_path.py", "check_mixed.py", "check_frame.py", "check_entropy.py", "traces/check.py", "check_rigidity.py", "sources/check.py", "experiments/check_geometry.py",
          "check_compression.py", "check_even.py", "check_toric.py", "check_residue_code.py",
          "check_midpoint_tensor.py", "check_midpoint_frame.py", "check_transfer_symmetry.py",
          "check_witt_paths.py", "check_weighted_incidence.py", "check_trajectory_ring.py",
          "check_orientation.py", "check_distance_frame.py", "check_prime_geometry.py", "check_resonance.py", "check_harmonics.py", "check_scaling.py", "check_chain.py", "check_echo.py", "check_reference.py", "check_environment.py", "check_calibration.py", "check_tracking.py", "check_paced.py", "check_composite.py")
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
REPORT = re.compile(r"'([^']+)' (?:does not depend on any axioms|depends on axioms:\s*\[([^\]]*)\])")


def verify(module, directory, env):
    source = ROOT / (module + ".lean")
    data = source.read_text(encoding="utf-8")
    forbidden = re.search(r"\b(?:sorry|sorryAx|admit|axiom|native_decide)\b", data)
    if forbidden:
        raise ValueError(f"{source.name} contains {forbidden.group()}")
    expected = re.findall(r"^#print axioms (\S+)", data, re.M)
    run = subprocess.run(["lean", "-DwarningAsError=true", "-o",
                          str(directory / (module + ".olean")), source.name],
                         cwd=ROOT, env=env, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True)
    if run.returncode:
        print(run.stdout, flush=True)
        run.check_returncode()
    reports = REPORT.findall(run.stdout)
    if not expected or len(reports) != len(expected):
        raise ValueError("Missing axiom report in " + module + "\n" + run.stdout)
    for requested, (name, raw) in zip(expected, reports):
        if name != requested and not name.endswith("." + requested):
            raise ValueError(f"{requested} unexpectedly resolved to {name}")
        unknown = {a.strip() for a in raw.split(",") if a.strip()} - ALLOWED
        if unknown:
            raise ValueError(f"{name} uses {unknown}")
    print(f"{module} passed with {len(reports)} axiom reports", flush=True)
    return len(reports)


def main():
    if not __debug__ or sys.version_info < (3, 10):
        raise RuntimeError("Use Python 3.10+ with assertions enabled")
    actual = {f.stem for f in ROOT.glob("*.lean")}
    if actual != set(MODULES):
        raise ValueError(f"Unexpected or missing modules: {actual ^ set(MODULES)}")
    version = subprocess.check_output(["lean", "--version"], cwd=ROOT, text=True)
    required = (ROOT / "lean-toolchain").read_text().strip().split(":v")[-1]
    if f"version {required}," not in version:
        raise RuntimeError(f"Expected {required}, found {version}")
    print(version.strip(), flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        env = dict(os.environ, LEAN_PATH=tmp)
        count = sum(verify(m, Path(tmp), env) for m in MODULES)
    for path in CHECKS:
        subprocess.run([sys.executable, "-B", path], cwd=ROOT, check=True)
    print(f"PASS. {len(MODULES)} Lean modules, {count} named axiom checks, {len(CHECKS)} offline checks.")


if __name__ == "__main__":
    main()
