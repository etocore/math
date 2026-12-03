#!/usr/bin/env python3
"""Emit a self-contained Lean proof artifact from an accepted two-channel certificate.

The Python emitter is untrusted proposal machinery. The generated theorem must
compile in Lean and re-checks every arithmetic predicate used by the formal raw
soundness theorem. This narrows the serialization boundary without claiming
Python/Lean parser equivalence.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
import hashlib
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from spectral_witness.checker import CertificateError, FIELDS, SCHEMA, array, matrix, rational, read_certificate, verify_certificate
from spectral_witness.exact import compress, hankels, pencil_polynomial


def lean_rat(q: Q, typ: str = "ℝ") -> str:
    n, d = q.numerator, q.denominator
    if d == 1:
        return f"({n} : {typ})"
    return f"({n} / {d} : {typ})"


def _sym2(name: str, m: list[list[Q]]) -> str:
    return f"noncomputable def {name} : Symmetric2 := ⟨{lean_rat(m[0][0])}, {lean_rat(m[0][1])}, {lean_rat(m[1][1])}⟩"


def _lift(name: str, col: list[Q]) -> str:
    return (
        f"noncomputable def {name} : LiftedVec := "
        f"⟨⟨{lean_rat(col[0])}, {lean_rat(col[1])}⟩, "
        f"⟨{lean_rat(col[2])}, {lean_rat(col[3])}⟩⟩"
    )


def _parse(cert: dict):
    if not isinstance(cert, dict) or set(cert) != FIELDS or cert.get("schema") != SCHEMA:
        raise CertificateError("unsupported or malformed certificate")
    if cert.get("assumed_state_count") != 2 or type(cert.get("assumed_state_count")) is not int:
        raise CertificateError("expected exactly two states")
    raw = array(cert["observed_coefficients"], 4, "observed_coefficients")
    if not isinstance(raw[0], list) or len(raw[0]) != 2:
        raise CertificateError("Lean proof artifacts currently support exactly two observed channels")
    obs = [matrix(v, 2, 2, "coefficient") for v in raw]
    eps = [rational(v) for v in array(cert["coefficient_error_budgets"], 4, "budgets")]
    pmat = matrix(cert["compression_basis"], 4, 2, "compression_basis")
    xmax = rational(cert["xmax"])
    beta = rational(cert["metric_lower_bound"])
    lo, hi = [rational(v) for v in array(cert["discriminant_sqrt_interval"], 2, "sqrt")]
    claimed = matrix(cert["spectrum_intervals"], 2, 2, "spectrum_intervals")
    h0, h1 = hankels(obs)
    b, a = compress(h0, pmat), compress(h1, pmat)
    pa, pb, pc = pencil_polynomial(a, b)
    return obs, eps, pmat, xmax, beta, lo, hi, claimed, (pa, pb, pc)


def emit(cert: dict, source_bytes: bytes, namespace: str) -> str:
    # Proposal-side acceptance is useful for ergonomics, but Lean independently
    # checks the emitted arithmetic. A buggy/malicious emitter cannot make a false
    # theorem compile merely because verify_certificate returned successfully.
    verify_certificate(cert)
    obs, eps, pmat, xmax, beta, lo, hi, claimed, poly = _parse(cert)
    cols = [[pmat[r][c] for r in range(4)] for c in range(2)]
    digest = hashlib.sha256(source_bytes).hexdigest()

    defs = [
        "import SpectralWitness",
        "",
        f"namespace {namespace}",
        "open SpectralWitness",
        "",
        f"/-- SHA-256 of the source certificate bytes: {digest}. -/",
        f"def sourceSHA256 : String := \"{digest}\"",
        "",
    ]
    defs.extend(_sym2(f"obs{i}", m) for i, m in enumerate(obs))
    defs += ["", _lift("basisP", cols[0]), _lift("basisQ", cols[1]), ""]
    defs += [
        "def witness : QuadraticWitness where",
        f"  a := {lean_rat(poly[0], 'ℚ')}",
        f"  b := {lean_rat(poly[1], 'ℚ')}",
        f"  c := {lean_rat(poly[2], 'ℚ')}",
        f"  lo := {lean_rat(lo, 'ℚ')}",
        f"  hi := {lean_rat(hi, 'ℚ')}",
        "",
        "theorem witness_checked : witness.check = true := by",
        "  norm_num [QuadraticWitness.check, QuadraticWitness.Valid, witness]",
        "",
    ]

    e = [lean_rat(x) for x in eps]
    cl = [[lean_rat(x) for x in row] for row in claimed]
    theorem = f'''/--
Kernel-checked consequence of the emitted certificate constants. The hidden
model and coefficient-error bounds remain hypotheses; all certificate arithmetic
below is discharged from the embedded exact rationals.
-/
theorem certificate_encloses_every_compatible_model
    (x₁ x₂ : ℝ) (v₁ v₂ : ChannelVec) (nrm : ChannelVec → ℝ)
    (hE0 : CoeffErrorBound obs0 (twoStateC0 v₁ v₂) {e[0]} nrm)
    (hE1 : CoeffErrorBound obs1 (twoStateC1 x₁ x₂ v₁ v₂) {e[1]} nrm)
    (hE2 : CoeffErrorBound obs2 (twoStateC2 x₁ x₂ v₁ v₂) {e[2]} nrm)
    (hE3 : CoeffErrorBound obs3 (twoStateC3 x₁ x₂ v₁ v₂) {e[3]} nrm)
    (hx₁ : 0 ≤ x₁) (horder : x₁ ≤ x₂) (hx₂ : x₂ ≤ {lean_rat(xmax)}) :
    {cl[0][0]} ≤ x₁ ∧ x₁ ≤ {cl[0][1]} ∧
      {cl[1][0]} ≤ x₂ ∧ x₂ ≤ {cl[1][1]} := by
  have h := TwoStateFeatures.two_state_moment_certificate_sound
    x₁ x₂ {lean_rat(xmax)} {lean_rat(beta)} v₁ v₂ obs0 obs1 obs2 obs3
    {e[0]} {e[1]} {e[2]} {e[3]}
    nrm basisP basisQ witness hE0 hE1 hE2 hE3 hx₁ horder hx₂
    (by norm_num)
    (by norm_num)
    (by norm_num [LiftedVec.gram, LiftedVec.inner, ChannelVec.inner, basisP, basisQ])
    (by norm_num [LiftedVec.gram, LiftedVec.inner, ChannelVec.inner,
      basisP, basisQ, Symmetric2.det])
    (by norm_num [compressHankel, hankelBilin, Symmetric2.bilin,
      Symmetric2.subScaled, LiftedVec.gram, LiftedVec.inner, ChannelVec.inner,
      basisP, basisQ, obs0, obs1, obs2])
    (by norm_num [compressHankel, hankelBilin, Symmetric2.bilin,
      Symmetric2.subScaled, Symmetric2.det, LiftedVec.gram, LiftedVec.inner,
      ChannelVec.inner, basisP, basisQ, obs0, obs1, obs2])
    witness_checked
    (by norm_num [witness, pencilCoeffA, compressHankel, hankelBilin,
      Symmetric2.bilin, Symmetric2.det, basisP, basisQ, obs0, obs1, obs2])
    (by norm_num [witness, pencilCoeffB, compressHankel, hankelBilin,
      Symmetric2.bilin, basisP, basisQ, obs0, obs1, obs2, obs3])
    (by norm_num [witness, pencilCoeffC, compressHankel, hankelBilin,
      Symmetric2.bilin, Symmetric2.det, basisP, basisQ, obs1, obs2, obs3])
  norm_num [witness] at h ⊢
  exact h

#print axioms {namespace}.certificate_encloses_every_compatible_model

end {namespace}
'''
    return "\n".join(defs) + theorem


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--namespace", default="GeneratedCertificate")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", args.namespace):
        raise SystemExit("namespace must be a simple Lean identifier")
    try:
        source = args.certificate.read_bytes()
        cert = read_certificate(args.certificate)
        text = emit(cert, source, args.namespace)
    except (OSError, CertificateError, ValueError) as exc:
        raise SystemExit(str(exc)) from exc
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(text, encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
