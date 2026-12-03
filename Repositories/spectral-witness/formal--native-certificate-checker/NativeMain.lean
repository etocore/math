import SpectralWitness.NativeParser
import Lean.Data.Json

open SpectralWitness.Native

def ratString (q : ℚ) : String :=
  if q.den = 1 then toString q.num else s!"{q.num}/{q.den}"

def resultJSON (c : CertificateV1) : Lean.Json :=
  Lean.Json.mkObj [
    ("status", .str "accepted"),
    ("arithmetic", .str "lean_exact_rational"),
    ("radius", .str (ratString c.radius)),
    ("intervals", .arr #[
      .arr #[.str (ratString c.leftLo), .str (ratString c.leftHi)],
      .arr #[.str (ratString c.rightLo), .str (ratString c.rightHi)]]),
    ("disjoint", .bool (decide (c.leftHi < c.rightLo))),
    ("conditional_on", .arr #[
      .str "exact two-state positive-residue matrix-moment representation",
      .str "ordered spectrum in the declared support",
      .str "valid deterministic coefficient error budgets"]),
    ("formal_status", .str "proved typed-checker soundness; compiled execution is not per-input kernel replay")]

def reject (message : String) : IO UInt32 := do
  let err ← IO.getStderr
  err.putStrLn (Lean.Json.mkObj [("status", .str "rejected"), ("error", .str message)]).compress
  return 2

/-- Bounded file reads; no Python parser or generated Lean source is involved. -/
def main (args : List String) : IO UInt32 := do
  match args with
  | [path] =>
    try
      let handle ← IO.FS.Handle.mk path .read
      let bytes ← handle.read 65537
      let extra ← handle.read 1
      if extra.size != 0 then return ← reject "certificate exceeds read limit"
      match Input.acceptedBytes bytes with
      | .error message => reject message
      | .ok c =>
        let out ← IO.getStdout
        out.putStrLn (resultJSON c).compress
        return 0
    catch _ => reject "unable to read certificate"
  | _ => reject "usage: spectralWitnessCheck certificate.json"
