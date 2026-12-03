import SpectralWitness.NativeReplayData

/-! First concrete replay stage. Compile this file directly on every run so
fixture changes cannot be hidden by a cached .olean. Character proposals are
untrusted; encoding equality against the independently embedded source text
must be proved. No parser result or arithmetic acceptance is assumed here. -/

namespace SpectralWitness.Native.Replay

set_option maxRecDepth 100000
set_option maxHeartbeats 8000000

/- Untrusted elaboration only proposes a character list. Every use below is
checked by an encoding equality against the independently embedded file text. -/
open Lean Elab Term in
elab "propose_file_chars% " path:str : term => do
  let source := System.FilePath.mk (← readThe Lean.Core.Context).fileName
  let some parent := source.parent
    | throwError "expected an absolute source path for fixture replay"
  let text ← IO.FS.readFile (parent / path.getString)
  return Lean.toExpr text.toList

def demoText : String := include_str "certificates/two_state_demo.json"
def shearedText : String := include_str "certificates/two_state_sheared.json"
def demoChars : List Char := propose_file_chars% "certificates/two_state_demo.json"
def shearedChars : List Char := propose_file_chars% "certificates/two_state_sheared.json"

/-- Check the proposed characters by their actual UTF-8 encoding. -/
theorem demo_chars_encode : String.ofList demoChars = demoText := by
  apply String.toByteArray_inj.mp
  rfl
#print axioms SpectralWitness.Native.Replay.demo_chars_encode

theorem sheared_chars_encode : String.ofList shearedChars = shearedText := by
  apply String.toByteArray_inj.mp
  rfl
#print axioms SpectralWitness.Native.Replay.sheared_chars_encode

theorem demo_chars : demoText.toList = demoChars := by
  rw [← demo_chars_encode, String.toList_ofList]
#print axioms SpectralWitness.Native.Replay.demo_chars

theorem sheared_chars : shearedText.toList = shearedChars := by
  rw [← sheared_chars_encode, String.toList_ofList]
#print axioms SpectralWitness.Native.Replay.sheared_chars

end SpectralWitness.Native.Replay
