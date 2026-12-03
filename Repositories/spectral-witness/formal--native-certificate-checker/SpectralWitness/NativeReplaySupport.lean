import SpectralWitness.NativeParser

/-! General replay reductions, compiled before any expensive fixture evaluation.
These theorems change no executable parser or acceptance predicate. -/

namespace SpectralWitness.Native.Replay

/-- UTF-8 encoding and validated decoding preserve every Lean string. -/
theorem utf8_roundtrip (s : String) :
    String.fromUTF8? s.toUTF8 = some s := by
  unfold String.fromUTF8? String.toUTF8
  rw [dif_pos s.isValidUTF8]
  apply congrArg some
  apply String.toByteArray_inj.mp
  rfl

/-- The byte and text paths agree, including oversized-input rejection.
A restricted simp set preserves the exact guard instead of rewriting its
UTF-8 size while leaving the case hypothesis in the old syntactic form. -/
theorem parseBytes_toUTF8 (s : String) :
    Input.parseBytes s.toUTF8 = Input.parseText s := by
  by_cases h : s.toUTF8.size > 65536
  · simp only [Input.parseBytes, Input.parseText, h, ↓reduceIte]
    rfl
  · simp only [Input.parseBytes, utf8_roundtrip, h, ↓reduceIte]
    rfl

def accepted (s : String) : Bool :=
  match Input.acceptedBytes s.toUTF8 with
  | .ok _ => true
  | .error _ => false

/-- Replace byte-path evaluation by the provably equal text path. -/
theorem accepted_eq_parseText (s : String) :
    accepted s = match Input.parseText s with
      | .ok c => c.check
      | .error _ => false := by
  unfold accepted Input.acceptedBytes
  rw [parseBytes_toUTF8]
  cases Input.parseText s with
  | error message => rfl
  | ok c =>
    cases hc : c.check <;> simp [hc]

/-- Replay-only character adapter. The executable continues to use parseBytes,
including its original byte limit and UTF-8 validation. -/
def parseChars (chars : List Char) : Except String CertificateV1 := do
  let (v, rest) ← Input.value 64 chars
  if !(Input.ws rest).isEmpty then throw "trailing input"
  Input.decode v

/-- Expose the character input symbolically before any concrete evaluation.
The size bound and the equality to the actual string characters are required,
not assumed by a second executable parser. -/
theorem parseText_eq_parseChars (s : String) (chars : List Char)
    (hsmall : s.toUTF8.size ≤ 65536) (hchars : s.toList = chars) :
    Input.parseText s = parseChars chars := by
  have h : ¬ s.toUTF8.size > 65536 := not_lt.mpr hsmall
  simp only [Input.parseText, h, ↓reduceIte, hchars]
  rfl

end SpectralWitness.Native.Replay
