import NativeReplayChars

/-! Re-evaluate the original parser on the characters whose encoding was just
checked against the original fixtures. No parser result is assumed. The proved
adapter prevents concrete UTF-8 decoding from being normalized before the
character correspondence can be applied. -/

namespace SpectralWitness.Native.Replay

set_option maxRecDepth 100000
set_option maxHeartbeats 8000000
set_option cbv.maxSteps 4000000

theorem demo_parsed : Input.parseText demoText = .ok demoCertificate := by
  have hp : parseChars demoChars = .ok demoCertificate := by
    first
    | (set_option maxHeartbeats 200000 in rfl)
    | decide_cbv
  exact (parseText_eq_parseChars demoText demoChars (by decide +kernel) demo_chars).trans hp
#print axioms SpectralWitness.Native.Replay.demo_parsed

theorem sheared_parsed : Input.parseText shearedText = .ok shearedCertificate := by
  have hp : parseChars shearedChars = .ok shearedCertificate := by
    first
    | (set_option maxHeartbeats 200000 in rfl)
    | decide_cbv
  exact (parseText_eq_parseChars shearedText shearedChars
    (by decide +kernel) sheared_chars).trans hp
#print axioms SpectralWitness.Native.Replay.sheared_parsed

end SpectralWitness.Native.Replay
