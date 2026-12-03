import NativeReplayParse

/-! Final concrete replay stage. Both prerequisite modules must be compiled
fresh from the original fixture files before running this file. CI audits the
combined ten-theorem report from encoding, parsing, acceptance, and rejection.
No evaluation shortcut is trusted as a proof. -/

namespace SpectralWitness.Native.Replay

set_option maxRecDepth 100000
set_option maxHeartbeats 8000000

theorem demo_accepted : accepted demoText = true := by
  simpa only [accepted_eq_parseText, demo_parsed] using demo_checked
#print axioms SpectralWitness.Native.Replay.demo_accepted

theorem sheared_accepted : accepted shearedText = true := by
  simpa only [accepted_eq_parseText, sheared_parsed] using sheared_checked
#print axioms SpectralWitness.Native.Replay.sheared_accepted

theorem zero_denominator_rejected :
    Input.rationalString "1/0" = .error "zero denominator" := by decide +kernel
#print axioms SpectralWitness.Native.Replay.zero_denominator_rejected

theorem decimal_rational_rejected :
    Input.rationalString "1.0" = .error "invalid rational literal" := by decide +kernel
#print axioms SpectralWitness.Native.Replay.decimal_rational_rejected

end SpectralWitness.Native.Replay
