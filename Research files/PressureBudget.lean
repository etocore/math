import Mathlib

/- Arithmetic certificates for the pressure-threshold relaxation.
   This is not a formalization of Wilson lattice gauge theory, nor a proof
   of the tuned pressure hypothesis. The file has not been kernel-checked
   in the ChatGPT runtime. -/

namespace PressureBudget

def upperStep (x : ℚ) : ℚ :=
  let z := 64 * x
  (z + z^2 / (2 * (1 - z/3)))^2

theorem original_budget :
    (1 : ℚ)/4097 - 1/28390 = 1429/6841990 := by norm_num

theorem relaxed_budget :
    (1 : ℚ)/2082 - 1/28390 = 6577/14776995 := by norm_num

theorem relaxed_integral_budget :
    ((1 : ℚ)/2082 - 1/28390) / 96 = 6577/1418591520 := by norm_num

theorem purity_margin :
    (1 : ℚ) - 1/2082 > (1 + (1/4161 : ℚ)^2)/(1+1/4161)^2 := by
  norm_num

theorem iteration_certificate :
    upperStep (1/4161) ≤ 240244233/1000000000000 ∧
    upperStep (240244233/1000000000000) ≤ 240077822/1000000000000 ∧
    upperStep (240077822/1000000000000) ≤ 239742786/1000000000000 ∧
    upperStep (239742786/1000000000000) ≤ 239068977/1000000000000 ∧
    upperStep (239068977/1000000000000) ≤ 237716757/1000000000000 ∧
    upperStep (237716757/1000000000000) ≤ 235014827/1000000000000 ∧
    upperStep (235014827/1000000000000) ≤ 229662931/1000000000000 ∧
    upperStep (229662931/1000000000000) ≤ 219246697/1000000000000 ∧
    upperStep (219246697/1000000000000) ≤ 199676592/1000000000000 ∧
    upperStep (199676592/1000000000000) ≤ 165413205/1000000000000 ∧
    upperStep (165413205/1000000000000) ≤ 113266637/1000000000000 ∧
    (113266637/1000000000000 : ℚ) < 1/8192 := by
  norm_num [upperStep]

end PressureBudget
