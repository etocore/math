import Mathlib

/- Arithmetic fragment only. The analytic cluster theorem and Wilson operator
   construction are not formalized here. No kernel check has been run. -/
namespace ConnectedClusterConstants

theorem electric_tail : (8 : ℚ) / 65536 < 1 / 4096 := by norm_num

theorem electric_exp : (8 / 3 : ℚ)^12 > 65536 := by norm_num

theorem kp_constant : (85 * 8 : ℚ) / (4096 - 4 * 84 * 8) < 1 := by norm_num

theorem log_two_taylor :
    (1 : ℚ) + 25 / 36 + (25 / 36)^2 / 2 +
    (25 / 36)^3 / 6 + (25 / 36)^4 / 24 > 2 := by norm_num

theorem block_count_base :
    (6 * (25 / 3 : ℚ) + 1) * (8 * (25 / 3 : ℚ) + 13) < 4096 := by norm_num

theorem pressure_threshold : (768 : ℚ) / 4096^2 < 1 / 4097 := by norm_num

theorem integral_budget : (768 : ℚ) / 48 = 16 := by norm_num

end ConnectedClusterConstants
