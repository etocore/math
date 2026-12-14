import Std

namespace PrimeDepth

/-- The 1200-group case of the coprime model is sharp.
If q ≥ 21 fit into depth 12011, the score loses at least 20.
For smaller q check k ≤ min(1200, ⌊12011/q⌋). -/
theorem sharp1200 (k q : Nat) (hk : 1 ≤ k) (hkr : k ≤ 1200)
    (hcap : k*q ≤ 12011) : (k-1)*q ≤ 11990 := by
  by_cases h : q ≥ 21
  · have he : (k-1)*q + q = k*q := by
      rw [← Nat.succ_mul,Nat.succ_eq_add_one,Nat.sub_add_cancel hk]
    omega
  by_cases z : q = 0
  · simp [z]
  have bound : ∀ u : Fin 21, (min 1200 (12011/u.val)-1)*u.val ≤ 11990 := by decide
  have hq : k ≤ 12011/q := (Nat.le_div_iff_mul_le (by omega : 0 < q)).mpr hcap
  have he : k-1 ≤ min 1200 (12011/q)-1 := by omega
  exact Nat.le_trans (Nat.mul_le_mul_right q he) (bound ⟨q,by omega⟩)

theorem attained1200 :
    1091 * 11 ≤ (12011 : Nat) ∧
    1201 * ((1091-1)*11) = 1199 * (12011-1) := by decide

theorem sharp600 (k q : Nat) (hk : 1 ≤ k) (hkr : k ≤ 600)
    (hcap : k*q ≤ 603) : (k-1)*q ≤ 600 := by
  have he : (k-1)*q + q = k*q := by
    rw [← Nat.succ_mul,Nat.succ_eq_add_one,Nat.sub_add_cancel hk]
  by_cases h : q ≥ 3
  · omega
  have : q = 0 ∨ q = 1 ∨ q = 2 := by omega
  rcases this with h0|h1|h2
  · subst q; simp
  · subst q; omega
  · subst q; omega

theorem attained600 :
    301 * 2 ≤ (603 : Nat) ∧
    301 * ((301-1)*2) = 300 * (603-1) := by decide

theorem large600 (v m t : Nat) (hv : v = 600*m+t) (hm : 600 ≤ m)
    (ht : t < 600) :
    600*m ≤ v ∧ 300*(v-1) ≤ 301*((600-1)*m) := by omega

#print axioms sharp1200
#print axioms attained1200
#print axioms sharp600
#print axioms attained600
#print axioms large600
end PrimeDepth

namespace PrimeDepth

/-- At r=600j the bound is attained on nine residue classes modulo 77.
The depth v=6r+7 leaves only six nontrivial possibilities for q. -/
theorem sharp_progression (j k q : Nat)
    (h7 : j % 7 = 3) (h5 : j % 11 ≠ 5) (h9 : j % 11 ≠ 9)
    (hk : 1 ≤ k) (hkr : k ≤ 600*j)
    (hcap : k*q ≤ 6*(600*j)+7) :
    (k-1)*q ≤ (600*j-1)*6 := by
  by_cases low : q ≤ 6
  · exact Nat.mul_le_mul (Nat.sub_le_sub_right hkr 1) low
  have he : (k-1)*q + q = k*q := by
    rw [← Nat.succ_mul,Nat.succ_eq_add_one,Nat.sub_add_cancel hk]
  by_cases high : 13 ≤ q
  · omega
  have cases : q = 7 ∨ q = 8 ∨ q = 9 ∨ q = 10 ∨ q = 11 ∨ q = 12 := by omega
  rcases cases with h|h|h|h|h|h <;> subst q <;> try omega
  have e : j % 11 = 0 ∨ j % 11 = 1 ∨ j % 11 = 2 ∨ j % 11 = 3 ∨
      j % 11 = 4 ∨ j % 11 = 6 ∨ j % 11 = 7 ∨ j % 11 = 8 ∨ j % 11 = 10 := by omega
  clear h7
  rcases e with h|h|h|h|h|h|h|h|h <;> omega

theorem attained_progression (j : Nat) (hj : 0 < j) :
    (600*j)*6 ≤ 6*(600*j)+7 ∧
    (600*j+1)*((600*j-1)*6) = (600*j-1)*((6*(600*j)+7)-1) := by
  refine ⟨by omega,?_⟩
  rw [show 6*(600*j)+7-1 = (600*j+1)*6 by omega]
  ac_rfl

#print axioms sharp_progression
#print axioms attained_progression
end PrimeDepth
