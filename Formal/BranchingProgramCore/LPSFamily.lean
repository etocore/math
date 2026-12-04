import EigenvalueBridge
import Mathlib.NumberTheory.PrimesCongruentOne
import Mathlib.NumberTheory.LegendreSymbol.QuadraticReciprocity

/-! Select arbitrarily large admissible LPS parameters with Mathlib's
prime progression and quadratic reciprocity results. The actual LPS
graph construction and its deep spectral theorem remain a named external
hypothesis, not a new axiom. -/

namespace BranchingProgramCore.QuadraticRectangle

open BranchingProgramCore.StructuralPaths

set_option autoImplicit false

/-- Prime parameters with all elementary congruence requirements. -/
theorem exists_lps_five_parameter (N : ℕ) :
    ∃ q : ℕ, Nat.Prime q ∧ N < q ∧ 5^8 < q ∧
      q % 42000 = 1 ∧ q % 4 = 1 ∧ IsSquare (5 : ZMod q) := by
  obtain ⟨q,hq,hgt,hmod⟩ :=
    Nat.exists_prime_gt_modEq_one (k := 42000) (max N (5^8)) (by decide)
  have hm : q % 42000 = 1 := by
    change q % 42000 = 1 % 42000 at hmod
    simpa using hmod
  have hN : N < q := lt_of_le_of_lt (le_max_left _ _) hgt
  have hlarge : 5^8 < q := lt_of_le_of_lt (le_max_right _ _) hgt
  have h4 : q % 4 = 1 := by omega
  have h5 : q % 5 = 1 := by omega
  letI : Fact (Nat.Prime 5) := ⟨by decide⟩
  letI : Fact (Nat.Prime q) := ⟨hq⟩
  have hcast : (q : ZMod 5) = 1 := by
    have hh : (q : ZMod 5) = ((1 : ℕ) : ZMod 5) :=
      (ZMod.natCast_eq_natCast_iff' q 1 5).2 (by simpa using h5)
    simpa using hh
  have hs : IsSquare (q : ZMod 5) := by
    rw [hcast]
    exact ⟨1,by simp⟩
  have hq2 : q ≠ 2 := by omega
  have hsq : IsSquare ((5 : ℕ) : ZMod q) :=
    (ZMod.exists_sq_eq_prime_iff_of_mod_four_eq_one
      (p := 5) (q := q) (by decide) hq2).mp hs
  exact ⟨q,hq,hN,hlarge,hm,h4,by simpa using hsq⟩

/-- The elementary order grows at least as fast as the prime parameter. -/
theorem lps_order_ge_parameter (q : ℕ) (hq : 3 ≤ q) :
    q ≤ q*(q^2-1)/2 := by
  have hs : 3 ≤ q^2 := by nlinarith
  have ht : 2 ≤ q^2-1 := by omega
  have hp : 2*q ≤ q*(q^2-1) := by
    rw [Nat.mul_comm 2 q]
    exact Nat.mul_le_mul_left q ht
  omega

/-- The remaining classical graph-theoretic input, stated as a premise,
not as an axiom or a verified construction. The high lower cutoff avoids
small-prime degeneracies. The standard LPS construction has this property. -/
def LPSFiveExistence : Prop :=
  ∀ q : ℕ, Nat.Prime q → 5^8 < q → q % 4 = 1 →
    IsSquare (5 : ZMod q) →
      ∃ G : SimpleGraph (Fin (q*(q^2-1)/2)),
        (∀ v, (adjacentIn G v Finset.univ).card = 6) ∧
        DegreeSixEigenBound G

/-- Arbitrarily large finite graph instances with the lower bound for
all finite-state programs (here indexed by Fin s), conditional on exactly
the named LPS construction theorem. No spectral or cut-rank premise is
imposed on the individual chosen graphs beyond that hypothesis. -/
theorem lps_five_family_lower_bound (hLPS : LPSFiveExistence) (N : ℕ) :
    ∃ q t : ℕ, N < t ∧ Nat.Prime q ∧ q % 42000 = 1 ∧
      q*(q^2-1)/2 = 21000*t ∧
      ∃ G : SimpleGraph (Fin (q*(q^2-1)/2)),
        (∀ v, (adjacentIn G v Finset.univ).card = 6) ∧
        DegreeSixEigenBound G ∧
        ∀ (s h : ℕ) (P : Program (Fin (q*(q^2-1)/2)) (Fin s)),
          h ≤ 21*t → Computes P (graphPredicate G) →
          SyntacticQuota P 1 h → 2^(60*t) ≤ 8*s := by
  obtain ⟨q,hq,hgt,hlarge,hm,h4,hsq⟩ :=
    exists_lps_five_parameter (21000*N)
  obtain ⟨t,ht⟩ := lps_order_block_multiple q hm
  have horder := lps_order_ge_parameter q (by omega)
  have htN : N < t := by omega
  obtain ⟨G,hreg,heig⟩ := hLPS q hq hlarge h4 hsq
  refine ⟨q,t,htN,hq,hm,ht,G,hreg,heig,?_⟩
  intro s h P hh hcomp hquota
  have hn : Fintype.card (Fin (q*(q^2-1)/2)) = 21000*t := by
    rw [Fintype.card_fin,ht]
  simpa only [Fintype.card_fin] using
    (degree_six_eigen_block_bound G P hcomp t h hn hh hquota hreg heig)

end BranchingProgramCore.QuadraticRectangle
