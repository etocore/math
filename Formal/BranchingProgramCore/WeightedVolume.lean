import RankSizedMinor

open scoped BigOperators

/-! Exact weighted mask-volume bounds, with integer arithmetic throughout.
The final theorem is conditional on the uniform cut-rank estimate. The
block length is restricted to multiples of 21000 to avoid rounding or
real-exponent assumptions. -/
namespace BranchingProgramCore.QuadraticRectangle

open BranchingProgramCore.StructuralPaths
open BranchingProgramCore.ComplementaryRank

set_option autoImplicit false
set_option maxRecDepth 12000
set_option maxHeartbeats 4000000

variable {V : Type*} [DecidableEq V]

/-- The complete weighted powerset expansion, without an exception cap. -/
theorem weighted_mask_powerset_identity (U I : Finset V) (z : ℕ) :
    (∑ M ∈ U.powerset, 2^(M ∩ I).card * z^(U.card-M.card)) =
      (z+2)^(U ∩ I).card * (z+1)^(U \ I).card := by
  let w : V → ℕ := fun v => if v ∈ I then 2 else 1
  have hweight (M : Finset V) :
      (∏ v ∈ M, w v) = (2 : ℕ)^(M ∩ I).card := by
    have hh := Finset.prod_ite_mem M I (fun _ : V => (2 : ℕ))
    simpa only [w,Finset.prod_const] using hh
  calc
    _ = ∑ M ∈ U.powerset, (∏ v ∈ M, w v) * (∏ _v ∈ U \ M, z) := by
      apply Finset.sum_congr rfl
      intro M hM
      rw [hweight,Finset.prod_const,Finset.card_sdiff_of_subset (Finset.mem_powerset.mp hM)]
    _ = ∏ v ∈ U, (w v + z) := (Finset.prod_add w (fun _ : V => z) U).symm
    _ = (∏ v ∈ U ∩ I, (w v + z)) * (∏ v ∈ U \ I, (w v + z)) :=
      (Finset.prod_inter_mul_prod_sdiff U I (fun v => w v + z)).symm
    _ = _ := by
      have h₁ : (∏ v ∈ U ∩ I, (w v + z)) = (z+2)^(U ∩ I).card := by
        apply Finset.prod_eq_pow_card
        intro v hv
        simp [w,(Finset.mem_inter.mp hv).2,Nat.add_comm]
      have h₂ : (∏ v ∈ U \ I, (w v + z)) = (z+1)^(U \ I).card := by
        apply Finset.prod_eq_pow_card
        intro v hv
        simp [w,(Finset.mem_sdiff.mp hv).2,Nat.add_comm]
      rw [h₁,h₂]

/-- A positive integer evaluation point controls the truncated mask
volume. This is the rational generating-function estimate with all
denominators cleared. -/
theorem pivotMaskVolume_scaled_le (U I : Finset V) (h z : ℕ)
    (hz : 1 ≤ z) :
    z^(U.card-h) * pivotMaskVolume U I h ≤
      (z+2)^(U ∩ I).card * (z+1)^(U \ I).card := by
  unfold pivotMaskVolume
  rw [Finset.mul_sum, ← weighted_mask_powerset_identity]
  calc
    _ ≤ ∑ M ∈ maskBook U h, 2^(M ∩ I).card * z^(U.card-M.card) := by
      apply Finset.sum_le_sum
      intro M hM
      have hm := ((mem_maskBook U M h).1 hM).2
      have he : U.card-h ≤ U.card-M.card := Nat.sub_le_sub_left hm _
      have hp : z^(U.card-h) ≤ z^(U.card-M.card) := by gcongr <;> omega
      rw [Nat.mul_comm (z^(U.card-h))]
      exact Nat.mul_le_mul_left _ hp
    _ ≤ _ := by
      unfold maskBook
      rw [Finset.sum_filter]
      apply Finset.sum_le_sum
      intro M _
      by_cases hm : M.card ≤ h <;> simp [hm]

/-- Amplify a small ratio certificate using only symbolic arithmetic.
The variable bases prevent simplification from expanding large powers. -/
private theorem amplify_ratio_shift
    (a b c d e : ℕ) (p q u k j P Q U v J E : ℕ)
    (ha : 0 < a) (hp : p*k=P) (hq : q*k=Q) (hu : u*k=U)
    (he : e=2^v) (hshift : j+v*U=J+v*E)
    (hs : a*b^p*c^q ≤ d*e^u)
    (hc : d^k ≤ 2^j*a^k) :
    b^P*c^Q ≤ 2^J*e^E := by
  have hk : a^k*b^P*c^Q ≤ d^k*e^U := by
    have hh := pow_le_pow_left' hs k
    simpa only [mul_pow, ← pow_mul,hp,hq,hu] using hh
  have hscaled : a^k*(b^P*c^Q) ≤ a^k*(2^j*e^U) := by
    calc
      _ = a^k*b^P*c^Q := by ac_rfl
      _ ≤ d^k*e^U := hk
      _ ≤ (2^j*a^k)*e^U := Nat.mul_le_mul_right _ hc
      _ = _ := by ac_rfl
  have h : b^P*c^Q ≤ 2^j*e^U := by
    by_contra! hn
    exact (not_lt_of_ge hscaled) (Nat.mul_lt_mul_of_pos_left hn (pow_pos ha _))
  have hfinal : (2 : ℕ)^j*e^U = 2^J*e^E := by
    simp only [he, ← pow_mul, ← pow_add,hshift]
  exact h.trans (le_of_eq hfinal)

/-- The 10500-coordinate certificate is obtained from two small exact
integer comparisons and the symbolic amplification lemma. -/
theorem pivot_volume_block_certificate :
    (514 : ℕ)^500 * 513^10000 ≤ 2^220 * 512^10479 := by
  have hs : (2000 : ℕ)*514^5*513^100 ≤ 2479*512^105 := by norm_num
  have hc : (2479 : ℕ)^100 ≤ 2^31*2000^100 := by norm_num
  exact amplify_ratio_shift 2000 514 513 2479 512
    5 100 105 100 31 500 10000 10500 9 220 10479
    (by decide) (by decide) (by decide) (by decide)
    (by decide) (by decide) hs hc

/-- Raise a product inequality to an arbitrary power without simplifying
any of the concrete bases or block exponents. -/
private theorem repeat_product_certificate
    (a b c d p q r s t : ℕ) (h : a^p*b^q ≤ c^r*d^s) :
    a^(p*t)*b^(q*t) ≤ c^(r*t)*d^(s*t) := by
  simpa only [mul_pow, ← pow_mul] using (pow_le_pow_left' h t)

/-- Each balanced shore with 500t marked pivots and at most 21t
exceptions has weighted volume at most 2^(220t). -/
theorem pivotMaskVolume_degree_six_block (U I : Finset V) (t h : ℕ)
    (hU : U.card = 10500*t) (hI : I ⊆ U) (hIc : I.card = 500*t)
    (hh : h ≤ 21*t) :
    pivotMaskVolume U I h ≤ 2^(220*t) := by
  have hvol := pivotMaskVolume_scaled_le U I h 512 (by norm_num)
  have hinter : U ∩ I = I := Finset.inter_eq_right.mpr hI
  have hdiff : (U \ I).card = 10000*t := by
    rw [Finset.card_sdiff_of_subset hI,hU,hIc]
    omega
  rw [hinter,hIc,hdiff] at hvol
  change (512 : ℕ)^(U.card-h) * pivotMaskVolume U I h ≤
    514^(500*t)*513^(10000*t) at hvol
  have hp : (514 : ℕ)^(500*t)*513^(10000*t) ≤ 2^(220*t)*512^(10479*t) :=
    repeat_product_certificate 514 513 2 512 500 10000 220 10479 t
      pivot_volume_block_certificate
  have he : 10479*t ≤ U.card-h := by omega
  have hz : (512 : ℕ)^(10479*t) ≤ 512^(U.card-h) :=
    pow_le_pow_right' (by decide : 1 ≤ (512 : ℕ)) he
  have hscaled : (512 : ℕ)^(10479*t)*pivotMaskVolume U I h ≤
      512^(10479*t)*2^(220*t) := by
    calc
      _ ≤ 512^(U.card-h)*pivotMaskVolume U I h := Nat.mul_le_mul_right _ hz
      _ ≤ 514^(500*t)*513^(10000*t) := hvol
      _ ≤ 2^(220*t)*512^(10479*t) := hp
      _ = _ := Nat.mul_comm _ _
  by_contra! hn
  exact (not_lt_of_ge hscaled) (Nat.mul_lt_mul_of_pos_left hn (by positivity))

/-- Cancel the common power of two from the finite state bound. The
three lost bits are precisely the parity-guarded acceptance-density cost. -/
theorem block_exponent_aggregation (s t : ℕ)
    (hb : (2 : ℕ)^(21000*t) ≤ 8*(s*(2^(20500*t)*2^(220*t)*2^(220*t)))) :
    2^(60*t) ≤ 8*s := by
  have he₁ : (2 : ℕ)^(21000*t) = 2^(60*t)*2^(20940*t) := by
    rw [← pow_add]
    congr 1
    omega
  have he₂ : (2 : ℕ)^(20500*t)*2^(220*t)*2^(220*t) = 2^(20940*t) := by
    rw [← pow_add, ← pow_add]
    congr 1
    omega
  rw [he₁,he₂,← Nat.mul_assoc] at hb
  by_contra! hn
  exact (not_lt_of_ge hb) (Nat.mul_lt_mul_of_pos_right hn (by positivity))

variable [Fintype V]

/-- Fully assembled finite lower-bound inequality, conditional only on
the uniform balanced cut rank. On n=21000t, rank at least 500t and
h<=21t yield 2^(60t) <= 8|S|. The spectral proof of that graph rank
hypothesis is a separate obligation. -/
theorem degree_six_rank_conditional_block_bound {S : Type*}
    [LinearOrder V] [Fintype S] (G : SimpleGraph V) (P : Program V S)
    (hcomp : Computes P (graphPredicate G)) (t h : ℕ)
    (hn : Fintype.card V = 21000*t) (hh : h ≤ 21*t)
    (hq : SyntacticQuota P 1 h)
    (hcut : ∀ L : Finset V, L.card = 10500*t →
      500*t ≤ Module.finrank F (LinearMap.range
        (mixedMap (coefficientBilinear (graphCoefficient G)) L))) :
    2^(60*t) ≤ 8*Fintype.card S := by
  have hvol : ∀ L : Finset V, L.card = 10500*t → ∀ I J : Finset V,
      I ⊆ L → J ⊆ Finset.univ \ L → I.card = 500*t → J.card = 500*t →
        pivotMaskVolume (Finset.univ \ L) J h ≤ 2^(220*t) ∧
          pivotMaskVolume L I h ≤ 2^(220*t) := by
    intro L hL I J hI hJ hIc hJc
    have hR : ((Finset.univ : Finset V) \ L).card = 10500*t := by
      rw [Finset.card_sdiff_of_subset (Finset.subset_univ L),Finset.card_univ,hn,hL]
      omega
    exact ⟨pivotMaskVolume_degree_six_block _ J t h hR hJ hJc hh,
      pivotMaskVolume_degree_six_block L I t h hL hI hIc hh⟩
  have hb := graph_rank_implies_pivot_state_bound G P hcomp h hq
    (10500*t) (500*t) (2^(220*t)) (2^(220*t)) (by omega) (by omega) hcut hvol
  rw [hn,show 21000*t-500*t = 20500*t by omega] at hb
  exact block_exponent_aggregation (Fintype.card S) t hb

end BranchingProgramCore.QuadraticRectangle
