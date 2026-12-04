import Mathlib

open scoped BigOperators

/-! Core lemmas for adaptive branching programs.
    Candidate source: requires kernel replay against the pinned toolchain. -/
namespace BranchingProgramCore

set_option autoImplicit false

/-- A pointwise lower bound for survival weights. -/
theorem pow_half_ge_one_sub_half_mul (m : ℕ) :
    (1 / 2 : ℚ) ^ m ≥ 1 - (m : ℚ) / 2 := by
  induction m with
  | zero => norm_num
  | succ n ih =>
    push_cast
    rw [pow_succ]
    have hn : (0 : ℚ) ≤ (n : ℚ) := Nat.cast_nonneg n
    linarith

/-- The local conflict charge; the hypotheses on products are explicit. -/
theorem product_survival_overlap_bound
    (au av c : ℚ)
    (hau0 : 0 ≤ au) (hau1 : au ≤ 1)
    (hav0 : 0 ≤ av) (hav1 : av ≤ 1)
    (hc0 : 1 / 2 < c) (hc1 : c < 1)
    (sharedCore uTailVCore vTailUCore sharedTail : Bool)
    (h_uv : uTailVCore = true → au * av ≤ 1 / 2)
    (h_vu : vTailUCore = true → au * av ≤ 1 / 2)
    (h_tt : sharedTail = true → au * av ≤ 1 / 4) :
    let elig : ℚ := if sharedCore then 0 else 1
    let good : ℚ :=
      if (sharedCore || uTailVCore || vTailUCore || sharedTail) then 0 else au * av
    good - c * elig ≥ au * av - c
      - (if sharedCore then 1 - c else 0)
      - (if uTailVCore then 1 / 2 else 0)
      - (if vTailUCore then 1 / 2 else 0)
      - (if sharedTail then 1 / 4 else 0) := by
  have hprod : au * av ≤ 1 := by
    calc
      au * av ≤ 1 * av := mul_le_mul_of_nonneg_right hau1 hav0
      _ = av := one_mul av
      _ ≤ 1 := hav1
  cases sharedCore <;> cases uTailVCore <;> cases vTailUCore <;> cases sharedTail <;>
    simp_all <;> linarith

/-- Local hard-core density on one unblocked edge. No independence across
    different graph edges is claimed by this lemma. -/
theorem hardcore_edge_rectangle_bound
    (ρ : ℚ) (hρ0 : 0 < ρ) (hρ1 : ρ < 1)
    (R_L R_R : Bool → Bool)
    (hrect : ∀ u v, R_L u = true → R_R v = true → (u || v) = true) :
    let lam : ℚ := ρ / (1 - ρ)
    let Z : ℚ := 1 + 2 * lam
    let W : ℚ := (if R_L true && R_R true then 1 else 0)
      + (if R_L true && R_R false then lam else 0)
      + (if R_L false && R_R true then lam else 0)
    W / Z ≤ 1 / (1 + ρ) := by
  intro lam Z W
  have h1m : 0 < 1 - ρ := by linarith
  have h1p : 0 < 1 + ρ := by linarith
  have hlam : 0 < lam := div_pos hρ0 h1m
  have hZ : 0 < Z := by dsimp only [Z]; linarith
  have hlink : lam * (1 - ρ) = ρ := by
    dsimp only [lam]
    exact div_mul_cancel₀ _ (ne_of_gt h1m)
  have hff : ¬(R_L false = true ∧ R_R false = true) := by
    rintro ⟨hl, hr⟩
    have hf := hrect false false hl hr
    simp at hf
  have hW : W ≤ 1 + lam := by
    dsimp only [W]
    cases hlt : R_L true <;> cases hlf : R_L false <;>
      cases hrt : R_R true <;> cases hrf : R_R false <;>
      simp_all <;> linarith
  apply (div_le_div_iff₀ hZ h1p).2
  calc
    W * (1 + ρ) ≤ (1 + lam) * (1 + ρ) :=
      mul_le_mul_of_nonneg_right hW h1p.le
    _ = 1 * Z := by dsimp only [Z]; nlinarith only [hlink]

/-- Denominator-cleared induction for sampling without replacement. -/
private theorem descFactorial_cross_ge (M B t : ℕ) (ht : t ≤ M)
    (hB : B ≤ M - t) :
    ∀ j ≤ t,
      (1 - (B : ℚ) / ((M - t + 1 : ℕ) : ℚ)) ^ j *
        (M.descFactorial j : ℚ) ≤ ((M - B).descFactorial j : ℚ) := by
  let D : ℚ := ((M - t + 1 : ℕ) : ℚ)
  let r : ℚ := 1 - (B : ℚ) / D
  have hD : 0 < D := by
    dsimp only [D]
    positivity
  have hBD : (B : ℚ) ≤ D := by
    dsimp only [D]
    exact_mod_cast (show B ≤ M - t + 1 by omega)
  have hr : 0 ≤ r := by
    dsimp only [r]
    linarith [(div_le_one hD).2 hBD]
  change ∀ j ≤ t, r ^ j * (M.descFactorial j : ℚ) ≤ ((M - B).descFactorial j : ℚ)
  intro j
  induction j with
  | zero => intro _; simp
  | succ j ih =>
    intro hj
    have hj' : j ≤ t := by omega
    have hDj : D ≤ ((M - j : ℕ) : ℚ) := by
      dsimp only [D]
      exact_mod_cast (show M - t + 1 ≤ M - j by omega)
    have hsub : ((M - B - j : ℕ) : ℚ) = ((M - j : ℕ) : ℚ) - (B : ℚ) := by
      have heq : M - B - j = M - j - B := by omega
      rw [heq, Nat.cast_sub (show B ≤ M - j by omega)]
    have hq : (B : ℚ) / D * D = B := div_mul_cancel₀ _ (ne_of_gt hD)
    have hqle : (B : ℚ) ≤ (B : ℚ) / D * ((M - j : ℕ) : ℚ) := by
      calc
        (B : ℚ) = (B : ℚ) / D * D := hq.symm
        _ ≤ _ := mul_le_mul_of_nonneg_left hDj (div_nonneg (Nat.cast_nonneg B) hD.le)
    have hstep : r * ((M - j : ℕ) : ℚ) ≤ ((M - B - j : ℕ) : ℚ) := by
      dsimp only [r]
      rw [hsub]
      calc
        (1 - (B : ℚ) / D) * ((M - j : ℕ) : ℚ) =
            ((M - j : ℕ) : ℚ) - (B : ℚ) / D * ((M - j : ℕ) : ℚ) := by ring
        _ ≤ _ := sub_le_sub_left hqle _
    simp only [pow_succ, Nat.descFactorial_succ, Nat.cast_mul]
    calc
      _ = (r ^ j * (M.descFactorial j : ℚ)) * (r * ((M - j : ℕ) : ℚ)) := by ring
      _ ≤ ((M - B).descFactorial j : ℚ) * ((M - B - j : ℕ) : ℚ) :=
        mul_le_mul (ih hj') hstep (mul_nonneg hr (Nat.cast_nonneg _)) (Nat.cast_nonneg _)
      _ = _ := by ring

/-- The original choose-ratio statement, including the zero-tail cases. -/
theorem falling_factorial_ratio_ge (M B t : ℕ) (ht : t ≤ M) :
    (Nat.choose (M - B) t : ℚ) / (Nat.choose M t : ℚ) ≥
      (max 0 (1 - (B : ℚ) / ((M - t + 1 : ℕ) : ℚ))) ^ t := by
  by_cases h0 : t = 0
  · subst t; simp
  have hD : (0 : ℚ) < ((M - t + 1 : ℕ) : ℚ) := by positivity
  by_cases hB : B ≤ M - t
  · have hBD : (B : ℚ) ≤ ((M - t + 1 : ℕ) : ℚ) := by
      exact_mod_cast (show B ≤ M - t + 1 by omega)
    have hr : 0 ≤ 1 - (B : ℚ) / ((M - t + 1 : ℕ) : ℚ) := by
      linarith [(div_le_one hD).2 hBD]
    rw [max_eq_right hr]
    have h := descFactorial_cross_ge M B t ht hB t le_rfl
    simp only [Nat.descFactorial_eq_factorial_mul_choose, Nat.cast_mul] at h
    have hc : (0 : ℚ) < (M.choose t : ℚ) := by
      exact_mod_cast Nat.choose_pos ht
    have hf : (0 : ℚ) < (t.factorial : ℚ) := by
      exact_mod_cast Nat.factorial_pos t
    apply (le_div_iff₀ hc).2
    let r : ℚ := 1 - (B : ℚ) / ((M - t + 1 : ℕ) : ℚ)
    change r ^ t * (M.choose t : ℚ) ≤ ((M - B).choose t : ℚ)
    change r ^ t * ((t.factorial : ℚ) * (M.choose t : ℚ)) ≤
      (t.factorial : ℚ) * ((M - B).choose t : ℚ) at h
    have h' : (t.factorial : ℚ) * (r ^ t * (M.choose t : ℚ)) ≤
        (t.factorial : ℚ) * ((M - B).choose t : ℚ) := by
      calc
        _ = r ^ t * ((t.factorial : ℚ) * (M.choose t : ℚ)) := by ring
        _ ≤ _ := h
    by_contra! hn
    exact (not_lt_of_ge h') (mul_lt_mul_of_pos_left hn hf)
  · have hDB : ((M - t + 1 : ℕ) : ℚ) ≤ (B : ℚ) := by
      exact_mod_cast (show M - t + 1 ≤ B by omega)
    have hr : 1 - (B : ℚ) / ((M - t + 1 : ℕ) : ℚ) ≤ 0 := by
      linarith [(one_le_div hD).2 hDB]
    rw [max_eq_left hr, zero_pow h0]
    positivity

/-- Count the vertices whose read quota is exceeded from an auxiliary-read cap. -/
theorem zero_skipping_syntactic_quota {V : Type*} [Fintype V]
    (reads : V → ℕ) (D A k : ℕ)
    (haux : ∑ v : V, (reads v - 1) ≤ D * A) :
    k * (Finset.univ.filter (fun v => k < reads v)).card ≤ D * A := by
  classical
  let H := Finset.univ.filter (fun v => k < reads v)
  have h1 : k * H.card ≤ ∑ v ∈ H, (reads v - 1) := by
    calc
      k * H.card = ∑ _v ∈ H, k := by simp [Nat.mul_comm]
      _ ≤ ∑ v ∈ H, (reads v - 1) := by
        apply Finset.sum_le_sum
        intro v hv
        have hlt : k < reads v := (Finset.mem_filter.mp hv).2
        omega
  have h2 : ∑ v ∈ H, (reads v - 1) ≤ ∑ v : V, (reads v - 1) := by
    apply Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ H)
    intro v _ _
    exact Nat.zero_le _
  exact le_trans h1 (le_trans h2 haux)

/-- If a variable is queried in both fragments, their combined read count
    exceeds the read-once quota. This bridges actual query counts to set overlap. -/
theorem splice_inter_le_heavy {V : Type*} [Fintype V] [DecidableEq V]
    (L R : Finset V) (a b : V → ℕ)
    (ha : ∀ v ∈ L, 1 ≤ a v) (hb : ∀ v ∈ R, 1 ≤ b v) :
    (L ∩ R).card ≤ (Finset.univ.filter (fun v => 1 < a v + b v)).card := by
  apply Finset.card_le_card
  intro v hv
  obtain ⟨hL, hR⟩ := Finset.mem_inter.mp hv
  apply Finset.mem_filter.mpr
  exact ⟨Finset.mem_univ v, by
    have h1 := ha v hL
    have h2 := hb v hR
    omega⟩

/-- Anchor lemma for one state class. The quota is assumed for all structural
    prefix/suffix recombinations, not only consistent paths. -/
theorem anchor_cross_probe_bound {V I : Type*} [Fintype V] [DecidableEq V]
    (L R : I → Finset V) (anchor z : I) (h : ℕ)
    (hcover : L anchor ∪ R anchor = Finset.univ)
    (hsplice : ∀ i j, (L i ∩ R j).card ≤ h) :
    (L z \ L anchor).card ≤ h ∧ (L anchor ∩ R z).card ≤ h := by
  constructor
  · have hsub : L z \ L anchor ⊆ L z ∩ R anchor := by
      intro v hv
      obtain ⟨hz, hnot⟩ := Finset.mem_sdiff.mp hv
      have hu : v ∈ L anchor ∪ R anchor := by
        rw [hcover]
        exact Finset.mem_univ v
      exact Finset.mem_inter.mpr ⟨hz, (Finset.mem_union.mp hu).resolve_left hnot⟩
    exact le_trans (Finset.card_le_card hsub) (hsplice z anchor)
  · exact hsplice anchor z

/-- Conditional arithmetic check, not a graph-existence theorem. -/
theorem adaptive_3block_beats_48_percent :
    (1 / 3 : ℚ) + (1 / 4 : ℚ) / 2 = 11 / 24 ∧ (11 / 24 : ℚ) < 48 / 100 := by
  constructor <;> norm_num

/-- Rational upper enclosure for the degree-54 Ramanujan spectral ratio. -/
theorem lps_53_ramanujan_bound :
    ((27 / 100 : ℚ) * 54) ^ 2 ≥ 4 * 53 := by
  norm_num

end BranchingProgramCore
