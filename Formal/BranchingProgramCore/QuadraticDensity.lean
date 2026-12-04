import GraphQuadratic

open scoped BigOperators

/-! Acceptance density for parity-guarded quadratic forms. The proof uses
four translations inside a binary vector space, not a polynomial normal
form or a graph-specific enumeration. -/
namespace BranchingProgramCore.QuadraticRectangle

open BranchingProgramCore.StructuralPaths

set_option autoImplicit false

section Density

variable {X : Type*} [AddCommGroup X] [Module F X] [Fintype X]

noncomputable def quadraticZeros (B : X →ₗ[F] Module.Dual F X) : Finset X := by
  classical
  exact Finset.univ.filter (fun x => B x x = 0)

theorem mem_quadraticZeros (B : X →ₗ[F] Module.Dual F X) (x : X) :
    x ∈ quadraticZeros B ↔ B x x = 0 := by
  classical
  simp [quadraticZeros]

private theorem field_nonzero_eq_one (a : F) (ha : a ≠ 0) : a = 1 := by
  fin_cases a
  · exact False.elim (ha rfl)
  · rfl

/-- Four translations suffice to cover the space by translates of the
zero level of a homogeneous quadratic form. -/
private theorem four_translate_cover (Z : Finset X) (u v : X)
    (h : ∀ x : X, x ∈ Z ∨ x+u ∈ Z ∨ x+v ∈ Z ∨ x+u+v ∈ Z) :
    Fintype.card X ≤ 4 * Z.card := by
  classical
  let t : Fin 4 → X := fun i =>
    if i = 0 then 0 else if i = 1 then u else if i = 2 then v else u+v
  have hc : ∀ x : X, ∃ i : Fin 4, x + t i ∈ Z := by
    intro x
    rcases h x with h0 | h1 | h2 | h3
    · exact ⟨0, by simpa [t] using h0⟩
    · exact ⟨1, by simpa [t] using h1⟩
    · exact ⟨2, by simpa [t] using h2⟩
    · exact ⟨3, by simpa [t,add_assoc] using h3⟩
  let C := (Finset.univ : Finset (Fin 4)).biUnion
    (fun i => Z.image (fun z => z - t i))
  have hu : (Finset.univ : Finset X) ⊆ C := by
    intro x _
    obtain ⟨i,hi⟩ := hc x
    apply Finset.mem_biUnion.mpr
    refine ⟨i,Finset.mem_univ _,Finset.mem_image.mpr ?_⟩
    exact ⟨x+t i,hi,by abel⟩
  calc
    Fintype.card X = (Finset.univ : Finset X).card := Finset.card_univ.symm
    _ ≤ C.card := Finset.card_le_card hu
    _ ≤ ∑ i : Fin 4, (Z.image (fun z => z - t i)).card := Finset.card_biUnion_le
    _ ≤ ∑ _i : Fin 4, Z.card := Finset.sum_le_sum (fun _ _ => Finset.card_image_le)
    _ = 4 * Z.card := by simp [Nat.mul_comm]

/-- The polar form is the second finite difference of a quadratic form. -/
theorem quadratic_second_difference (B : X →ₗ[F] Module.Dual F X) (x u v : X) :
    B (x+u+v) (x+u+v) - B (x+u) (x+u) - B (x+v) (x+v) + B x x =
      B u v + B v u := by
  simp only [map_add, LinearMap.add_apply]
  ring

/-- Every homogeneous quadratic form over F₂ vanishes on at least a
quarter of any finite binary vector space. No rank hypothesis is needed. -/
theorem quadratic_zero_density (B : X →ₗ[F] Module.Dual F X) :
    Fintype.card X ≤ 4 * (quadraticZeros B).card := by
  classical
  by_cases hp : ∀ u v, B u v + B v u = 0
  · by_cases hz : ∀ x, B x x = 0
    · apply four_translate_cover (quadraticZeros B) 0 0
      intro x
      exact Or.inl ((mem_quadraticZeros B x).2 (hz x))
    · push_neg at hz
      obtain ⟨u,hu⟩ := hz
      apply four_translate_cover (quadraticZeros B) u 0
      intro x
      by_cases hx : B x x = 0
      · exact Or.inl ((mem_quadraticZeros B x).2 hx)
      · right
        left
        apply (mem_quadraticZeros B (x+u)).2
        have he : B (x+u) (x+u) = B x x + B u u := by
          simp only [map_add, LinearMap.add_apply]
          linear_combination hp x u
        rw [he, field_nonzero_eq_one _ hx, field_nonzero_eq_one _ hu]
        decide
  · push_neg at hp
    obtain ⟨u,v,huv⟩ := hp
    apply four_translate_cover (quadraticZeros B) u v
    intro x
    simp only [mem_quadraticZeros]
    by_contra! hn
    obtain ⟨h0,h1,h2,h3⟩ := hn
    have hd := quadratic_second_difference B x u v
    rw [field_nonzero_eq_one _ h0,field_nonzero_eq_one _ h1,
      field_nonzero_eq_one _ h2,field_nonzero_eq_one _ h3] at hd
    have he : (1 : F) - 1 - 1 + 1 = 0 := by decide
    rw [he] at hd
    exact huv hd.symm

end Density

section Guard

variable {V : Type*} [Fintype V] [DecidableEq V]

def parityLinear (V : Type*) [Fintype V] : (V → F) →ₗ[F] F where
  toFun x := ∑ v : V, x v
  map_add' x y := by simp [Finset.sum_add_distrib]
  map_smul' c x := by simp [Pi.smul_apply,smul_eq_mul,Finset.mul_sum]

def fieldDecode (a : F) : Bool := decide (a = 1)

theorem bitField_decode (a : F) : bitField (fieldDecode a) = a := by
  fin_cases a <;> decide

theorem weight_cast_eq_field_sum (x : V → Bool) :
    (weight x : F) = ∑ v : V, bitField (x v) := by
  simp only [weight,Nat.cast_sum]
  apply Finset.sum_congr rfl
  intro i _
  cases h : x i <;> simp [bitField,bit,h]

private theorem binary_space_card (M : Type*) [AddCommGroup M] [Module F M]
    [Module.Finite F M] [Fintype M] :
    Fintype.card M = 2 ^ Module.finrank F M := by
  classical
  let b := Module.Free.chooseBasis F M
  have hc := Fintype.card_congr b.equivFun.toEquiv
  rw [Fintype.card_fun, ZMod.card, ← Module.finrank_eq_card_chooseBasisIndex] at hc
  exact hc

/-- The even-parity zero level accepts at least one eighth of the Boolean
cube, including the degenerate zero-dimensional and linear cases. -/
theorem guardedQuadratic_acceptance_density
    (B : (V → F) →ₗ[F] Module.Dual F (V → F)) :
    2 ^ Fintype.card V ≤ 8 * (acceptedInputs (guardedQuadratic B)).card := by
  classical
  let E := LinearMap.ker (parityLinear V)
  letI : Fintype E := Fintype.ofFinite E
  let BE : E →ₗ[F] Module.Dual F E := (B.comp E.subtype).compl₂ E.subtype
  have hz := quadratic_zero_density BE
  have hr := Submodule.finrank_le (LinearMap.range (parityLinear V))
  rw [CommSemiring.finrank_self] at hr
  have hf := LinearMap.finrank_range_add_finrank_ker (parityLinear V)
  rw [Module.finrank_fintype_fun_eq_card] at hf
  change Module.finrank F (LinearMap.range (parityLinear V)) +
    Module.finrank F E = Fintype.card V at hf
  have hd : Fintype.card V ≤ 1 + Module.finrank F E := by omega
  have hc : 2 ^ Fintype.card V ≤ 2 * Fintype.card E := by
    calc
      _ ≤ (2 : ℕ) ^ (1 + Module.finrank F E) := by gcongr <;> omega
      _ = _ := by rw [pow_add,binary_space_card E]; norm_num
  let decode : E → (V → Bool) := fun a v => fieldDecode ((a : V → F) v)
  have henc (a : E) : (fun v => bitField (decode a v)) = (a : V → F) := by
    funext v
    exact bitField_decode _
  have ha : (quadraticZeros BE).card ≤ (acceptedInputs (guardedQuadratic B)).card := by
    apply Finset.card_le_card_of_injOn decode
    · intro a ha
      apply (mem_acceptedInputs _ _).2
      have hq := (mem_quadraticZeros BE a).1 ha
      change B (a : V → F) (a : V → F) = 0 at hq
      have hcast : (weight (decode a) : F) = 0 := by
        rw [weight_cast_eq_field_sum]
        change parityLinear V (fun v => bitField (decode a v)) = 0
        rw [henc]
        exact LinearMap.mem_ker.mp a.property
      have hpar : weight (decode a) % 2 = 0 := by
        have h := (ZMod.natCast_eq_natCast_iff' (weight (decode a)) 0 2).mp
          (by simpa using hcast)
        simpa using h
      have hq' : B (fun v => bitField (decode a v)) (fun v => bitField (decode a v)) = 0 := by
        rw [henc,hq]
      simp [guardedQuadratic,parityGuard,hq',hpar]
    · intro a _ b _ he
      apply Subtype.ext
      rw [← henc a, ← henc b, he]
  calc
    2 ^ Fintype.card V ≤ 2 * Fintype.card E := hc
    _ ≤ 2 * (4 * (quadraticZeros BE).card) := Nat.mul_le_mul_left _ hz
    _ ≤ 2 * (4 * (acceptedInputs (guardedQuadratic B)).card) :=
      Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ ha)
    _ = _ := by omega

/-- Specialization to the edge-once graph predicate. -/
theorem graphPredicate_acceptance_density [LinearOrder V] (G : SimpleGraph V) :
    2 ^ Fintype.card V ≤ 8 * (acceptedInputs (graphPredicate G)).card :=
  guardedQuadratic_acceptance_density (coefficientBilinear (graphCoefficient G))

end Guard

end BranchingProgramCore.QuadraticRectangle
