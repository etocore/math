import PositiveException

open scoped BigOperators

/-! A rank-based rectangle estimate over the two-element field.
The mixed term is represented by a linear map into the right dual space;
the remaining terms can be arbitrary functions of their own shore.
-/
namespace BranchingProgramCore.QuadraticRectangle

set_option autoImplicit false

abbrev F := ZMod 2

section RankBound

variable {X Y : Type*} [AddCommGroup X] [Module F X]
  [AddCommGroup Y] [Module F Y]

/-- Four equal corner values cancel the two shore-local terms. -/
theorem four_corner_cancellation (T : X →ₗ[F] Module.Dual F Y)
    (g : X → F) (h : Y → F) (c : F) (a a₀ : X) (b b₀ : Y)
    (h11 : g a + h b + T a b = c)
    (h10 : g a + h b₀ + T a b₀ = c)
    (h01 : g a₀ + h b + T a₀ b = c)
    (h00 : g a₀ + h b₀ + T a₀ b₀ = c) :
    T (a - a₀) (b - b₀) = 0 := by
  simp only [map_sub, LinearMap.sub_apply]
  linear_combination h11 - h10 - h01 + h00

private theorem card_eq_two_pow (M : Type*) [AddCommGroup M] [Module F M]
    [Module.Finite F M] [Fintype M] :
    Fintype.card M = 2 ^ Module.finrank F M := by
  classical
  let b := Module.Free.chooseBasis F M
  have hc := Fintype.card_congr b.equivFun.toEquiv
  rw [Fintype.card_fun, ZMod.card, ← Module.finrank_eq_card_chooseBasisIndex] at hc
  exact hc

private theorem translate_card_le {M : Type*} [AddCommGroup M] [Module F M]
    [Module.Finite F M] [Fintype M]
    (W : Submodule F M) (A : Finset M) (a₀ : M)
    (ha : ∀ a ∈ A, a - a₀ ∈ W) :
    A.card ≤ 2 ^ Module.finrank F W := by
  classical
  letI : Fintype W := Fintype.ofFinite W
  let fn : ↥A → W := fun a => ⟨(a : M) - a₀, ha a a.property⟩
  have hinj : Function.Injective fn := by
    intro a b hab
    have he := congrArg (fun w : W => (w : M)) hab
    change (a : M) - a₀ = (b : M) - a₀ at he
    apply Subtype.ext
    exact sub_left_inj.mp he
  have hc := Fintype.card_le_of_injective fn hinj
  rw [Fintype.card_coe, card_eq_two_pow W] at hc
  exact hc

variable [Module.Finite F X] [Module.Finite F Y] [Fintype X] [Fintype Y]

/-- Rank-rectangle (Lindsey-type) bound. The rank is that of the mixed
linear map, not the rank of the adjacency matrix of the whole graph.
All four-corner identities are derived from the constant rectangle value. -/
theorem bilinear_rectangle_card_le (T : X →ₗ[F] Module.Dual F Y)
    (g : X → F) (h : Y → F) (c : F) (A : Finset X) (B : Finset Y)
    (hrect : ∀ a ∈ A, ∀ b ∈ B, g a + h b + T a b = c) :
    A.card * B.card ≤
      2 ^ (Module.finrank F X + Module.finrank F Y -
        Module.finrank F (LinearMap.range T)) := by
  classical
  by_cases ha : A.Nonempty
  · by_cases hb : B.Nonempty
    · obtain ⟨a₀,ha₀⟩ := ha
      obtain ⟨b₀,hb₀⟩ := hb
      let W : Submodule F X :=
        { carrier := {u | ∀ b ∈ B, T u (b-b₀) = 0}
          zero_mem' := by
            intro b hb
            simp
          add_mem' := by
            intro u v hu hv
            change (∀ b ∈ B, T u (b-b₀) = 0) at hu
            change (∀ b ∈ B, T v (b-b₀) = 0) at hv
            intro b hb
            simp [map_add,hu b hb,hv b hb]
          smul_mem' := by
            intro z u hu
            change (∀ b ∈ B, T u (b-b₀) = 0) at hu
            intro b hb
            simp [map_smul,hu b hb] }
      let TW : W →ₗ[F] Module.Dual F Y := T.comp W.subtype
      let D := LinearMap.range TW
      have hA : ∀ a ∈ A, a-a₀ ∈ W := by
        intro a haa
        change ∀ b ∈ B, T (a-a₀) (b-b₀) = 0
        intro b hbb
        exact four_corner_cancellation T g h c a a₀ b b₀
          (hrect a haa b hbb) (hrect a haa b₀ hb₀)
          (hrect a₀ ha₀ b hbb) (hrect a₀ ha₀ b₀ hb₀)
      have hB : ∀ b ∈ B, b-b₀ ∈ D.dualCoannihilator := by
        intro b hbb
        apply (Submodule.mem_dualCoannihilator (b-b₀)).2
        intro φ hφ
        obtain ⟨u,hu⟩ := LinearMap.mem_range.mp hφ
        rw [← hu]
        change T (u : X) (b-b₀) = 0
        have huv : ∀ b ∈ B, T (u : X) (b-b₀) = 0 := u.property
        exact huv b hbb
      have hK : (LinearMap.ker TW).map W.subtype ≤ LinearMap.ker T := by
        intro v hv
        obtain ⟨u,hu,rfl⟩ := Submodule.mem_map.mp hv
        apply LinearMap.mem_ker.mpr
        exact LinearMap.mem_ker.mp hu
      have hker := Submodule.finrank_mono hK
      rw [Submodule.finrank_map_subtype_eq] at hker
      have hW := LinearMap.finrank_range_add_finrank_ker TW
      have hX := LinearMap.finrank_range_add_finrank_ker T
      have hY := Subspace.finrank_add_finrank_dualCoannihilator_eq D
      change Module.finrank F D + Module.finrank F (LinearMap.ker TW) =
        Module.finrank F W at hW
      have hdim : Module.finrank F W + Module.finrank F D.dualCoannihilator ≤
          Module.finrank F X + Module.finrank F Y -
            Module.finrank F (LinearMap.range T) := by omega
      calc
        A.card * B.card ≤
            2 ^ Module.finrank F W * 2 ^ Module.finrank F D.dualCoannihilator :=
          Nat.mul_le_mul (translate_card_le W A a₀ hA)
            (translate_card_le D.dualCoannihilator B b₀ hB)
        _ = 2 ^ (Module.finrank F W + Module.finrank F D.dualCoannihilator) := by
          rw [pow_add]
        _ ≤ _ := by gcongr <;> omega
    · rw [Finset.not_nonempty_iff_eq_empty.mp hb]
      simp
  · rw [Finset.not_nonempty_iff_eq_empty.mp ha]
    simp

end RankBound

section AssignmentBridge

open BranchingProgramCore.StructuralPaths

variable {V S : Type*} [Fintype V] [DecidableEq V]

/-- The two-element field encoding of a Boolean value. -/
def bitField (b : Bool) : F := if b then 1 else 0

theorem bitField_injective : Function.Injective bitField := by
  intro a b hab
  cases a <;> cases b <;> simp_all [bitField]

abbrev Shore (L : Finset V) := ↥L → F

def encode (L : Finset V) (x : V → Bool) : Shore L :=
  fun v => bitField (x v)

theorem encode_hybrid_left (L : Finset V) (z x : V → Bool) :
    encode L (hybrid L z x) = encode L z := by
  funext v
  simp [encode,hybrid,v.property]

theorem encode_hybrid_right (L : Finset V) (z x : V → Bool) :
    encode (Finset.univ \ L) (hybrid L z x) = encode (Finset.univ \ L) x := by
  funext v
  have hn : (v : V) ∉ L := (Finset.mem_sdiff.mp v.property).2
  simp [encode,hybrid,hn]

theorem encode_pair_injective (L : Finset V) :
    Function.Injective (fun x : V → Bool =>
      (encode L x, encode (Finset.univ \ L) x)) := by
  intro x y he
  funext v
  by_cases hv : v ∈ L
  · apply bitField_injective
    exact congrFun (congrArg Prod.fst he) (⟨v,hv⟩ : ↥L)
  · have hu : v ∈ (Finset.univ : Finset V) \ L :=
      Finset.mem_sdiff.mpr ⟨Finset.mem_univ _,hv⟩
    apply bitField_injective
    exact congrFun (congrArg Prod.snd he) (⟨v,hu⟩ : ↥(Finset.univ \ L))

/-- If every balanced cut admits a separated field-valued representation
with mixed rank at least r, all accepting rectangles have the desired
capacity. The representation is only required on accepting assignments;
therefore an additional parity guard is allowed. -/
def HasCutRepresentation (f : (V → Bool) → Bool) (m r : ℕ) : Prop :=
  ∀ L : Finset V, L.card = m →
    ∃ (T : Shore L →ₗ[F] Module.Dual F (Shore (Finset.univ \ L)))
      (g : Shore L → F) (h : Shore (Finset.univ \ L) → F) (c : F),
      r ≤ Module.finrank F (LinearMap.range T) ∧
        ∀ x, f x = true →
          g (encode L x) + h (encode (Finset.univ \ L) x) +
            T (encode L x) (encode (Finset.univ \ L) x) = c

theorem rectangle_capacity_of_cut_representation
    (f : (V → Bool) → Bool) (m r : ℕ)
    (hr : HasCutRepresentation f m r) :
    RectangleCapacity f m (2 ^ (Fintype.card V - r)) := by
  classical
  intro L hL A hA
  obtain ⟨T,g,h,c,hrank,hform⟩ := hr L hL
  let U : Finset V := Finset.univ \ L
  let AL := A.image (encode L)
  let AR := A.image (encode U)
  have hrect : ∀ a ∈ AL, ∀ b ∈ AR, g a + h b + T a b = c := by
    intro a ha b hb
    obtain ⟨z,hz,rfl⟩ := Finset.mem_image.mp ha
    obtain ⟨x,hx,rfl⟩ := Finset.mem_image.mp hb
    have he := hform (hybrid L z x) (hA z hz x hx)
    rw [encode_hybrid_left, encode_hybrid_right] at he
    exact he
  have hc : A.card ≤ AL.card * AR.card := by
    have hi : A.card ≤ (AL.product AR).card := by
      apply Finset.card_le_card_of_injOn
        (fun x : V → Bool => (encode L x, encode U x))
      · intro x hx
        exact Finset.mem_product.mpr
          ⟨Finset.mem_image.mpr ⟨x,hx,rfl⟩, Finset.mem_image.mpr ⟨x,hx,rfl⟩⟩
      · intro x _ y _ he
        exact encode_pair_injective L he
    exact hi.trans (le_of_eq (Finset.card_product AL AR))
  have hrk := bilinear_rectangle_card_le T g h c AL AR hrect
  have hdim : Module.finrank F (Shore L) + Module.finrank F (Shore U) =
      Fintype.card V := by
    simp only [Shore, Module.finrank_pi, Fintype.card_coe]
    dsimp only [U]
    rw [Finset.card_sdiff_of_subset (Finset.subset_univ L), Finset.card_univ]
    have hl := Finset.card_le_card (Finset.subset_univ L)
    rw [Finset.card_univ] at hl
    omega
  calc
    A.card ≤ AL.card * AR.card := hc
    _ ≤ 2 ^ (Module.finrank F (Shore L) + Module.finrank F (Shore U) -
        Module.finrank F (LinearMap.range T)) := hrk
    _ = 2 ^ (Fintype.card V - Module.finrank F (LinearMap.range T)) := by rw [hdim]
    _ ≤ _ := by gcongr <;> omega

/-- Combines the signed exception count with the mixed-rank rectangle
theorem. All premises are explicit: no expander family or acceptance-density
lower bound is assumed silently. -/
theorem mixed_rank_state_lower_bound [Fintype S]
    (P : Program V S) (f : (V → Bool) → Bool)
    (hcomp : Computes P f) (hiso : Isolated f)
    (h : ℕ) (hq : SyntacticQuota P 1 h) (m r : ℕ)
    (hm : m ≤ Fintype.card V) (hr : HasCutRepresentation f m r) :
    (acceptedInputs f).card ≤ Fintype.card S *
      (signedVolume (Fintype.card V - m) h * signedVolume m h *
        2 ^ (Fintype.card V-r)) :=
  positive_exception_state_lower_bound P f hcomp hiso h hq m _ hm
    (rectangle_capacity_of_cut_representation f m r hr)

end AssignmentBridge

end BranchingProgramCore.QuadraticRectangle
