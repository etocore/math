import GraphQuadratic

open scoped BigOperators

/-! Complementary rank and weighted fiber accounting.
The kernel equivalence is valid over every field. Its finite-dimensional
rank identity specializes to a retained submatrix of an invertible minor
and the complementary submatrix of its inverse. The weighted counting
lemma is separate from any graph-specific rank or rectangle estimate. -/
namespace BranchingProgramCore.ComplementaryRank

set_option autoImplicit false

section Linear

variable {K X Y : Type*} [Field K]
  [AddCommGroup X] [Module K X] [AddCommGroup Y] [Module K Y]

/-- Restrict the input to U and quotient out the deleted output space D. -/
def retainedMap (T : X ≃ₗ[K] Y) (U : Submodule K X) (D : Submodule K Y) :
    U →ₗ[K] (Y ⧸ D) :=
  D.mkQ.comp (T.toLinearMap.comp U.subtype)

/-- The inverse map on deleted output directions, modulo retained inputs. -/
def recoveryMap (T : X ≃ₗ[K] Y) (U : Submodule K X) (D : Submodule K Y) :
    D →ₗ[K] (X ⧸ U) :=
  U.mkQ.comp (T.symm.toLinearMap.comp D.subtype)

private def toRecovery (T : X ≃ₗ[K] Y) (U : Submodule K X) (D : Submodule K Y)
    (x : LinearMap.ker (retainedMap T U D)) :
    LinearMap.ker (recoveryMap T U D) := by
  have hx := LinearMap.mem_ker.mp x.property
  change D.mkQ (T (x.val : X)) = 0 at hx
  have hd : T (x.val : X) ∈ D :=
    (Submodule.Quotient.mk_eq_zero D).mp hx
  refine ⟨⟨T (x.val : X),hd⟩,LinearMap.mem_ker.mpr ?_⟩
  change U.mkQ (T.symm (T (x.val : X))) = 0
  rw [T.symm_apply_apply]
  exact (Submodule.Quotient.mk_eq_zero U).mpr x.val.property

private def toRetained (T : X ≃ₗ[K] Y) (U : Submodule K X) (D : Submodule K Y)
    (y : LinearMap.ker (recoveryMap T U D)) :
    LinearMap.ker (retainedMap T U D) := by
  have hy := LinearMap.mem_ker.mp y.property
  change U.mkQ (T.symm (y.val : Y)) = 0 at hy
  have hu : T.symm (y.val : Y) ∈ U :=
    (Submodule.Quotient.mk_eq_zero U).mp hy
  refine ⟨⟨T.symm (y.val : Y),hu⟩,LinearMap.mem_ker.mpr ?_⟩
  change D.mkQ (T (T.symm (y.val : Y))) = 0
  rw [T.apply_symm_apply]
  exact (Submodule.Quotient.mk_eq_zero D).mpr y.val.property

/-- An isomorphism maps the retained kernel bijectively onto the
complementary inverse kernel. No dimension or cardinality premise. -/
def complementaryKernelEquiv (T : X ≃ₗ[K] Y)
    (U : Submodule K X) (D : Submodule K Y) :
    LinearMap.ker (retainedMap T U D) ≃ₗ[K]
      LinearMap.ker (recoveryMap T U D) where
  toFun := toRecovery T U D
  invFun := toRetained T U D
  left_inv x := by
    apply Subtype.ext
    apply Subtype.ext
    change T.symm (T (x.val : X)) = (x.val : X)
    exact T.symm_apply_apply _
  right_inv y := by
    apply Subtype.ext
    apply Subtype.ext
    change T (T.symm (y.val : Y)) = (y.val : Y)
    exact T.apply_symm_apply _
  map_add' x y := by
    apply Subtype.ext
    apply Subtype.ext
    change T ((x.val : X) + (y.val : X)) = T (x.val : X) + T (y.val : X)
    exact T.map_add _ _
  map_smul' c x := by
    apply Subtype.ext
    apply Subtype.ext
    change T (c • (x.val : X)) = c • T (x.val : X)
    exact T.map_smul _ _

variable [Module.Finite K X] [Module.Finite K Y]

/-- Complementary rank identity in an additive, nontruncating form. -/
theorem complementary_rank_identity (T : X ≃ₗ[K] Y)
    (U : Submodule K X) (D : Submodule K Y) :
    Module.finrank K (LinearMap.range (retainedMap T U D)) +
      Module.finrank K D + Module.finrank K (X ⧸ U) =
    Module.finrank K X +
      Module.finrank K (LinearMap.range (recoveryMap T U D)) := by
  have hk := (complementaryKernelEquiv T U D).finrank_eq
  have h₁ := LinearMap.finrank_range_add_finrank_ker (retainedMap T U D)
  have h₂ := LinearMap.finrank_range_add_finrank_ker (recoveryMap T U D)
  have h₃ := Submodule.finrank_quotient_add_finrank U
  omega

/-- Discarding the inverse credit gives the usual deletion-rank budget. -/
theorem complementary_rank_loss_le (T : X ≃ₗ[K] Y)
    (U : Submodule K X) (D : Submodule K Y) :
    Module.finrank K X ≤
      Module.finrank K (LinearMap.range (retainedMap T U D)) +
      Module.finrank K D + Module.finrank K (X ⧸ U) := by
  have he := complementary_rank_identity T U D
  omega

end Linear

section Counting

variable {A B C V : Type*}

/-- Sum the actual bounds on individual fibers, not their largest bound. -/
theorem card_le_weighted_fibers [DecidableEq B]
    (X : Finset A) (Y : Finset B) (g : A → B) (w : B → ℕ)
    (hmap : ∀ x ∈ X, g x ∈ Y)
    (hfiber : ∀ y ∈ Y, (X.filter (fun x => g x = y)).card ≤ w y) :
    X.card ≤ ∑ y ∈ Y, w y := by
  classical
  have hcover : X ⊆ Y.biUnion (fun y => X.filter (fun x => g x = y)) := by
    intro x hx
    exact Finset.mem_biUnion.mpr ⟨g x,hmap x hx,Finset.mem_filter.mpr ⟨hx,rfl⟩⟩
  calc
    X.card ≤ (Y.biUnion (fun y => X.filter (fun x => g x = y))).card :=
      Finset.card_le_card hcover
    _ ≤ ∑ y ∈ Y, (X.filter (fun x => g x = y)).card := Finset.card_biUnion_le
    _ ≤ _ := Finset.sum_le_sum hfiber

/-- Product of shore-wise weighted costs. The actual fiber premise remains
explicit, so a rank bound cannot silently substitute for it. -/
theorem card_le_product_weighted_fibers [DecidableEq B] [DecidableEq C]
    (X : Finset A) (Y : Finset B) (Z : Finset C) (g : A → B × C)
    (p : B → ℕ) (q : C → ℕ) (R : ℕ)
    (hmap : ∀ x ∈ X, g x ∈ Y.product Z)
    (hfiber : ∀ y ∈ Y, ∀ z ∈ Z,
      (X.filter (fun x => g x = (y,z))).card ≤ R * p y * q z) :
    X.card ≤ R * (∑ y ∈ Y, p y) * (∑ z ∈ Z, q z) := by
  classical
  have hb := card_le_weighted_fibers X (Y.product Z) g
    (fun c => R * p c.1 * q c.2) hmap
    (fun c hc => hfiber c.1 (Finset.mem_product.mp hc).1
      c.2 (Finset.mem_product.mp hc).2)
  calc
    X.card ≤ ∑ c ∈ Y.product Z, R * p c.1 * q c.2 := hb
    _ = ∑ y ∈ Y, ∑ z ∈ Z, R * p y * q z :=
      Finset.sum_product Y Z (fun c : B × C => R * p c.1 * q c.2)
    _ = ∑ y ∈ Y, (R * p y) * (∑ z ∈ Z, q z) := by
      apply Finset.sum_congr rfl
      intro y _
      exact (Finset.mul_sum Z q (R * p y)).symm
    _ = (∑ y ∈ Y, R * p y) * (∑ z ∈ Z, q z) :=
      (Finset.sum_mul Y (fun y => R * p y) (∑ z ∈ Z, q z)).symm
    _ = _ := congrArg (fun a : ℕ => a * (∑ z ∈ Z, q z))
      (Finset.mul_sum Y p R).symm

variable [DecidableEq V]

/-- Admissible mask sets on a shore. -/
def maskBook (U : Finset V) (h : ℕ) : Finset (Finset V) :=
  U.powerset.filter (fun M => M.card ≤ h)

/-- Charge a factor of two only on marked pivot directions. -/
def pivotMaskVolume (U I : Finset V) (h : ℕ) : ℕ :=
  ∑ M ∈ maskBook U h, 2 ^ (M ∩ I).card

theorem mem_maskBook (U M : Finset V) (h : ℕ) :
    M ∈ maskBook U h ↔ M ⊆ U ∧ M.card ≤ h := by
  simp [maskBook,Finset.mem_powerset]

/-- Marking fewer coordinates never increases the aggregate weight. -/
theorem pivotMaskVolume_mono (U I J : Finset V) (h : ℕ) (hij : I ⊆ J) :
    pivotMaskVolume U I h ≤ pivotMaskVolume U J h := by
  unfold pivotMaskVolume
  apply Finset.sum_le_sum
  intro M _
  have hi : M ∩ I ⊆ M ∩ J := by
    intro v hv
    exact Finset.mem_inter.mpr ⟨(Finset.mem_inter.mp hv).1,hij (Finset.mem_inter.mp hv).2⟩
  have hc := Finset.card_le_card hi
  gcongr <;> omega

/-- The rank-weighted counting stage, with the needed per-mask capacity
explicit. It is not yet the assertion that arbitrary graph programs
satisfy that capacity. -/
theorem card_le_pivot_mask_fibers (X : Finset A)
    (U L I J : Finset V) (h R : ℕ) (g : A → Finset V × Finset V)
    (hmap : ∀ x ∈ X, g x ∈ (maskBook U h).product (maskBook L h))
    (hcap : ∀ M ∈ maskBook U h, ∀ N ∈ maskBook L h,
      (X.filter (fun x => g x = (M,N))).card ≤
        R * 2 ^ (M ∩ I).card * 2 ^ (N ∩ J).card) :
    X.card ≤ R * pivotMaskVolume U I h * pivotMaskVolume L J h :=
  card_le_product_weighted_fibers X (maskBook U h) (maskBook L h) g
    (fun M => 2 ^ (M ∩ I).card) (fun N => 2 ^ (N ∩ J).card) R hmap hcap

end Counting

end BranchingProgramCore.ComplementaryRank
