import MaskedQuadratic

open scoped BigOperators

/-! A selected full-rank minor yields a weighted bound on the exact
mask-rank cost. The minor's existence and uniform graph rank are explicit
premises at the graph specialization. -/
namespace BranchingProgramCore.QuadraticRectangle

open BranchingProgramCore.StructuralPaths
open BranchingProgramCore.ComplementaryRank

set_option autoImplicit false

section LinearComposition

variable {K X Y Z : Type*} [Field K]
    [AddCommGroup X] [Module K X] [Module.Finite K X]
    [AddCommGroup Y] [Module K Y] [Module.Finite K Y]
    [AddCommGroup Z] [Module K Z] [Module.Finite K Z]

/-- Composition cannot increase either rank. The lower estimate is
Sylvester's rank inequality, in additive natural-number form. -/
theorem composition_rank_bounds (f : X →ₗ[K] Y) (g : Y →ₗ[K] Z) :
    Module.finrank K (LinearMap.range (g.comp f)) ≤
      Module.finrank K (LinearMap.range f) ∧
    Module.finrank K (LinearMap.range (g.comp f)) ≤
      Module.finrank K (LinearMap.range g) ∧
    Module.finrank K (LinearMap.range g) + Module.finrank K (LinearMap.range f) ≤
      Module.finrank K (LinearMap.range (g.comp f)) + Module.finrank K Y := by
  let H := g.comp (LinearMap.range f).subtype
  have hR : LinearMap.range H = LinearMap.range (g.comp f) := by
    ext z
    constructor
    · intro hz
      obtain ⟨y,hy⟩ := LinearMap.mem_range.mp hz
      obtain ⟨x,hx⟩ := LinearMap.mem_range.mp y.property
      refine LinearMap.mem_range.mpr ⟨x,?_⟩
      change g (f x) = z
      rw [hx]
      exact hy
    · intro hz
      obtain ⟨x,hx⟩ := LinearMap.mem_range.mp hz
      exact LinearMap.mem_range.mpr ⟨⟨f x,LinearMap.mem_range_self f x⟩,hx⟩
  have hK : (LinearMap.ker H).map (LinearMap.range f).subtype ≤ LinearMap.ker g := by
    intro y hy
    obtain ⟨u,hu,rfl⟩ := Submodule.mem_map.mp hy
    exact LinearMap.mem_ker.mpr (LinearMap.mem_ker.mp hu)
  have hk := Submodule.finrank_mono hK
  rw [Submodule.finrank_map_subtype_eq] at hk
  have hH := LinearMap.finrank_range_add_finrank_ker H
  rw [hR] at hH
  have hg := LinearMap.finrank_range_add_finrank_ker g
  refine ⟨by omega, ?_, by omega⟩
  apply Submodule.finrank_mono
  intro z hz
  obtain ⟨x,hx⟩ := LinearMap.mem_range.mp hz
  exact LinearMap.mem_range.mpr ⟨f x,hx⟩

end LinearComposition

section Shores

variable {V : Type*} [Fintype V] [DecidableEq V]

/-- Coordinate inclusion by zero extension, expressed on any two finite shores. -/
def shoreEmbed (I L : Finset V) : Shore I →ₗ[F] Shore L where
  toFun a v := if hv : (v : V) ∈ I then a ⟨v,hv⟩ else 0
  map_add' a b := by
    funext v
    by_cases hv : (v : V) ∈ I <;> simp [hv]
  map_smul' c a := by
    funext v
    by_cases hv : (v : V) ∈ I <;> simp [hv]

theorem shoreEmbed_injective (I L : Finset V) (hi : I ⊆ L) :
    Function.Injective (shoreEmbed I L) := by
  intro a b he
  funext v
  have hv := congrFun he (⟨v.val, hi v.property⟩ : ↥L)
  simpa [shoreEmbed,v.property] using hv

theorem shoreEmbed_comp (I J L : Finset V) (hIJ : I ⊆ J) :
    (shoreEmbed J L).comp (shoreEmbed I J) = shoreEmbed I L := by
  apply LinearMap.ext
  intro a
  funext v
  by_cases hi : (v : V) ∈ I
  · have hj := hIJ hi
    simp [shoreEmbed,hi,hj]
  · by_cases hj : (v : V) ∈ J <;> simp [shoreEmbed,hi,hj]

private theorem shore_finrank (L : Finset V) :
    Module.finrank F (Shore L) = L.card := by
  simp only [Shore,Module.finrank_pi,Fintype.card_coe]

theorem shoreEmbed_rank (I L : Finset V) (hi : I ⊆ L) :
    Module.finrank F (LinearMap.range (shoreEmbed I L)) = I.card := by
  rw [LinearMap.finrank_range_of_inj (shoreEmbed_injective I L hi),shore_finrank]

/-- Select arbitrary rows and columns of the mixed interaction. -/
def selectMixed (L R I J : Finset V)
    (T : Shore L →ₗ[F] Module.Dual F (Shore R)) :
    Shore I →ₗ[F] Module.Dual F (Shore J) :=
  (T.comp (shoreEmbed I L)).compl₂ (shoreEmbed J R)

theorem selectMixed_apply (L R I J : Finset V)
    (T : Shore L →ₗ[F] Module.Dual F (Shore R))
    (a : Shore I) (b : Shore J) :
    selectMixed L R I J T a b = T (shoreEmbed I L a) (shoreEmbed J R b) := rfl

theorem restrictedMixed_eq_selectMixed (L R D E : Finset V)
    (T : Shore L →ₗ[F] Module.Dual F (Shore R)) :
    restrictedMixed L R D E T = selectMixed L R (L \ D) (R \ E) T := by
  apply LinearMap.ext
  intro a
  apply LinearMap.ext
  intro b
  rfl

/-- Selecting within a submatrix agrees with selecting the same coordinates
in the original matrix. -/
theorem selectMixed_nested (L R I J U W : Finset V)
    (T : Shore L →ₗ[F] Module.Dual F (Shore R))
    (hU : U ⊆ I) (hW : W ⊆ J) :
    selectMixed I J U W (selectMixed L R I J T) =
      selectMixed L R U W T := by
  apply LinearMap.ext
  intro a
  apply LinearMap.ext
  intro b
  have hl := congrArg (fun p : Shore U →ₗ[F] Shore L => p a)
    (shoreEmbed_comp U I L hU)
  have hr := congrArg (fun p : Shore W →ₗ[F] Shore R => p b)
    (shoreEmbed_comp W J R hW)
  change shoreEmbed I L (shoreEmbed U I a) = shoreEmbed U L a at hl
  change shoreEmbed J R (shoreEmbed W J b) = shoreEmbed W R b at hr
  simp only [selectMixed_apply,hl,hr]

/-- The rank loss of a selected submatrix is at most the number of
deleted rows and columns. -/
theorem selectMixed_rank_bounds (L R I J : Finset V)
    (T : Shore L →ₗ[F] Module.Dual F (Shore R)) (hi : I ⊆ L) (hj : J ⊆ R) :
    Module.finrank F (LinearMap.range (selectMixed L R I J T)) ≤
      Module.finrank F (LinearMap.range T) ∧
    Module.finrank F (LinearMap.range T) + I.card + J.card ≤
      Module.finrank F (LinearMap.range (selectMixed L R I J T)) + L.card + R.card := by
  let l := shoreEmbed I L
  let r := shoreEmbed J R
  have hL : Module.finrank F (LinearMap.range l) = I.card :=
    shoreEmbed_rank I L hi
  have hR : Module.finrank F (LinearMap.range r.dualMap) = J.card := by
    rw [LinearMap.finrank_range_dualMap_eq_finrank_range]
    exact shoreEmbed_rank J R hj
  have hp := composition_rank_bounds l T
  have hq := composition_rank_bounds (T.comp l) r.dualMap
  have he : r.dualMap.comp (T.comp l) = selectMixed L R I J T := by
    apply LinearMap.ext
    intro a
    apply LinearMap.ext
    intro b
    rfl
  rw [he,hR,Subspace.dual_finrank_eq,shore_finrank] at hq
  rw [hL,shore_finrank] at hp
  exact ⟨hq.1.trans hp.2,by omega⟩

/-- Only deleted coordinates in the selected minor can be charged.
A selected rank-r submatrix may be chosen separately for every cut. -/
theorem selected_minor_rank_loss (L R I J D E : Finset V)
    (T : Shore L →ₗ[F] Module.Dual F (Shore R))
    (hi : I ⊆ L) (hj : J ⊆ R) (r : ℕ)
    (hr : r ≤ Module.finrank F (LinearMap.range (selectMixed L R I J T))) :
    r ≤ Module.finrank F (LinearMap.range (restrictedMixed L R D E T)) +
      (D ∩ I).card + (E ∩ J).card := by
  have hUI : I \ D ⊆ I := fun _ hv => (Finset.mem_sdiff.mp hv).1
  have hWJ : J \ E ⊆ J := fun _ hv => (Finset.mem_sdiff.mp hv).1
  have hUL : I \ D ⊆ L \ D := by
    intro v hv
    obtain ⟨hvI,hvD⟩ := Finset.mem_sdiff.mp hv
    exact Finset.mem_sdiff.mpr ⟨hi hvI,hvD⟩
  have hWR : J \ E ⊆ R \ E := by
    intro v hv
    obtain ⟨hvJ,hvE⟩ := Finset.mem_sdiff.mp hv
    exact Finset.mem_sdiff.mpr ⟨hj hvJ,hvE⟩
  have h1 := (selectMixed_rank_bounds I J (I \ D) (J \ E)
    (selectMixed L R I J T) hUI hWJ).2
  rw [selectMixed_nested L R I J (I \ D) (J \ E) T hUI hWJ] at h1
  have h2 := (selectMixed_rank_bounds (L \ D) (R \ E) (I \ D) (J \ E)
    (selectMixed L R (L \ D) (R \ E) T) hUL hWR).1
  rw [selectMixed_nested L R (L \ D) (R \ E) (I \ D) (J \ E) T hUL hWR] at h2
  rw [← restrictedMixed_eq_selectMixed] at h2
  have hD := Finset.card_sdiff_add_card_inter I D
  have hE := Finset.card_sdiff_add_card_inter J E
  rw [Finset.inter_comm I D] at hD
  rw [Finset.inter_comm J E] at hE
  omega

/-- Upper bound the actual mask-rank cost by weighted pivot mask volumes.
The selected minor rank, not the whole graph rank, is used here. -/
theorem maskRankCost_le_pivot (L I J : Finset V)
    (T : Shore L →ₗ[F] Module.Dual F (Shore (Finset.univ \ L)))
    (hI : I ⊆ L) (hJ : J ⊆ Finset.univ \ L) (r h : ℕ)
    (hrn : r ≤ Fintype.card V)
    (hr : r ≤ Module.finrank F
      (LinearMap.range (selectMixed L (Finset.univ \ L) I J T))) :
    maskRankCost L T h ≤ 2^(Fintype.card V-r) *
      pivotMaskVolume (Finset.univ \ L) J h * pivotMaskVolume L I h := by
  let R : Finset V := Finset.univ \ L
  let b : ℕ := 2^(Fintype.card V-r)
  let p : Finset V → ℕ := fun E => 2^(E ∩ J).card
  let q : Finset V → ℕ := fun D => 2^(D ∩ I).card
  have hterm (D E : Finset V) :
      2^(Fintype.card V - Module.finrank F
        (LinearMap.range (restrictedMixed L R D E T))) ≤ b * p E * q D := by
    have h := selected_minor_rank_loss L R I J D E T hI hJ r hr
    calc
      _ ≤ 2^((Fintype.card V-r)+(E∩J).card+(D∩I).card) := by gcongr <;> omega
      _ = _ := by rw [pow_add,pow_add]; rfl
  calc
    maskRankCost L T h ≤ ∑ E ∈ maskBook R h, ∑ D ∈ maskBook L h, b * p E * q D := by
      unfold maskRankCost
      exact Finset.sum_le_sum (fun E _ => Finset.sum_le_sum (fun D _ => hterm D E))
    _ = ∑ E ∈ maskBook R h, (b * p E) * (∑ D ∈ maskBook L h, q D) := by
      apply Finset.sum_congr rfl
      intro E _
      exact (Finset.mul_sum _ q (b * p E)).symm
    _ = (∑ E ∈ maskBook R h, b * p E) * (∑ D ∈ maskBook L h, q D) :=
      (Finset.sum_mul _ (fun E => b * p E) _).symm
    _ = _ := congrArg (fun a : ℕ => a * (∑ D ∈ maskBook L h, q D))
      (Finset.mul_sum (maskBook R h) p b).symm

/-- State count from a selected minor on each balanced cut. The
uniform bounds on the two weighted volumes are explicit premises;
no claim of a graph existence theorem is made. -/
theorem graph_pivot_state_bound {S : Type*} [LinearOrder V] [Fintype S]
    (G : SimpleGraph V) (P : Program V S)
    (hcomp : Computes P (graphPredicate G)) (h : ℕ)
    (hq : SyntacticQuota P 1 h) (m r U W : ℕ)
    (hm : m ≤ Fintype.card V) (hr : r ≤ Fintype.card V)
    (hpiv : ∀ L : Finset V, L.card = m →
      ∃ I J : Finset V, I ⊆ L ∧ J ⊆ Finset.univ \ L ∧
        r ≤ Module.finrank F (LinearMap.range (selectMixed L (Finset.univ \ L) I J
          (mixedMap (coefficientBilinear (graphCoefficient G)) L))) ∧
        pivotMaskVolume (Finset.univ \ L) J h ≤ U ∧ pivotMaskVolume L I h ≤ W) :
    2^Fintype.card V ≤
      8 * (Fintype.card S * (2^(Fintype.card V-r) * U * W)) := by
  apply graph_masked_rank_state_bound G P hcomp h hq m _ hm
  intro L hL
  obtain ⟨I,J,hI,hJ,hminor,hU,hW⟩ := hpiv L hL
  exact (maskRankCost_le_pivot L I J _ hI hJ r h hr hminor).trans
    (Nat.mul_le_mul (Nat.mul_le_mul_left _ hU) hW)

end Shores

end BranchingProgramCore.QuadraticRectangle
