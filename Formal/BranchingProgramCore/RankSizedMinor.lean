import PivotRank

open scoped BigOperators

/-! Coordinate rank extraction. A rank hypothesis alone supplies the
rank-sized row and column sets needed by the weighted mask bound. -/
namespace BranchingProgramCore.QuadraticRectangle

open BranchingProgramCore.StructuralPaths
open BranchingProgramCore.ComplementaryRank

set_option autoImplicit false

variable {V : Type*} [Fintype V] [DecidableEq V]

theorem shoreEmbed_single (I L : Finset V) (hi : I ⊆ L) (i : ↥I) :
    shoreEmbed I L (Pi.single i (1 : F)) =
      Pi.single (⟨i.val,hi i.property⟩ : ↥L) (1 : F) := by
  funext v
  by_cases he : v.val = i.val
  · have hv : (v : V) ∈ I := he ▸ i.property
    have h1 : (⟨v.val,hv⟩ : ↥I) = i := Subtype.ext he
    have h2 : v = (⟨i.val,hi i.property⟩ : ↥L) := Subtype.ext he
    change (if h : (v : V) ∈ I then (Pi.single i (1 : F) : Shore I) ⟨v.val,h⟩ else (0 : F)) = _
    rw [dif_pos hv,h1,h2]
    simp
  · have h2 : v ≠ (⟨i.val,hi i.property⟩ : ↥L) := fun h => he (congrArg Subtype.val h)
    by_cases hv : (v : V) ∈ I
    · have h1 : (⟨v.val,hv⟩ : ↥I) ≠ i := fun h => he (congrArg Subtype.val h)
      change (if h : (v : V) ∈ I then (Pi.single i (1 : F) : Shore I) ⟨v.val,h⟩ else (0 : F)) = _
      rw [dif_pos hv]
      simp [Pi.single_apply,Subtype.ext_iff,he,Ne.symm he]
    · change (if h : (v : V) ∈ I then (Pi.single i (1 : F) : Shore I) ⟨v.val,h⟩ else (0 : F)) = _
      rw [dif_neg hv]
      simp [Pi.single_apply,Subtype.ext_iff,he,Ne.symm he]

/-- The images of a subset of the standard coordinate basis span the
whole image, with exactly rank many selected coordinates. -/
theorem exists_coordinate_image_basis {Z : Type*} [AddCommGroup Z] [Module F Z]
    (L : Finset V) (f : Shore L →ₗ[F] Z) :
    ∃ I : Finset V, I ⊆ L ∧
      I.card = Module.finrank F (LinearMap.range f) ∧
      LinearMap.range (f.comp (shoreEmbed I L)) = LinearMap.range f := by
  classical
  let b := Pi.basisFun F (↥L)
  let v : ↥L → Z := fun i => f (b i)
  have hv : Submodule.span F (Set.range v) = LinearMap.range f := by
    change Submodule.span F (Set.range ((f : Shore L → Z) ∘ b)) = LinearMap.range f
    rw [Set.range_comp, ← Submodule.map_span, b.span_eq, Submodule.map_top]
  obtain ⟨κ,a,ha,hsp,hli⟩ := exists_linearIndependent' F v
  letI : Finite κ := Finite.of_injective a ha
  letI : Fintype κ := Fintype.ofFinite κ
  let I : Finset V := Finset.univ.image (fun j : κ => (a j).val)
  have hI : I ⊆ L := by
    intro x hx
    obtain ⟨j,_,rfl⟩ := Finset.mem_image.mp hx
    exact (a j).property
  have hc : I.card = Fintype.card κ := by
    have hinj : Function.Injective (fun j : κ => (a j).val) := Subtype.val_injective.comp ha
    calc
      I.card = (Finset.univ : Finset κ).card := Finset.card_image_of_injective _ hinj
      _ = Fintype.card κ := Finset.card_univ
  have hdim := finrank_span_eq_card hli
  rw [hsp,hv] at hdim
  refine ⟨I,hI,hc.trans hdim.symm,?_⟩
  apply le_antisymm
  · intro z hz
    obtain ⟨x,hx⟩ := LinearMap.mem_range.mp hz
    exact LinearMap.mem_range.mpr ⟨shoreEmbed I L x,hx⟩
  · rw [← hv,← hsp]
    apply Submodule.span_le.mpr
    rintro _ ⟨j,rfl⟩
    let i : ↥I := ⟨(a j).val,Finset.mem_image.mpr ⟨j,Finset.mem_univ _,rfl⟩⟩
    refine LinearMap.mem_range.mpr ⟨Pi.single i 1,?_⟩
    change f (shoreEmbed I L (Pi.single i 1)) = f (b (a j))
    rw [shoreEmbed_single I L hI i]
    have he : (⟨i.val,hI i.property⟩ : ↥L) = a j := Subtype.ext rfl
    rw [he]
    simp [b]

/-- A coordinate selection of any prescribed size up to the rank
has exactly that rank. -/
theorem exists_coordinate_rank_selection {Z : Type*}
    [AddCommGroup Z] [Module F Z] [Module.Finite F Z]
    (L : Finset V) (f : Shore L →ₗ[F] Z) (r : ℕ)
    (hr : r ≤ Module.finrank F (LinearMap.range f)) :
    ∃ I : Finset V, I ⊆ L ∧ I.card = r ∧
      Module.finrank F (LinearMap.range (f.comp (shoreEmbed I L))) = r := by
  classical
  obtain ⟨J,hJ,hJc,hJr⟩ := exists_coordinate_image_basis L f
  obtain ⟨I,hIJ,hIc⟩ := Finset.exists_subset_card_eq (s := J) (by omega : r ≤ J.card)
  let g := f.comp (shoreEmbed J L)
  have hg : Module.finrank F (LinearMap.range g) = J.card := by
    change Module.finrank F (LinearMap.range (f.comp (shoreEmbed J L))) = J.card
    rw [hJr, hJc]
  have hc := (composition_rank_bounds (shoreEmbed I J) g).2.2
  have he : g.comp (shoreEmbed I J) = f.comp (shoreEmbed I L) := by
    change (f.comp (shoreEmbed J L)).comp (shoreEmbed I J) = _
    rw [LinearMap.comp_assoc,shoreEmbed_comp I J L hIJ]
  have hrI := shoreEmbed_rank I J hIJ
  have hdimJ : Module.finrank F (Shore J) = J.card := by
    simp only [Shore,Module.finrank_pi,Fintype.card_coe]
  rw [he,hg,hrI,hdimJ] at hc
  have hf := LinearMap.finrank_range_add_finrank_ker (f.comp (shoreEmbed I L))
  have hdimI : Module.finrank F (Shore I) = I.card := by
    simp only [Shore,Module.finrank_pi,Fintype.card_coe]
  rw [hdimI] at hf
  exact ⟨I,hIJ.trans hJ,hIc,by omega⟩

/-- Transposing a bilinear map preserves its rank, by reflexivity of
finite-dimensional vector spaces and the dual-map rank theorem. -/
theorem mixed_flip_rank (L R : Finset V)
    (T : Shore L →ₗ[F] Module.Dual F (Shore R)) :
    Module.finrank F (LinearMap.range T.flip) =
      Module.finrank F (LinearMap.range T) := by
  have hR : LinearMap.range T.flip = LinearMap.range T.dualMap := by
    ext φ
    constructor
    · intro hφ
      obtain ⟨y,hy⟩ := LinearMap.mem_range.mp hφ
      exact LinearMap.mem_range.mpr ⟨Module.Dual.eval F (Shore R) y,hy⟩
    · intro hφ
      obtain ⟨u,hu⟩ := LinearMap.mem_range.mp hφ
      obtain ⟨y,hy⟩ := (Module.bijective_dual_eval F (Shore R)).2 u
      refine LinearMap.mem_range.mpr ⟨y,?_⟩
      change T.dualMap (Module.Dual.eval F (Shore R) y) = φ
      rw [hy]
      exact hu
  rw [hR,LinearMap.finrank_range_dualMap_eq_finrank_range]

/-- Every rank-at-least-r mixed map admits a square rank-r coordinate
minor. No invertibility or selected-pivot hypothesis is supplied. -/
theorem exists_rank_sized_minor (L R : Finset V)
    (T : Shore L →ₗ[F] Module.Dual F (Shore R)) (r : ℕ)
    (hr : r ≤ Module.finrank F (LinearMap.range T)) :
    ∃ I J : Finset V, I ⊆ L ∧ J ⊆ R ∧ I.card = r ∧ J.card = r ∧
      Module.finrank F (LinearMap.range (selectMixed L R I J T)) = r := by
  obtain ⟨I,hI,hIc,hIr⟩ := exists_coordinate_rank_selection L T r hr
  let A := T.comp (shoreEmbed I L)
  have hAr : Module.finrank F (LinearMap.range A.flip) = r := by
    rw [mixed_flip_rank I R A]
    exact hIr
  obtain ⟨J,hJ,hJc,hJr⟩ := exists_coordinate_rank_selection R A.flip r (by omega)
  have he : (selectMixed L R I J T).flip = A.flip.comp (shoreEmbed J R) := by
    apply LinearMap.ext
    intro b
    apply LinearMap.ext
    intro a
    rfl
  rw [← he,mixed_flip_rank I J] at hJr
  exact ⟨I,J,hI,hJ,hIc,hJc,hJr⟩

/-- Once uniform cut rank and shore-volume bounds are available,
the selected-minor hypothesis of the graph theorem is automatic. -/
theorem graph_rank_implies_pivot_state_bound {S : Type*} [LinearOrder V] [Fintype S]
    (G : SimpleGraph V) (P : Program V S)
    (hcomp : Computes P (graphPredicate G)) (h : ℕ)
    (hq : SyntacticQuota P 1 h) (m r U W : ℕ)
    (hm : m ≤ Fintype.card V) (hr : r ≤ Fintype.card V)
    (hcut : ∀ L : Finset V, L.card = m →
      r ≤ Module.finrank F (LinearMap.range
        (mixedMap (coefficientBilinear (graphCoefficient G)) L)))
    (hvol : ∀ L : Finset V, L.card = m → ∀ I J : Finset V,
      I ⊆ L → J ⊆ Finset.univ \ L → I.card = r → J.card = r →
        pivotMaskVolume (Finset.univ \ L) J h ≤ U ∧ pivotMaskVolume L I h ≤ W) :
    2^Fintype.card V ≤
      8 * (Fintype.card S * (2^(Fintype.card V-r) * U * W)) := by
  apply graph_pivot_state_bound G P hcomp h hq m r U W hm hr
  intro L hL
  obtain ⟨I,J,hI,hJ,hIc,hJc,hminor⟩ := exists_rank_sized_minor L
    (Finset.univ \ L) _ r (hcut L hL)
  obtain ⟨hU,hW⟩ := hvol L hL I J hI hJ hIc hJc
  exact ⟨I,J,hI,hJ,le_of_eq hminor.symm,hU,hW⟩

end BranchingProgramCore.QuadraticRectangle
