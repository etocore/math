import WeightedVolume

open scoped BigOperators

/-! Sparse row support turns a graph's centered zero-edge mixing inequality
into a binary cut-rank bound. The centered mixing inequality is an explicit
graph premise, not a claim about existence of Ramanujan families. -/
namespace BranchingProgramCore.QuadraticRectangle

open BranchingProgramCore.StructuralPaths

set_option autoImplicit false

variable {V : Type*} [Fintype V] [DecidableEq V]

theorem extendShore_single (L : Finset V) (i : ↥L) :
    extendShore L (Pi.single i (1 : F)) = (Pi.single i.val 1 : V → F) := by
  funext v
  change (if hv : v ∈ L then (Pi.single i (1 : F) : Shore L) ⟨v,hv⟩ else (0 : F)) =
    (Pi.single i.val (1 : F) : V → F) v
  by_cases he : v = i.val
  · subst v
    rw [dif_pos i.property]
    simp
  · by_cases hv : v ∈ L
    · rw [dif_pos hv]
      simp [Pi.single_apply,Subtype.ext_iff,he,Ne.symm he]
    · rw [dif_neg hv]
      simp [Pi.single_apply,he,Ne.symm he]

theorem coefficientBilinear_single (A : V → V → F) (u v : V) :
    coefficientBilinear A (Pi.single u (1 : F)) (Pi.single v (1 : F)) =
      A u v := by
  classical
  rw [coefficientBilinear_apply]
  rw [Finset.sum_eq_single u]
  · rw [Finset.sum_eq_single v]
    · simp
    · intro j _ hj
      simp [Pi.single_apply,hj,Ne.symm hj]
    · simp
  · intro i _ hi
    apply Finset.sum_eq_zero
    intro j _
    simp [Pi.single_apply,hi,Ne.symm hi]
  · simp

/-- The mixed coefficient on two complementary coordinate axes is one
exactly on graph edges, with no double-counting in characteristic two. -/
theorem graph_mixed_single_values [LinearOrder V] (G : SimpleGraph V)
    (L : Finset V) (i : ↥L) (j : ↥(Finset.univ \ L)) :
    (G.Adj i.val j.val →
      mixedMap (coefficientBilinear (graphCoefficient G)) L
        (Pi.single i (1 : F)) (Pi.single j (1 : F)) = 1) ∧
    (¬ G.Adj i.val j.val →
      mixedMap (coefficientBilinear (graphCoefficient G)) L
        (Pi.single i (1 : F)) (Pi.single j (1 : F)) = 0) := by
  classical
  have hne : i.val ≠ j.val := by
    intro he
    exact (Finset.mem_sdiff.mp j.property).2 (he ▸ i.property)
  simp only [mixedMap_apply,extendShore_single,coefficientBilinear_single]
  constructor
  · intro ha
    rcases lt_or_gt_of_ne hne with hij | hji
    · simp [graphCoefficient,ha,ha.symm,hij,not_lt_of_ge hij.le]
    · simp [graphCoefficient,ha,ha.symm,hji,not_lt_of_ge hji.le]
  · intro ha
    have hb : ¬ G.Adj j.val i.val := fun h => ha h.symm
    simp [graphCoefficient,ha,hb]

noncomputable def adjacentIn (G : SimpleGraph V) (u : V) (R : Finset V) :
    Finset V := by
  classical
  exact R.filter (G.Adj u)

theorem mem_adjacentIn (G : SimpleGraph V) (u v : V) (R : Finset V) :
    v ∈ adjacentIn G u R ↔ v ∈ R ∧ G.Adj u v := by
  classical
  simp [adjacentIn]

noncomputable def crossNeighbors (G : SimpleGraph V) (L R : Finset V) :
    Finset V := by
  classical
  exact L.biUnion (fun u => adjacentIn G u R)

theorem mem_crossNeighbors (G : SimpleGraph V) (L R : Finset V) (v : V) :
    v ∈ crossNeighbors G L R ↔ v ∈ R ∧ ∃ u ∈ L, G.Adj u v := by
  classical
  unfold crossNeighbors
  constructor
  · intro hv
    obtain ⟨u,hu,ha⟩ := Finset.mem_biUnion.mp hv
    obtain ⟨hr,he⟩ := (mem_adjacentIn G u v R).mp ha
    exact ⟨hr,u,hu,he⟩
  · rintro ⟨hr,u,hu,he⟩
    exact Finset.mem_biUnion.mpr ⟨u,hu,(mem_adjacentIn G u v R).mpr ⟨hr,he⟩⟩

/-- A coordinate image basis of the cut matrix covers every nonzero
column. In particular, a rank-r cut of maximum degree d has at most dr
nonzero columns. -/
theorem crossNeighbors_card_le_rank [LinearOrder V] (G : SimpleGraph V)
    (L : Finset V) (d : ℕ)
    (hdeg : ∀ u : V, (adjacentIn G u Finset.univ).card ≤ d) :
    (crossNeighbors G L (Finset.univ \ L)).card ≤
      d * Module.finrank F (LinearMap.range
        (mixedMap (coefficientBilinear (graphCoefficient G)) L)) := by
  classical
  let R : Finset V := Finset.univ \ L
  let T := mixedMap (coefficientBilinear (graphCoefficient G)) L
  obtain ⟨I,hI,hIc,hIr⟩ := exists_coordinate_image_basis L T
  have hsub : crossNeighbors G L R ⊆ crossNeighbors G I R := by
    intro v hv
    obtain ⟨hvR,u,hu,ha⟩ := (mem_crossNeighbors G L R v).mp hv
    by_contra hnot
    let j : ↥R := ⟨v,hvR⟩
    let i : ↥L := ⟨u,hu⟩
    let H : Shore I →ₗ[F] F := (T.flip (Pi.single j (1 : F))).comp (shoreEmbed I L)
    have hH : H = 0 := by
      apply (Pi.basisFun F (↥I)).ext
      intro a
      rw [Pi.basisFun_apply]
      change T (shoreEmbed I L (Pi.single a (1 : F))) (Pi.single j (1 : F)) = 0
      rw [shoreEmbed_single I L hI a]
      have hna : ¬ G.Adj a.val v := by
        intro h
        exact hnot ((mem_crossNeighbors G I R v).mpr ⟨hvR,a.val,a.property,h⟩)
      exact (graph_mixed_single_values G L ⟨a.val,hI a.property⟩ j).2 hna
    have himage : T (Pi.single i (1 : F)) ∈ LinearMap.range (T.comp (shoreEmbed I L)) := by
      rw [hIr]
      exact LinearMap.mem_range_self T _
    obtain ⟨a,he⟩ := LinearMap.mem_range.mp himage
    have hev := congrArg (fun φ : Module.Dual F (Shore R) => φ (Pi.single j (1 : F))) he
    change H a = T (Pi.single i (1 : F)) (Pi.single j (1 : F)) at hev
    rw [hH] at hev
    have hzero : (0 : F) = T (Pi.single i (1 : F)) (Pi.single j (1 : F)) := hev
    have hone := (graph_mixed_single_values G L i j).1 ha
    exact zero_ne_one (hzero.trans hone)
  have hcard : (crossNeighbors G I R).card ≤ d * I.card := by
    calc
      _ ≤ ∑ u ∈ I, (adjacentIn G u R).card := Finset.card_biUnion_le
      _ ≤ ∑ _u ∈ I, d := by
        apply Finset.sum_le_sum
        intro u _
        have h : adjacentIn G u R ⊆ adjacentIn G u Finset.univ := by
          intro v hv
          exact (mem_adjacentIn G u v _).mpr
            ⟨Finset.mem_univ _,((mem_adjacentIn G u v R).mp hv).2⟩
        exact (Finset.card_le_card h).trans (hdeg u)
      _ = _ := by simp [Nat.mul_comm]
  exact (Finset.card_le_card hsub).trans (by rw [← hIc]; exact hcard)

/-- Squared centered expander mixing at d=6, lambda²<=20, restricted to
pairs of vertex sets with no edges between them. This is an explicit
arithmetic expansion premise. -/
def DegreeSixZeroMixing (G : SimpleGraph V) : Prop :=
  ∀ A B : Finset V, (∀ u ∈ A, ∀ v ∈ B, ¬ G.Adj u v) →
    36*A.card*B.card ≤
      20*(Fintype.card V-A.card)*(Fintype.card V-B.card)

/-- On a balanced cut of n=21000t, the centered zero-edge inequality
forces at least 3000t nonzero columns, hence rank at least 500t. -/
theorem degree_six_cut_rank [LinearOrder V] (G : SimpleGraph V)
    (t : ℕ) (hn : Fintype.card V = 21000*t)
    (hdeg : ∀ u : V, (adjacentIn G u Finset.univ).card ≤ 6)
    (hmix : DegreeSixZeroMixing G)
    (L : Finset V) (hL : L.card = 10500*t) :
    500*t ≤ Module.finrank F (LinearMap.range
      (mixedMap (coefficientBilinear (graphCoefficient G)) L)) := by
  classical
  by_cases ht : t = 0
  · simp [ht]
  let R : Finset V := Finset.univ \ L
  let N := crossNeighbors G L R
  let B := R \ N
  have hR : R.card = 10500*t := by
    dsimp only [R]
    rw [Finset.card_sdiff_of_subset (Finset.subset_univ L),Finset.card_univ,hn,hL]
    omega
  have hNR : N ⊆ R := fun v hv => ((mem_crossNeighbors G L R v).mp hv).1
  have hBcard : B.card + N.card = R.card := Finset.card_sdiff_add_card_eq_card hNR
  have hno : ∀ u ∈ L, ∀ v ∈ B, ¬ G.Adj u v := by
    intro u hu v hv he
    obtain ⟨hvR,hvN⟩ := Finset.mem_sdiff.mp hv
    exact hvN ((mem_crossNeighbors G L R v).mpr ⟨hvR,u,hu,he⟩)
  have hmix' := hmix L B hno
  rw [hn,hL,show 21000*t-10500*t=10500*t by omega] at hmix'
  have hc : (10500*t)*(36*B.card) ≤ (10500*t)*(20*(21000*t-B.card)) := by
    calc
      _ = 36*(10500*t)*B.card := by ac_rfl
      _ ≤ 20*(10500*t)*(21000*t-B.card) := hmix'
      _ = _ := by ac_rfl
  have hcancel : 36*B.card ≤ 20*(21000*t-B.card) := by
    by_contra! hbad
    exact (not_lt_of_ge hc) (Nat.mul_lt_mul_of_pos_left hbad (by omega))
  have hrank := crossNeighbors_card_le_rank G L 6 hdeg
  change N.card ≤ 6 * Module.finrank F (LinearMap.range
    (mixedMap (coefficientBilinear (graphCoefficient G)) L)) at hrank
  omega

/-- Complete finite state lower bound from an explicit graph expansion
condition and degree cap. No cut-rank or minor-existence premise remains.
The implication from spectral Ramanujan bounds to DegreeSixZeroMixing and
the construction of infinite families are separate. -/
theorem degree_six_zero_mixing_block_bound {S : Type*}
    [LinearOrder V] [Fintype S] (G : SimpleGraph V) (P : Program V S)
    (hcomp : Computes P (graphPredicate G)) (t h : ℕ)
    (hn : Fintype.card V = 21000*t) (hh : h ≤ 21*t)
    (hq : SyntacticQuota P 1 h)
    (hdeg : ∀ u : V, (adjacentIn G u Finset.univ).card ≤ 6)
    (hmix : DegreeSixZeroMixing G) :
    2^(60*t) ≤ 8*Fintype.card S :=
  degree_six_rank_conditional_block_bound G P hcomp t h hn hh hq
    (degree_six_cut_rank G t hn hdeg hmix)

end BranchingProgramCore.QuadraticRectangle
