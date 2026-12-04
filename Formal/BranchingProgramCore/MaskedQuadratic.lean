import ComplementaryRank
import QuadraticDensity

open scoped BigOperators

/-! Mask-sensitive quadratic rectangle capacity.
The cost of the signed answers cancels against the dimension of the
remaining rectangle. No existence theorem for an expander or for a
selected pivot minor is hidden in the definitions below. -/
namespace BranchingProgramCore.QuadraticRectangle

open BranchingProgramCore.StructuralPaths
open BranchingProgramCore.ComplementaryRank

set_option autoImplicit false

variable {V S : Type*} [Fintype V] [DecidableEq V]

/-- Zero-extend the coordinates of a shore that have not been fixed. -/
def extendWithin (L D : Finset V) : Shore (L \ D) →ₗ[F] Shore L where
  toFun a v := if hv : (v : V) ∈ L \ D then a ⟨v,hv⟩ else 0
  map_add' a b := by
    funext v
    by_cases hd : (v : V) ∈ D <;> simp [Finset.mem_sdiff,v.property,hd]
  map_smul' c a := by
    funext v
    by_cases hd : (v : V) ∈ D <;> simp [Finset.mem_sdiff,v.property,hd]

def fixedOffset (L D : Finset V) (x₀ : V → Bool) : Shore L :=
  fun v => if (v : V) ∈ D then bitField (x₀ v) else 0

/-- An affine reconstruction of the shore from its free coordinates. -/
theorem reconstruct_shore (L D : Finset V) (x₀ x : V → Bool)
    (hfix : ∀ v ∈ D, x v = x₀ v) :
    extendWithin L D (encode (L \ D) x) + fixedOffset L D x₀ = encode L x := by
  funext v
  by_cases hd : (v : V) ∈ D
  · have hn : (v : V) ∉ L \ D := by
      intro hm
      exact (Finset.mem_sdiff.mp hm).2 hd
    simp [extendWithin, fixedOffset, encode, hd, hn, hfix v hd]
  · have hm : (v : V) ∈ L \ D := Finset.mem_sdiff.mpr ⟨v.property,hd⟩
    simp [extendWithin, fixedOffset, encode, hd, hm]

/-- The mixed interaction after fixing D on the left and E on the right. -/
def restrictedMixed (L R D E : Finset V)
    (T : Shore L →ₗ[F] Module.Dual F (Shore R)) :
    Shore (L \ D) →ₗ[F] Module.Dual F (Shore (R \ E)) :=
  (T.comp (extendWithin L D)).compl₂ (extendWithin R E)

theorem restrictedMixed_apply (L R D E : Finset V)
    (T : Shore L →ₗ[F] Module.Dual F (Shore R))
    (a : Shore (L \ D)) (b : Shore (R \ E)) :
    restrictedMixed L R D E T a b =
      T (extendWithin L D a) (extendWithin R E b) := by
  rfl

/-- The two fixed-coordinate offsets contribute only shore-local terms.
Thus the free rectangle is governed by the retained mixed matrix. -/
theorem fixed_coordinate_rectangle_bound
    (f : (V → Bool) → Bool) (L D E : Finset V)
    (T : Shore L →ₗ[F] Module.Dual F (Shore (Finset.univ \ L)))
    (g : Shore L → F) (k : Shore (Finset.univ \ L) → F) (c : F)
    (hform : ∀ x, f x = true →
      g (encode L x) + k (encode (Finset.univ \ L) x) +
        T (encode L x) (encode (Finset.univ \ L) x) = c)
    (A : Finset (V → Bool))
    (hrect : ∀ z ∈ A, ∀ x ∈ A, f (hybrid L z x) = true)
    (hD : ∀ z ∈ A, ∀ x ∈ A, ∀ v ∈ D, z v = x v)
    (hE : ∀ z ∈ A, ∀ x ∈ A, ∀ v ∈ E, z v = x v) :
    A.card ≤ 2 ^ ((L \ D).card + ((Finset.univ \ L) \ E).card -
      Module.finrank F (LinearMap.range (restrictedMixed L (Finset.univ \ L) D E T))) := by
  classical
  by_cases hn : A.Nonempty
  · obtain ⟨x₀,h₀⟩ := hn
    let R : Finset V := Finset.univ \ L
    let AL := A.image (encode (L \ D))
    let AR := A.image (encode (R \ E))
    let l₀ := fixedOffset L D x₀
    let r₀ := fixedOffset R E x₀
    let el := extendWithin L D
    let er := extendWithin R E
    let g' : Shore (L \ D) → F := fun a => g (el a + l₀) + T (el a) r₀
    let k' : Shore (R \ E) → F := fun b =>
      k (er b + r₀) + T l₀ (er b) + T l₀ r₀
    let T' := restrictedMixed L R D E T
    have hl (x : V → Bool) (hx : x ∈ A) :
        el (encode (L \ D) x) + l₀ = encode L x :=
      reconstruct_shore L D x₀ x (hD x hx x₀ h₀)
    have hr (x : V → Bool) (hx : x ∈ A) :
        er (encode (R \ E) x) + r₀ = encode R x :=
      reconstruct_shore R E x₀ x (hE x hx x₀ h₀)
    have hconstant : ∀ a ∈ AL, ∀ b ∈ AR, g' a + k' b + T' a b = c := by
      intro a ha b hb
      obtain ⟨z,hz,rfl⟩ := Finset.mem_image.mp ha
      obtain ⟨x,hx,rfl⟩ := Finset.mem_image.mp hb
      have he := hform (hybrid L z x) (hrect z hz x hx)
      rw [encode_hybrid_left,encode_hybrid_right] at he
      change g (encode L z) + k (encode R x) + T (encode L z) (encode R x) = c at he
      rw [← hl z hz, ← hr x hx] at he
      calc
        _ = g (el (encode (L \ D) z) + l₀) +
            k (er (encode (R \ E) x) + r₀) +
            T (el (encode (L \ D) z) + l₀) (er (encode (R \ E) x) + r₀) := by
          dsimp only [g',k',T']
          rw [restrictedMixed_apply]
          change _ + _ + T (el (encode (L \ D) z)) (er (encode (R \ E) x)) = _
          simp only [map_add,LinearMap.add_apply]
          abel
        _ = c := he
    have hinj : A.card ≤ (AL.product AR).card := by
      apply Finset.card_le_card_of_injOn
        (fun x : V → Bool => (encode (L \ D) x,encode (R \ E) x))
      · intro x hx
        exact Finset.mem_product.mpr
          ⟨Finset.mem_image.mpr ⟨x,hx,rfl⟩,Finset.mem_image.mpr ⟨x,hx,rfl⟩⟩
      · intro x hx y hy he
        have hl' := congrArg (fun a => el a + l₀) (congrArg Prod.fst he)
        have hr' := congrArg (fun b => er b + r₀) (congrArg Prod.snd he)
        change el (encode (L \ D) x) + l₀ = el (encode (L \ D) y) + l₀ at hl'
        change er (encode (R \ E) x) + r₀ = er (encode (R \ E) y) + r₀ at hr'
        rw [hl x hx,hl y hy] at hl'
        rw [hr x hx,hr y hy] at hr'
        exact encode_pair_injective L (Prod.ext hl' hr')
    have hcap := bilinear_rectangle_card_le T' g' k' c AL AR hconstant
    calc
      A.card ≤ (AL.product AR).card := hinj
      _ = AL.card * AR.card := Finset.card_product AL AR
      _ ≤ _ := by
        simpa only [Shore,Module.finrank_pi,Fintype.card_coe] using hcap
  · rw [Finset.not_nonempty_iff_eq_empty.mp hn]
    simp

/-- Fixed masks need not have fixed answers. Partition on their signed
answers; summing those fibers cancels exactly the dimension lost by
fixing the masks. -/
theorem fixed_mask_family_bound
    (f : (V → Bool) → Bool) (L D E : Finset V)
    (hDsub : D ⊆ L) (hEsub : E ⊆ Finset.univ \ L)
    (T : Shore L →ₗ[F] Module.Dual F (Shore (Finset.univ \ L)))
    (g : Shore L → F) (k : Shore (Finset.univ \ L) → F) (c : F)
    (hform : ∀ x, f x = true →
      g (encode L x) + k (encode (Finset.univ \ L) x) +
        T (encode L x) (encode (Finset.univ \ L) x) = c)
    (A : Finset (V → Bool))
    (hhyb : ∀ z ∈ A, ∀ x ∈ A,
      (∀ v ∈ D, z v = x v) → (∀ v ∈ E, z v = x v) →
        f (hybrid L z x) = true) :
    A.card ≤ 2 ^ (Fintype.card V -
      Module.finrank F (LinearMap.range (restrictedMixed L (Finset.univ \ L) D E T))) := by
  classical
  let R : Finset V := Finset.univ \ L
  let q := Module.finrank F (LinearMap.range (restrictedMixed L R D E T))
  let C := (L \ D).card + (R \ E).card
  let code : (V → Bool) → Finset V × Finset V := fun x =>
    ((probeCode D x).2,(probeCode E x).2)
  let Y := D.powerset.product E.powerset
  have hmap : ∀ x ∈ A, code x ∈ Y := by
    intro x _
    exact Finset.mem_product.mpr ⟨Finset.mem_powerset.mpr (Finset.filter_subset _ _),
      Finset.mem_powerset.mpr (Finset.filter_subset _ _)⟩
  have hagree (z x : V → Bool) (he : code z = code x) :
      (∀ v ∈ D, z v = x v) ∧ (∀ v ∈ E, z v = x v) := by
    have hdval : (probeCode D z).2 = (probeCode D x).2 :=
      congrArg (fun p : Finset V × Finset V => p.1) he
    have heval : (probeCode E z).2 = (probeCode E x).2 :=
      congrArg (fun p : Finset V × Finset V => p.2) he
    have hd : probeCode D z = probeCode D x := Prod.ext rfl hdval
    have he' : probeCode E z = probeCode E x := Prod.ext rfl heval
    exact ⟨(probeCode_agree _ _ _ _ hd).2,(probeCode_agree _ _ _ _ he').2⟩
  have hfiber : ∀ y ∈ Y, (A.filter (fun x => code x = y)).card ≤ 2^(C-q) := by
    intro y _
    let B := A.filter (fun x => code x = y)
    have hB (z x : V → Bool) (hz : z ∈ B) (hx : x ∈ B) :
        (∀ v ∈ D, z v = x v) ∧ (∀ v ∈ E, z v = x v) :=
      hagree z x ((Finset.mem_filter.mp hz).2.trans (Finset.mem_filter.mp hx).2.symm)
    exact fixed_coordinate_rectangle_bound f L D E T g k c hform B
      (fun z hz x hx => hhyb z (Finset.mem_filter.mp hz).1 x
        (Finset.mem_filter.mp hx).1 (hB z x hz hx).1 (hB z x hz hx).2)
      (fun z hz x hx => (hB z x hz hx).1)
      (fun z hz x hx => (hB z x hz hx).2)
  have hcount := card_le_fiber_bound A Y code (2^(C-q)) hmap hfiber
  have hY : Y.card = 2^D.card * 2^E.card := by
    calc
      Y.card = D.powerset.card * E.powerset.card := Finset.card_product _ _
      _ = _ := by rw [Finset.card_powerset,Finset.card_powerset]
  have hR : R.card = Fintype.card V - L.card := by
    dsimp only [R]
    rw [Finset.card_sdiff_of_subset (Finset.subset_univ L),Finset.card_univ]
  have hL := Finset.card_le_card (Finset.subset_univ L)
  rw [Finset.card_univ] at hL
  have hDl := Finset.card_le_card hDsub
  have hEr : E.card ≤ R.card := Finset.card_le_card hEsub
  have hC : C + D.card + E.card = Fintype.card V := by
    dsimp only [C]
    rw [Finset.card_sdiff_of_subset hDsub,Finset.card_sdiff_of_subset hEsub]
    change (L.card - D.card) + (R.card - E.card) + D.card + E.card = Fintype.card V
    rw [hR] at hEr ⊢
    omega
  have hq := LinearMap.finrank_range_add_finrank_ker (restrictedMixed L R D E T)
  have hq' : q ≤ (L \ D).card := by
    have hh : Module.finrank F (Shore (L \ D)) = (L \ D).card := by
      simp only [Shore,Module.finrank_pi,Fintype.card_coe]
    rw [hh] at hq
    dsimp only [q]
    omega
  have hqc : q ≤ C := by dsimp only [C]; omega
  calc
    A.card ≤ Y.card * 2^(C-q) := hcount
    _ = 2^(D.card+E.card+(C-q)) := by rw [hY, ← pow_add, ← pow_add]
    _ = _ := by
      congr 1
      change D.card + E.card + (C-q) = Fintype.card V - q
      omega

/-- The cost sums actual surviving ranks, not a uniform worst-case rank. -/
noncomputable def maskRankCost (L : Finset V)
    (T : Shore L →ₗ[F] Module.Dual F (Shore (Finset.univ \ L))) (h : ℕ) : ℕ :=
  ∑ E ∈ maskBook (Finset.univ \ L) h, ∑ D ∈ maskBook L h,
    2 ^ (Fintype.card V -
      Module.finrank F (LinearMap.range (restrictedMixed L (Finset.univ \ L) D E T)))

def HasMaskedCutCost (f : (V → Bool) → Bool) (m h C : ℕ) : Prop :=
  ∀ L : Finset V, L.card = m →
    ∃ (T : Shore L →ₗ[F] Module.Dual F (Shore (Finset.univ \ L)))
      (g : Shore L → F) (k : Shore (Finset.univ \ L) → F) (c : F),
      maskRankCost L T h ≤ C ∧
      ∀ x, f x = true →
        g (encode L x) + k (encode (Finset.univ \ L) x) +
          T (encode L x) (encode (Finset.univ \ L) x) = c

/-- End-to-end mask-sensitive state counting. Its only rectangle input
is the separated quadratic representation and the explicit mask cost. -/
theorem masked_rank_state_bound [Fintype S] (P : Program V S)
    (f : (V → Bool) → Bool) (hcomp : Computes P f) (hiso : Isolated f)
    (h : ℕ) (hq : SyntacticQuota P 1 h) (m C : ℕ)
    (hm : m ≤ Fintype.card V) (hcost : HasMaskedCutCost f m h C) :
    (acceptedInputs f).card ≤ Fintype.card S * C := by
  classical
  let w : ∀ x : V → Bool, f x = true → CutWitness P x m :=
    fun x hx => Classical.choice (exists_cutWitness P f hcomp hiso x hx m hm)
  let cut : (V → Bool) → S :=
    fun x => if hx : f x = true then (w x hx).cut else P.start
  let Fq : S → Finset (V → Bool) :=
    fun q => (acceptedInputs f).filter (fun x => cut x = q)
  have hF (q : S) : (Fq q).card ≤ C := by
    by_cases hn : (Fq q).Nonempty
    · obtain ⟨a,ha⟩ := hn
      have ha' : a ∈ acceptedInputs f ∧ cut a = q := by
        simpa only [Fq,Finset.mem_filter] using ha
      have ha1 := (mem_acceptedInputs f a).1 ha'.1
      have ha2 : (w a ha1).cut = q := by simpa [cut,ha1] using ha'.2
      let L := footprint (w a ha1).pre
      let R : Finset V := Finset.univ \ L
      obtain ⟨T,g,k,c,hC,hform⟩ := hcost L (w a ha1).balanced
      let mask : (V → Bool) → Finset V × Finset V :=
        fun x => if hx : f x = true then
          (footprint (w x hx).pre \ L,L ∩ footprint (w x hx).post)
          else (∅,∅)
      let Y := (maskBook R h).product (maskBook L h)
      have hmem (x : V → Bool) (hx : x ∈ Fq q) :
          ∃ hx1 : f x = true, (w x hx1).cut = q := by
        have hx' : x ∈ acceptedInputs f ∧ cut x = q := by
          simpa only [Fq,Finset.mem_filter] using hx
        have hx1 := (mem_acceptedInputs f x).1 hx'.1
        exact ⟨hx1,by simpa [cut,hx1] using hx'.2⟩
      have hmap : ∀ x ∈ Fq q, mask x ∈ Y := by
        intro x hx
        obtain ⟨hx1,hx2⟩ := hmem x hx
        have hmask := cut_anchor_masks P f hcomp hiso h hq a x m
          (w a ha1) (w x hx1) (hx2.trans ha2.symm)
        have hp : footprint (w x hx1).pre \ L ⊆ R := by
          intro v hv
          exact Finset.mem_sdiff.mpr ⟨Finset.mem_univ _,(Finset.mem_sdiff.mp hv).2⟩
        have hs : L ∩ footprint (w x hx1).post ⊆ L := by
          intro v hv
          exact (Finset.mem_inter.mp hv).1
        have he : (footprint (w x hx1).pre \ L,L ∩ footprint (w x hx1).post) ∈ Y :=
          Finset.mem_product.mpr ⟨(mem_maskBook _ _ _).2 ⟨hp,hmask.1⟩,
            (mem_maskBook _ _ _).2 ⟨hs,hmask.2⟩⟩
        simpa [mask,hx1] using he
      let cap : Finset V × Finset V → ℕ := fun p =>
        2 ^ (Fintype.card V - Module.finrank F
          (LinearMap.range (restrictedMixed L R p.2 p.1 T)))
      have hfiber : ∀ p ∈ Y, ((Fq q).filter (fun x => mask x = p)).card ≤ cap p := by
        intro p hp
        let B := (Fq q).filter (fun x => mask x = p)
        have hps := Finset.mem_product.mp hp
        have hE := ((mem_maskBook R p.1 h).1 hps.1).1
        have hD := ((mem_maskBook L p.2 h).1 hps.2).1
        apply fixed_mask_family_bound f L p.2 p.1 hD hE T g k c hform B
        intro z hz x hx hd he
        obtain ⟨hzF,hzp⟩ := Finset.mem_filter.mp hz
        obtain ⟨hxF,hxp⟩ := Finset.mem_filter.mp hx
        obtain ⟨hz1,hz2⟩ := hmem z hzF
        obtain ⟨hx1,hx2⟩ := hmem x hxF
        have hzmask : footprint (w z hz1).pre \ L = p.1 := by
          have hh := congrArg Prod.fst hzp
          simpa [mask,hz1] using hh
        have hxmask : L ∩ footprint (w x hx1).post = p.2 := by
          have hh := congrArg Prod.snd hxp
          simpa [mask,hx1] using hh
        apply cut_hybrid_sound P f hcomp L z x m (w z hz1) (w x hx1) (hz2.trans hx2.symm)
        · intro v hv
          rw [hzmask] at hv
          exact (he v hv).symm
        · intro v hv
          rw [hxmask] at hv
          exact hd v hv
      calc
        (Fq q).card ≤ ∑ p ∈ Y, cap p := card_le_weighted_fibers _ Y mask cap hmap hfiber
        _ = maskRankCost L T h := Finset.sum_product (maskBook R h) (maskBook L h) cap
        _ ≤ C := hC
    · have he : Fq q = ∅ := Finset.not_nonempty_iff_eq_empty.mp hn
      simp [he]
  have hb := card_le_fiber_bound (acceptedInputs f) (Finset.univ : Finset S) cut C
    (fun _ _ => Finset.mem_univ _) (fun q _ => hF q)
  simpa only [Finset.card_univ] using hb

/-- The graph predicate with mask-sensitive cost and the now-verified
acceptance density. Only the graph-specific cost estimate is assumed. -/
theorem graph_masked_rank_state_bound [LinearOrder V] [Fintype S]
    (G : SimpleGraph V) (P : Program V S)
    (hcomp : Computes P (graphPredicate G)) (h : ℕ)
    (hq : SyntacticQuota P 1 h) (m C : ℕ) (hm : m ≤ Fintype.card V)
    (hcost : ∀ L : Finset V, L.card = m →
      maskRankCost L (mixedMap (coefficientBilinear (graphCoefficient G)) L) h ≤ C) :
    2 ^ Fintype.card V ≤ 8 * (Fintype.card S * C) := by
  let B := coefficientBilinear (graphCoefficient G)
  have hrep : HasMaskedCutCost (graphPredicate G) m h C := by
    intro L hL
    refine ⟨mixedMap B L,fun a => B (extendShore L a) (extendShore L a),
      fun b => B (extendShore (Finset.univ \ L) b) (extendShore (Finset.univ \ L) b),
      0,hcost L hL,?_⟩
    intro x hx
    have hq' : B (fun v => bitField (x v)) (fun v => bitField (x v)) = 0 := by
      have hh : B (fun v => bitField (x v)) (fun v => bitField (x v)) = 0 ∧
          weight x % 2 = 0 := by
        simpa [graphPredicate,guardedQuadratic,parityGuard,B] using hx
      exact hh.1
    rw [← quadratic_decomposition B L x]
    exact hq'
  have hb := masked_rank_state_bound P (graphPredicate G) hcomp
    (guardedQuadratic_isolated B) h hq m C hm hrep
  exact (graphPredicate_acceptance_density G).trans (Nat.mul_le_mul_left 8 hb)

end BranchingProgramCore.QuadraticRectangle
