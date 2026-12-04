import SingleCut

open scoped BigOperators

/-! Signed cross-probe certificates and the positive-exception state count.
No fixed variable order or consistent-only quota is used. The rectangle capacity
of a particular hard predicate remains a separate hypothesis. -/
namespace BranchingProgramCore.StructuralPaths

set_option autoImplicit false

variable {V S : Type*} [DecidableEq V]

/-- A probe certificate consists of the queried variables and the subset
whose answers are true. In particular, no unused answer bits are counted. -/
def probeCode (M : Finset V) (x : V → Bool) : Finset V × Finset V :=
  (M, M.filter (fun v => x v = true))

theorem probeCode_agree (M N : Finset V) (x y : V → Bool)
    (he : probeCode M x = probeCode N y) :
    M = N ∧ ∀ v ∈ M, x v = y v := by
  have hM : M = N := congrArg Prod.fst he
  subst N
  have hT : M.filter (fun v => x v = true) = M.filter (fun v => y v = true) :=
    congrArg Prod.snd he
  refine ⟨rfl, ?_⟩
  intro v hv
  have h : x v = true ↔ y v = true := by
    have hmem : v ∈ M.filter (fun u => x u = true) ↔
        v ∈ M.filter (fun u => y u = true) := by rw [hT]
    simpa only [Finset.mem_filter, hv, true_and] using hmem
  cases hx : x v <;> cases hy : y v <;> simp_all

/-- The codebook contains every mask of at most h variables in U, paired
with every possible set of positive answers on that mask. -/
def probeBook (U : Finset V) (h : ℕ) : Finset (Finset V × Finset V) :=
  (Finset.range (h+1)).biUnion (fun i =>
    (U.powersetCard i).biUnion (fun M =>
      M.powerset.image (fun A => (M,A))))

def signedVolume (m h : ℕ) : ℕ :=
  ∑ i ∈ Finset.range (h+1), m.choose i * 2^i

theorem probeCode_mem_book (U M : Finset V) (h : ℕ) (x : V → Bool)
    (hsub : M ⊆ U) (hsize : M.card ≤ h) :
    probeCode M x ∈ probeBook U h := by
  apply Finset.mem_biUnion.mpr
  refine ⟨M.card, Finset.mem_range.mpr (by omega), ?_⟩
  apply Finset.mem_biUnion.mpr
  refine ⟨M, Finset.mem_powersetCard.mpr ⟨hsub,rfl⟩, ?_⟩
  apply Finset.mem_image.mpr
  exact ⟨M.filter (fun v => x v = true),
    Finset.mem_powerset.mpr (Finset.filter_subset _ _), rfl⟩

theorem probeBook_card_le (U : Finset V) (h : ℕ) :
    (probeBook U h).card ≤ signedVolume U.card h := by
  have hrow (i : ℕ) :
      ((U.powersetCard i).biUnion
        (fun M => M.powerset.image (fun A => (M,A)))).card ≤
        U.card.choose i * 2^i := by
    calc
      _ ≤ ∑ M ∈ U.powersetCard i, (M.powerset.image (fun A => (M,A))).card :=
        Finset.card_biUnion_le
      _ ≤ ∑ _M ∈ U.powersetCard i, 2^i := by
        apply Finset.sum_le_sum
        intro M hM
        have hcard := (Finset.mem_powersetCard.mp hM).2
        calc
          _ ≤ M.powerset.card := Finset.card_image_le
          _ = 2^i := by rw [Finset.card_powerset,hcard]
      _ = _ := by simp [Finset.card_powersetCard, Nat.mul_comm]
  calc
    (probeBook U h).card ≤ ∑ i ∈ Finset.range (h+1),
      ((U.powersetCard i).biUnion (fun M => M.powerset.image (fun A => (M,A)))).card :=
        Finset.card_biUnion_le
    _ ≤ signedVolume U.card h := Finset.sum_le_sum (fun i _ => hrow i)

/-- A reusable finite fiber-counting argument. It does not require the
assignment-to-code map to be injective. -/
theorem card_le_fiber_bound {A B : Type*} [DecidableEq B]
    (X : Finset A) (Y : Finset B) (g : A → B) (R : ℕ)
    (hmap : ∀ x ∈ X, g x ∈ Y)
    (hfiber : ∀ y ∈ Y, (X.filter (fun x => g x = y)).card ≤ R) :
    X.card ≤ Y.card * R := by
  classical
  have hcover : X ⊆ Y.biUnion (fun y => X.filter (fun x => g x = y)) := by
    intro x hx
    exact Finset.mem_biUnion.mpr ⟨g x, hmap x hx, Finset.mem_filter.mpr ⟨hx,rfl⟩⟩
  calc
    X.card ≤ (Y.biUnion (fun y => X.filter (fun x => g x = y))).card :=
      Finset.card_le_card hcover
    _ ≤ ∑ y ∈ Y, (X.filter (fun x => g x = y)).card := Finset.card_biUnion_le
    _ ≤ ∑ _y ∈ Y, R := Finset.sum_le_sum hfiber
    _ = Y.card * R := by simp [Nat.mul_comm]

/-- For a fixed anchor partition, matching both signed probe certificates
suffices for soundness of a hybrid. -/
theorem equal_probe_codes_hybrid (P : Program V S) (f : (V → Bool) → Bool)
    (hcomp : Computes P f) (L : Finset V)
    (z x : V → Bool) (m : ℕ) (w : CutWitness P z m) (u : CutWitness P x m)
    (hsame : w.cut = u.cut)
    (hp : probeCode (footprint w.pre \ L) z = probeCode (footprint u.pre \ L) x)
    (hs : probeCode (L ∩ footprint w.post) z = probeCode (L ∩ footprint u.post) x) :
    f (hybrid L z x) = true := by
  obtain ⟨_, hpre⟩ := probeCode_agree _ _ _ _ hp
  obtain ⟨hmask, hpost⟩ := probeCode_agree _ _ _ _ hs
  apply cut_hybrid_sound P f hcomp L z x m w u hsame
  · intro v hv
    exact (hpre v hv).symm
  · intro v hv
    apply hpost v
    rw [hmask]
    exact hv

variable [Fintype V] [Fintype S]

/-- Positive-exception order-free state counting. The price for each state
is a pair of signed probe codebooks on complementary anchor shores.

The right side is |S| times the rectangle capacity times the two exact
signed-volume upper bounds. This is a conditional combinatorial theorem;
it does not assert the graph-specific rectangle estimate. -/
theorem positive_exception_state_lower_bound (P : Program V S)
    (f : (V → Bool) → Bool) (hcomp : Computes P f) (hiso : Isolated f)
    (h : ℕ) (hq : SyntacticQuota P 1 h) (m R : ℕ)
    (hm : m ≤ Fintype.card V) (hcap : RectangleCapacity f m R) :
    (acceptedInputs f).card ≤ Fintype.card S *
      (signedVolume (Fintype.card V - m) h * signedVolume m h * R) := by
  classical
  let w : ∀ x : V → Bool, f x = true → CutWitness P x m :=
    fun x hx => Classical.choice (exists_cutWitness P f hcomp hiso x hx m hm)
  let cut : (V → Bool) → S :=
    fun x => if hx : f x = true then (w x hx).cut else P.start
  let F : S → Finset (V → Bool) :=
    fun q => (acceptedInputs f).filter (fun x => cut x = q)
  have hF (q : S) : (F q).card ≤
      signedVolume (Fintype.card V - m) h * signedVolume m h * R := by
    by_cases hne : (F q).Nonempty
    · obtain ⟨a,ha⟩ := hne
      have hfa : a ∈ acceptedInputs f ∧ cut a = q := by
        simpa only [F, Finset.mem_filter] using ha
      have ha1 := (mem_acceptedInputs f a).1 hfa.1
      have ha2 : (w a ha1).cut = q := by simpa [cut,ha1] using hfa.2
      let L : Finset V := footprint (w a ha1).pre
      let U : Finset V := Finset.univ \ L
      have hL : L.card = m := (w a ha1).balanced
      have hU : U.card = Fintype.card V - m := by
        dsimp only [U]
        rw [Finset.card_sdiff_of_subset (Finset.subset_univ L), Finset.card_univ, hL]
      let g : (V → Bool) → (Finset V × Finset V) × (Finset V × Finset V) :=
        fun x => if hx : f x = true then
          (probeCode (footprint (w x hx).pre \ L) x,
            probeCode (L ∩ footprint (w x hx).post) x)
          else ((∅,∅),(∅,∅))
      let Y := (probeBook U h).product (probeBook L h)
      have hmem (x : V → Bool) (hx : x ∈ F q) :
          ∃ hx1 : f x = true, (w x hx1).cut = q := by
        have hfx : x ∈ acceptedInputs f ∧ cut x = q := by
          simpa only [F, Finset.mem_filter] using hx
        have hx1 := (mem_acceptedInputs f x).1 hfx.1
        exact ⟨hx1, by simpa [cut,hx1] using hfx.2⟩
      have hmap : ∀ x ∈ F q, g x ∈ Y := by
        intro x hx
        obtain ⟨hx1,hx2⟩ := hmem x hx
        have hmask := cut_anchor_masks P f hcomp hiso h hq a x m
          (w a ha1) (w x hx1) (hx2.trans ha2.symm)
        have hp : (footprint (w x hx1).pre \ L).card ≤ h := hmask.1
        have hs : (L ∩ footprint (w x hx1).post).card ≤ h := hmask.2
        have hpSub : footprint (w x hx1).pre \ L ⊆ U := by
          intro v hv
          exact Finset.mem_sdiff.mpr ⟨Finset.mem_univ _, (Finset.mem_sdiff.mp hv).2⟩
        have hsSub : L ∩ footprint (w x hx1).post ⊆ L := by
          intro v hv
          exact (Finset.mem_inter.mp hv).1
        have h1 := probeCode_mem_book U _ h x hpSub hp
        have h2 := probeCode_mem_book L _ h x hsSub hs
        have hpair : (probeCode (footprint (w x hx1).pre \ L) x,
            probeCode (L ∩ footprint (w x hx1).post) x) ∈ Y :=
          Finset.mem_product.mpr ⟨h1,h2⟩
        simpa [g,hx1] using hpair
      have hfiber : ∀ c ∈ Y, ((F q).filter (fun x => g x = c)).card ≤ R := by
        intro c _
        apply hcap L hL
        intro z hz x hx
        obtain ⟨hzF,hzc⟩ := Finset.mem_filter.mp hz
        obtain ⟨hxF,hxc⟩ := Finset.mem_filter.mp hx
        obtain ⟨hz1,hz2⟩ := hmem z hzF
        obtain ⟨hx1,hx2⟩ := hmem x hxF
        have hcodes : (probeCode (footprint (w z hz1).pre \ L) z,
            probeCode (L ∩ footprint (w z hz1).post) z) =
            (probeCode (footprint (w x hx1).pre \ L) x,
              probeCode (L ∩ footprint (w x hx1).post) x) := by
          have he := hzc.trans hxc.symm
          simpa [g,hz1,hx1] using he
        exact equal_probe_codes_hybrid P f hcomp L z x m (w z hz1) (w x hx1)
          (hz2.trans hx2.symm) (congrArg Prod.fst hcodes) (congrArg Prod.snd hcodes)
      have hY : Y.card ≤ signedVolume (Fintype.card V - m) h * signedVolume m h := by
        calc
          Y.card = (probeBook U h).card * (probeBook L h).card :=
            Finset.card_product (probeBook U h) (probeBook L h)
          _ ≤ signedVolume U.card h * signedVolume L.card h :=
            Nat.mul_le_mul (probeBook_card_le U h) (probeBook_card_le L h)
          _ = _ := by rw [hU, hL]
      exact le_trans (card_le_fiber_bound (F q) Y g R hmap hfiber)
        (Nat.mul_le_mul_right R hY)
    · have he : F q = ∅ := Finset.not_nonempty_iff_eq_empty.mp hne
      simp [he]
  have hmap : ∀ x ∈ acceptedInputs f, cut x ∈ (Finset.univ : Finset S) :=
    fun _ _ => Finset.mem_univ _
  have hbound := card_le_fiber_bound (acceptedInputs f) (Finset.univ : Finset S) cut
    (signedVolume (Fintype.card V - m) h * signedVolume m h * R) hmap
    (fun q _ => hF q)
  simpa only [Finset.card_univ] using hbound

end BranchingProgramCore.StructuralPaths
