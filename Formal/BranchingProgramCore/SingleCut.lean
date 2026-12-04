import StructuralPaths

open scoped BigOperators

/-! A finite state-count lower bound with an explicit rectangle-capacity
hypothesis. This file does not assume an expander or a quadratic rank bound.
The graph-specific estimate must be proved separately. -/
namespace BranchingProgramCore.StructuralPaths

set_option autoImplicit false

variable {V S : Type*} [Fintype V] [DecidableEq V] [Fintype S]

/-- Number of accepting assignments. -/
noncomputable def acceptedInputs (f : (V → Bool) → Bool) : Finset (V → Bool) := by
  classical
  exact Finset.univ.filter (fun x => f x = true)

theorem mem_acceptedInputs (f : (V → Bool) → Bool) (x : V → Bool) :
    x ∈ acceptedInputs f ↔ f x = true := by
  classical
  simp [acceptedInputs]

/-- A uniform accepting-rectangle capacity on balanced partitions.
A finite family of inputs whose two-coordinate hybrids all accept has size
at most R. The condition is independent of the program's query order. -/
def RectangleCapacity (f : (V → Bool) → Bool) (m R : ℕ) : Prop :=
  ∀ L : Finset V, L.card = m → ∀ A : Finset (V → Bool),
    (∀ z ∈ A, ∀ x ∈ A, f (hybrid L z x) = true) → A.card ≤ R

/-- The state-counting argument. A uniform rectangle bound for the predicate
implies a bound on every anchor class, hence on the whole accepting set.
This closes the abstract zero-exception order-free reduction, not its
graph-specific or positive-exception quantitative instantiations. -/
theorem read_once_state_lower_bound (P : Program V S)
    (f : (V → Bool) → Bool) (hcomp : Computes P f) (hiso : Isolated f)
    (hq : SyntacticQuota P 1 0) (m R : ℕ) (hm : m ≤ Fintype.card V)
    (hcap : RectangleCapacity f m R) :
    (acceptedInputs f).card ≤ Fintype.card S * R := by
  classical
  let w : ∀ x : V → Bool, f x = true → CutWitness P x m :=
    fun x hx => Classical.choice (exists_cutWitness P f hcomp hiso x hx m hm)
  let cut : (V → Bool) → S :=
    fun x => if hx : f x = true then (w x hx).cut else P.start
  let F : S → Finset (V → Bool) :=
    fun q => (acceptedInputs f).filter (fun x => cut x = q)
  have hf : ∀ q : S, (F q).card ≤ R := by
    intro q
    by_cases hne : (F q).Nonempty
    · obtain ⟨a,ha⟩ := hne
      have hfa : a ∈ acceptedInputs f ∧ cut a = q := by
        simpa only [F, Finset.mem_filter] using ha
      have ha1 := (mem_acceptedInputs f a).1 hfa.1
      have ha2 : (w a ha1).cut = q := by
        simpa [cut,ha1] using hfa.2
      refine hcap (footprint (w a ha1).pre) (w a ha1).balanced (F q) ?_
      intro z hz x hx
      have hfz : z ∈ acceptedInputs f ∧ cut z = q := by
        simpa only [F, Finset.mem_filter] using hz
      have hfx : x ∈ acceptedInputs f ∧ cut x = q := by
        simpa only [F, Finset.mem_filter] using hx
      have hz1 := (mem_acceptedInputs f z).1 hfz.1
      have hx1 := (mem_acceptedInputs f x).1 hfx.1
      have hz2 : (w z hz1).cut = q := by simpa [cut,hz1] using hfz.2
      have hx2 : (w x hx1).cut = q := by simpa [cut,hx1] using hfx.2
      exact zero_quota_hybrid P f hcomp hiso hq a z x m
        (w a ha1) (w z hz1) (w x hx1) (hz2.trans ha2.symm) (hx2.trans ha2.symm)
    · have he : F q = ∅ := Finset.not_nonempty_iff_eq_empty.mp hne
      simp [he]
  have hcover : acceptedInputs f ⊆ (Finset.univ : Finset S).biUnion F := by
    intro x hx
    apply Finset.mem_biUnion.mpr
    refine ⟨cut x, Finset.mem_univ _, ?_⟩
    change x ∈ (acceptedInputs f).filter (fun y => cut y = cut x)
    exact Finset.mem_filter.mpr ⟨hx,rfl⟩
  calc
    (acceptedInputs f).card ≤ ((Finset.univ : Finset S).biUnion F).card :=
      Finset.card_le_card hcover
    _ ≤ ∑ q : S, (F q).card := Finset.card_biUnion_le
    _ ≤ ∑ _q : S, R := Finset.sum_le_sum (fun q _ => hf q)
    _ = Fintype.card S * R := by simp [Nat.mul_comm]

end BranchingProgramCore.StructuralPaths
