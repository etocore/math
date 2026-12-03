import Mathlib

/-
Independent theorem candidate for DLMST Lemma 3.9 and the scalar
inequalities underlying Lemma 3.7.  No sorry or user-added axioms.
Compilation has NOT been run in the authoring environment.
Run `lake env lean MaximaCompression.lean` in a Mathlib project.
-/

open scoped BigOperators

namespace DLMSTAudit

/-- A pointwise-dominating choice cannot have the same aggregate rank score
    unless all coordinates agree, for an injective rank. -/
theorem maxima_of_equal_score {ι α : Type*} [Fintype ι]
    (rank : α → ℕ) (hrank : Function.Injective rank)
    (x y : ι → α)
    (hmax : ∀ i, rank (y i) ≤ rank (x i))
    (hscore : (∑ i, rank (x i)) = (∑ i, rank (y i))) : x = y := by
  classical
  funext i
  by_contra hi
  have hne : rank (y i) ≠ rank (x i) := by
    intro he
    exact hi (hrank he).symm
  have hlt : rank (y i) < rank (x i) := lt_of_le_of_ne (hmax i) hne
  have htotal : (∑ j, rank (y j)) < (∑ j, rank (x j)) :=
    Finset.sum_lt_sum (fun j _ => hmax j) ⟨i, Finset.mem_univ i, hlt⟩
  omega

/-- The score is a function of the histogram. -/
theorem score_eq_histogram {ι α : Type*} [Fintype ι] [Fintype α]
    [DecidableEq α] (rank : α → ℕ) (f : ι → α) :
    (∑ i, rank (f i)) =
      ∑ a : α, (Finset.univ.filter (fun i : ι => f i = a)).card * rank a := by
  classical
  calc
    (∑ i, rank (f i)) = (∑ i : ι, ∑ a : α, if f i = a then rank a else 0) := by
      apply Finset.sum_congr rfl
      intro i _
      simp
    _ = (∑ a : α, ∑ i : ι, if f i = a then rank a else 0) := Finset.sum_comm
    _ = _ := by
      apply Finset.sum_congr rfl
      intro a _
      rw [← Finset.sum_filter]
      simp [nsmul_eq_mul]

/-- Core of DLMST Lemma 3.9: identical winner histograms force equal
    winner vectors, provided x is coordinatewise maximal for one shared
    strict ranking and y is a feasible choice. The cardinality bound
    follows separately by counting weak compositions. -/
theorem maxima_histogram_injective {ι α : Type*} [Fintype ι] [Fintype α]
    [DecidableEq α] (rank : α → ℕ) (hrank : Function.Injective rank)
    (x y : ι → α)
    (hmax : ∀ i, rank (y i) ≤ rank (x i))
    (hhist : ∀ a : α,
      (Finset.univ.filter (fun i : ι => x i = a)).card =
      (Finset.univ.filter (fun i : ι => y i = a)).card) : x = y := by
  classical
  apply maxima_of_equal_score rank hrank x y hmax
  rw [score_eq_histogram rank x, score_eq_histogram rank y]
  apply Finset.sum_congr rfl
  intro a _
  rw [hhist a]

/-- An explicit fixed-set-family wrapper: x maximizes rank on each S i;
    y is a feasible selector. Both are not required to maximize the same
    rank. This is exactly the quantifier pattern needed for two orders. -/
theorem fixed_sets_histogram_injective {ι α : Type*} [Fintype ι] [Fintype α]
    [DecidableEq α] (S : ι → Set α) (rank : α → ℕ)
    (hrank : Function.Injective rank) (x y : ι → α)
    (hy : ∀ i, y i ∈ S i)
    (hx : ∀ i a, a ∈ S i → rank a ≤ rank (x i))
    (hhist : ∀ a : α,
      (Finset.univ.filter (fun i : ι => x i = a)).card =
      (Finset.univ.filter (fun i : ι => y i = a)).card) : x = y :=
  maxima_histogram_injective rank hrank x y (fun i => hx i (y i) (hy i)) hhist

/-- Scalar core of the good-project case: connectivity at max(w,p),
    together with continued project preference, implies support at w. -/
theorem good_project_support (w p bottleneck : ℕ)
    (hlift : bottleneck ≤ max w p) (hnext : p < bottleneck) : bottleneck ≤ w := by
  rcases le_total w p with h | h
  · rw [max_eq_right h] at hlift
    omega
  · rwa [max_eq_left h] at hlift

/-- Scalar core of the good-find case: the later spoke bound can only
    improve, so later threshold connectivity implies support. -/
theorem good_find_support (w pNow pLater bottleneck : ℕ)
    (hbatch : pNow ≤ w) (hmono : pLater ≤ pNow)
    (hconnect : bottleneck ≤ pLater) : bottleneck ≤ w := by
  omega

/-- Local arithmetic underpinning precision-aware correction pruning. -/
theorem two_pow_dvd_mul (a b : ℕ) (x y : ℤ)
    (hx : (2 : ℤ)^a ∣ x) (hy : (2 : ℤ)^b ∣ y) :
    (2 : ℤ)^(a+b) ∣ x*y := by
  obtain ⟨u, hu⟩ := hx
  obtain ⟨v, hv⟩ := hy
  refine ⟨u*v, ?_⟩
  rw [hu, hv, pow_add]
  ring

#print axioms DLMSTAudit.two_pow_dvd_mul
#print axioms DLMSTAudit.maxima_histogram_injective
#print axioms DLMSTAudit.fixed_sets_histogram_injective
#print axioms DLMSTAudit.good_project_support
#print axioms DLMSTAudit.good_find_support

end DLMSTAudit
