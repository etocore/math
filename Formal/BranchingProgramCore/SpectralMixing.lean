import GraphCutRank

open scoped BigOperators

/-! Centered expander mixing from a squared adjacency-operator bound.
The spectral assumption is stated directly on all real zero-sum vectors.
No existence of a Ramanujan graph family is assumed or asserted. -/
namespace BranchingProgramCore.QuadraticRectangle

open BranchingProgramCore.StructuralPaths

set_option autoImplicit false

variable {V : Type*} [Fintype V] [DecidableEq V]

/-- Real adjacency action, with no normalization by the degree. -/
noncomputable def realAdjAction (G : SimpleGraph V) (x : V → ℝ) (u : V) : ℝ :=
  ∑ v ∈ adjacentIn G u Finset.univ, x v

/-- Squared operator norm at most 20 on the orthogonal complement of
the constants. For a connected nonbipartite six-regular Ramanujan
graph this is the familiar absolute nontrivial spectral bound. -/
def DegreeSixSpectralBound (G : SimpleGraph V) : Prop :=
  ∀ x : V → ℝ, (∑ v : V, x v) = 0 →
    (∑ v : V, (realAdjAction G x v)^2) ≤ 20 * ∑ v : V, (x v)^2

def indicatorVector (A : Finset V) (v : V) : ℝ :=
  if v ∈ A then 1 else 0

/-- An unnormalized centered indicator avoids division by graph order. -/
def centeredIndicator (A : Finset V) (v : V) : ℝ :=
  (Fintype.card V : ℝ) * indicatorVector A v - A.card

theorem indicator_sum_mul (A : Finset V) (x : V → ℝ) :
    (∑ v : V, indicatorVector A v * x v) = ∑ v ∈ A, x v := by
  classical
  have h : (Finset.univ : Finset V).filter (fun v => v ∈ A) = A := by
    ext v
    simp
  calc
    _ = ∑ v : V, (if v ∈ A then x v else 0) := by
      apply Finset.sum_congr rfl
      intro v _
      by_cases hv : v ∈ A <;> simp [indicatorVector,hv]
    _ = ∑ v ∈ (Finset.univ : Finset V).filter (fun v => v ∈ A), x v :=
      (Finset.sum_filter _ _).symm
    _ = _ := by rw [h]

theorem indicator_sum (A : Finset V) :
    (∑ v : V, indicatorVector A v) = (A.card : ℝ) := by
  simpa using (indicator_sum_mul A (fun _ : V => (1 : ℝ)))

theorem centeredIndicator_sum (A : Finset V) :
    (∑ v : V, centeredIndicator A v) = 0 := by
  simp only [centeredIndicator,Finset.sum_sub_distrib,← Finset.mul_sum,
    indicator_sum,Finset.sum_const,Finset.card_univ,nsmul_eq_mul]
  ring

theorem centeredIndicator_sq_sum (A : Finset V) :
    (∑ v : V, (centeredIndicator A v)^2) =
      (Fintype.card V : ℝ) * A.card * ((Fintype.card V : ℝ)-A.card) := by
  let n : ℝ := Fintype.card V
  let a : ℝ := A.card
  have hp (v : V) : (centeredIndicator A v)^2 =
      (n^2-2*n*a)*indicatorVector A v+a^2 := by
    by_cases hv : v ∈ A <;> simp [centeredIndicator,indicatorVector,hv,n,a] <;> ring
  simp_rw [hp]
  rw [Finset.sum_add_distrib,← Finset.mul_sum,indicator_sum]
  simp only [Finset.sum_const,Finset.card_univ,nsmul_eq_mul]
  change (n^2-2*n*a)*a+n*a^2 = n*a*(n-a)
  ring

/-- Symmetry and exact regularity preserve the total coordinate sum
up to the degree factor. -/
theorem realAdjAction_sum (G : SimpleGraph V) (d : ℕ)
    (hreg : ∀ v : V, (adjacentIn G v Finset.univ).card = d)
    (x : V → ℝ) :
    (∑ v : V, realAdjAction G x v) = (d : ℝ) * ∑ v : V, x v := by
  classical
  calc
    _ = ∑ u : V, ∑ v : V, if G.Adj u v then x v else 0 := by
      simp only [realAdjAction,adjacentIn,Finset.sum_filter]
    _ = ∑ v : V, ∑ u : V, if G.Adj u v then x v else 0 := Finset.sum_comm
    _ = ∑ v : V, ∑ u ∈ adjacentIn G v Finset.univ, x v := by
      apply Finset.sum_congr rfl
      intro v _
      simp only [adjacentIn,Finset.sum_filter]
      apply Finset.sum_congr rfl
      intro u _
      rw [G.adj_comm u v]
    _ = ∑ v : V, (d : ℝ) * x v := by
      apply Finset.sum_congr rfl
      intro v _
      simp [hreg,nsmul_eq_mul]
    _ = _ := (Finset.mul_sum _ _ _).symm

/-- If no edge goes from A to B, the adjacency action on B's
centered indicator is the same negative constant throughout A. -/
theorem realAdjAction_centered_on_zero_edges (G : SimpleGraph V) (d : ℕ)
    (hreg : ∀ v : V, (adjacentIn G v Finset.univ).card = d)
    (A B : Finset V)
    (hno : ∀ u ∈ A, ∀ v ∈ B, ¬ G.Adj u v)
    (u : V) (hu : u ∈ A) :
    realAdjAction G (centeredIndicator B) u = -(d : ℝ)*B.card := by
  classical
  unfold realAdjAction
  calc
    _ = ∑ _v ∈ adjacentIn G u Finset.univ, -(B.card : ℝ) := by
      apply Finset.sum_congr rfl
      intro v hv
      have ha := ((mem_adjacentIn G u v Finset.univ).mp hv).2
      have hn : v ∉ B := fun hb => hno u hu v hb ha
      simp [centeredIndicator,indicatorVector,hn]
    _ = _ := by simp [hreg,nsmul_eq_mul]; ring

theorem centered_zero_edge_pairing (G : SimpleGraph V) (d : ℕ)
    (hreg : ∀ v : V, (adjacentIn G v Finset.univ).card = d)
    (A B : Finset V) (hno : ∀ u ∈ A, ∀ v ∈ B, ¬ G.Adj u v) :
    (∑ v : V, centeredIndicator A v * realAdjAction G (centeredIndicator B) v) =
      -(d : ℝ)*(Fintype.card V : ℝ)*A.card*B.card := by
  let y := realAdjAction G (centeredIndicator B)
  have hy : (∑ v : V, y v) = 0 := by
    change (∑ v : V, realAdjAction G (centeredIndicator B) v) = 0
    rw [realAdjAction_sum G d hreg,centeredIndicator_sum,mul_zero]
  have hA : (∑ v ∈ A, y v) = (A.card : ℝ) * (-(d : ℝ)*B.card) := by
    calc
      _ = ∑ _v ∈ A, (-(d : ℝ)*B.card) := by
        apply Finset.sum_congr rfl
        intro v hv
        exact realAdjAction_centered_on_zero_edges G d hreg A B hno v hv
      _ = _ := by simp [nsmul_eq_mul]
  change (∑ v : V, centeredIndicator A v * y v) = _
  calc
    _ = (∑ v : V, (Fintype.card V : ℝ)*(indicatorVector A v*y v) -
        (A.card : ℝ)*y v) := by
      apply Finset.sum_congr rfl
      intro v _
      unfold centeredIndicator
      ring
    _ = _ := by
      rw [Finset.sum_sub_distrib,← Finset.mul_sum,← Finset.mul_sum,
        indicator_sum_mul,hA,hy]
      ring

/-- Squared centered expander mixing on zero-edge set pairs follows
from the actual adjacency-action norm bound by Cauchy-Schwarz. -/
theorem degree_six_spectral_implies_zero_mixing (G : SimpleGraph V)
    (hreg : ∀ v : V, (adjacentIn G v Finset.univ).card = 6)
    (hspec : DegreeSixSpectralBound G) : DegreeSixZeroMixing G := by
  classical
  intro A B hno
  by_cases hAe : A.card = 0
  · simp [hAe]
  by_cases hBe : B.card = 0
  · simp [hBe]
  let n : ℝ := Fintype.card V
  let a : ℝ := A.card
  let b : ℝ := B.card
  have ha : 0 < a := by
    dsimp [a]
    exact_mod_cast (Nat.pos_of_ne_zero hAe)
  have hb : 0 < b := by
    dsimp [b]
    exact_mod_cast (Nat.pos_of_ne_zero hBe)
  have han : a ≤ n := by
    dsimp [a,n]
    exact_mod_cast (Finset.card_le_univ A)
  have hn : 0 < n := ha.trans_le han
  have hC := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset V)
    (centeredIndicator A) (realAdjAction G (centeredIndicator B))
  have hS := hspec (centeredIndicator B) (centeredIndicator_sum B)
  have hnon : 0 ≤ ∑ v : V, (centeredIndicator A v)^2 :=
    Finset.sum_nonneg (fun _ _ => sq_nonneg _)
  have hh := hC.trans (mul_le_mul_of_nonneg_left hS hnon)
  rw [centered_zero_edge_pairing G 6 hreg A B hno,
    centeredIndicator_sq_sum A,centeredIndicator_sq_sum B] at hh
  change (-6*n*a*b)^2 ≤ (n*a*(n-a))*(20*(n*b*(n-b))) at hh
  have hscaled : (n^2*a*b)*(36*a*b) ≤ (n^2*a*b)*(20*(n-a)*(n-b)) := by
    calc
      _ = (-6*n*a*b)^2 := by ring
      _ ≤ _ := hh
      _ = _ := by ring
  have hpos : 0 < n^2*a*b := by positivity
  have hm : 36*a*b ≤ 20*(n-a)*(n-b) := by
    by_contra! hbad
    exact (not_lt_of_ge hscaled) (mul_lt_mul_of_pos_left hbad hpos)
  have hA : A.card ≤ Fintype.card V := Finset.card_le_univ A
  have hB : B.card ≤ Fintype.card V := Finset.card_le_univ B
  have hcast : ((36*A.card*B.card : ℕ) : ℝ) ≤
      ((20*(Fintype.card V-A.card)*(Fintype.card V-B.card) : ℕ) : ℝ) := by
    push_cast [Nat.cast_sub hA,Nat.cast_sub hB]
    exact hm
  exact_mod_cast hcast

/-- End-to-end block lower bound under six-regularity and the standard
squared adjacency norm bound. No zero-mixing or cut-rank hypothesis. -/
theorem degree_six_spectral_block_bound {S : Type*}
    [LinearOrder V] [Fintype S] (G : SimpleGraph V) (P : Program V S)
    (hcomp : Computes P (graphPredicate G)) (t h : ℕ)
    (hn : Fintype.card V = 21000*t) (hh : h ≤ 21*t)
    (hq : SyntacticQuota P 1 h)
    (hreg : ∀ v : V, (adjacentIn G v Finset.univ).card = 6)
    (hspec : DegreeSixSpectralBound G) :
    2^(60*t) ≤ 8*Fintype.card S :=
  degree_six_zero_mixing_block_bound G P hcomp t h hn hh hq
    (fun v => le_of_eq (hreg v))
    (degree_six_spectral_implies_zero_mixing G hreg hspec)

end BranchingProgramCore.QuadraticRectangle
