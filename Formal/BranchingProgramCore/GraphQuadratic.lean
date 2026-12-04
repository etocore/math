import QuadraticRectangle

open scoped BigOperators

/-! The graph-to-quadratic bridge. Over ZMod 2 an undirected edge must
be counted once, rather than twice using a symmetric coefficient matrix.
The mixed rank and graph-existence estimates remain explicit premises. -/
namespace BranchingProgramCore.QuadraticRectangle

open BranchingProgramCore.StructuralPaths

set_option autoImplicit false

variable {V S : Type*} [Fintype V] [DecidableEq V]

/-- Extend a shore vector by zero on its complement. -/
def extendShore (L : Finset V) : Shore L →ₗ[F] (V → F) where
  toFun a v := if hv : v ∈ L then a ⟨v,hv⟩ else 0
  map_add' a b := by
    funext v
    by_cases hv : v ∈ L <;> simp [hv]
  map_smul' c a := by
    funext v
    by_cases hv : v ∈ L <;> simp [hv]

theorem extend_encode_partition (L : Finset V) (x : V → Bool) :
    extendShore L (encode L x) +
      extendShore (Finset.univ \ L) (encode (Finset.univ \ L) x) =
        fun v => bitField (x v) := by
  funext v
  by_cases hv : v ∈ L
  · simp [extendShore, encode, hv]
  · simp [extendShore, encode, hv]

/-- The actual cross term contains BOTH directional terms of the original
bilinear map. This is a single mixed linear map, not the rank of the full
coefficient matrix. -/
def mixedMap (B : (V → F) →ₗ[F] Module.Dual F (V → F))
    (L : Finset V) :
    Shore L →ₗ[F] Module.Dual F (Shore (Finset.univ \ L)) :=
  ((B + B.flip).comp (extendShore L)).compl₂ (extendShore (Finset.univ \ L))

theorem mixedMap_apply (B : (V → F) →ₗ[F] Module.Dual F (V → F))
    (L : Finset V) (a : Shore L) (b : Shore (Finset.univ \ L)) :
    mixedMap B L a b =
      B (extendShore L a) (extendShore (Finset.univ \ L) b) +
      B (extendShore (Finset.univ \ L) b) (extendShore L a) := by
  simp [mixedMap, LinearMap.compl₂_apply, LinearMap.flip_apply]

/-- Exact decomposition into left-local, right-local and cross terms. -/
theorem quadratic_decomposition (B : (V → F) →ₗ[F] Module.Dual F (V → F))
    (L : Finset V) (x : V → Bool) :
    B (fun v => bitField (x v)) (fun v => bitField (x v)) =
      B (extendShore L (encode L x)) (extendShore L (encode L x)) +
      B (extendShore (Finset.univ \ L) (encode (Finset.univ \ L) x))
        (extendShore (Finset.univ \ L) (encode (Finset.univ \ L) x)) +
      mixedMap B L (encode L x) (encode (Finset.univ \ L) x) := by
  let a := extendShore L (encode L x)
  let b := extendShore (Finset.univ \ L) (encode (Finset.univ \ L) x)
  have hab : a + b = fun v => bitField (x v) := extend_encode_partition L x
  rw [mixedMap_apply]
  change B (fun v => bitField (x v)) (fun v => bitField (x v)) =
    B a a + B b b + (B a b + B b a)
  rw [← hab]
  simp only [map_add, LinearMap.add_apply]
  abel

/-- The zero quadratic level intersected with even parity. -/
def guardedQuadratic (B : (V → F) →ₗ[F] Module.Dual F (V → F)) :
    (V → Bool) → Bool :=
  parityGuard (fun x =>
    decide (B (fun v => bitField (x v)) (fun v => bitField (x v)) = 0)) 0

theorem guardedQuadratic_isolated
    (B : (V → F) →ₗ[F] Module.Dual F (V → F)) :
    Isolated (guardedQuadratic B) :=
  parityGuard_isolated _ 0

theorem guardedQuadratic_has_cut_representation
    (B : (V → F) →ₗ[F] Module.Dual F (V → F)) (m r : ℕ)
    (hr : ∀ L : Finset V, L.card = m →
      r ≤ Module.finrank F (LinearMap.range (mixedMap B L))) :
    HasCutRepresentation (guardedQuadratic B) m r := by
  intro L hL
  refine ⟨mixedMap B L, fun a => B (extendShore L a) (extendShore L a),
    fun b => B (extendShore (Finset.univ \ L) b) (extendShore (Finset.univ \ L) b),
    0, hr L hL, ?_⟩
  intro x hx
  have hq : B (fun v => bitField (x v)) (fun v => bitField (x v)) = 0 := by
    have hh : B (fun v => bitField (x v)) (fun v => bitField (x v)) = 0 ∧
        weight x % 2 = 0 := by
      simpa [guardedQuadratic, parityGuard] using hx
    exact hh.1
  rw [← quadratic_decomposition B L x]
  exact hq

/-- A concrete coefficient matrix determines a bilinear map.
The coefficient matrix need not be symmetric. -/
def coefficientBilinear (A : V → V → F) :
    (V → F) →ₗ[F] Module.Dual F (V → F) :=
  LinearMap.mk₂ F (fun x y => ∑ i : V, ∑ j : V, A i j * x i * y j)
    (by
      intro x x' y
      simp only [Pi.add_apply, mul_add, add_mul, Finset.sum_add_distrib])
    (by
      intro c x y
      simp only [Pi.smul_apply, smul_eq_mul, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro i _
      apply Finset.sum_congr rfl
      intro j _
      ring)
    (by
      intro x y y'
      simp only [Pi.add_apply, mul_add, Finset.sum_add_distrib])
    (by
      intro c x y
      simp only [Pi.smul_apply, smul_eq_mul, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro i _
      apply Finset.sum_congr rfl
      intro j _
      ring)

theorem coefficientBilinear_apply (A : V → V → F) (x y : V → F) :
    coefficientBilinear A x y = ∑ i : V, ∑ j : V, A i j * x i * y j := rfl

/-- The guarded quadratic predicate for an undirected graph, using a
linear order to count each edge exactly once. -/
noncomputable def graphCoefficient [LinearOrder V] (G : SimpleGraph V) :
    V → V → F := by
  classical
  exact fun u v => if G.Adj u v ∧ u < v then 1 else 0

noncomputable def graphPredicate [LinearOrder V] (G : SimpleGraph V) :
    (V → Bool) → Bool :=
  guardedQuadratic (coefficientBilinear (graphCoefficient G))

/-- The graph-specific finite state bound, with uniform mixed rank still
an explicit hypothesis. It does not assert the spectral graph theorem. -/
theorem graph_predicate_state_bound [LinearOrder V] [Fintype S]
    (G : SimpleGraph V) (P : Program V S)
    (hcomp : Computes P (graphPredicate G))
    (h : ℕ) (hq : SyntacticQuota P 1 h) (m r : ℕ)
    (hm : m ≤ Fintype.card V)
    (hr : ∀ L : Finset V, L.card = m →
      r ≤ Module.finrank F (LinearMap.range
        (mixedMap (coefficientBilinear (graphCoefficient G)) L))) :
    (acceptedInputs (graphPredicate G)).card ≤ Fintype.card S *
      (signedVolume (Fintype.card V - m) h * signedVolume m h *
        2 ^ (Fintype.card V - r)) := by
  exact mixed_rank_state_lower_bound P _ hcomp
    (guardedQuadratic_isolated _) h hq m r hm
    (guardedQuadratic_has_cut_representation _ m r hr)

/-- Arithmetic part of the sharper centered-mixing rank estimate.
The spectral hypothesis gives 36t² ≤ 20t(1-t); a row-basis support
argument gives 6r ≥ 1/2-t. Their combination implies r ≥ 1/42.
The actual graph-to-hypothesis derivations are not asserted here. -/
theorem six_regular_centered_rank_arithmetic (t r : ℚ)
    (ht : 0 ≤ t) (hmix : 36*t^2 ≤ 20*t*(1-t))
    (hr : 6*r ≥ 1/2-t) : 1/42 ≤ r := by
  have hzero : t ≤ 5/14 := by
    by_contra! hbad
    have hpos : 0 < t := by linarith
    have hlin : 0 < 56*t-20 := by linarith
    nlinarith [mul_pos hpos hlin]
  linarith

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
/-- Exact rational-block budget arithmetic. Small power comparisons suffice,
without asking normalization to evaluate a thousandth power. -/
theorem signed_volume_block_certificate :
    (1000000 : ℕ) * 501^1000 < 2^23 * 500^1000 := by
  have hs : (24 : ℕ) * 501^20 ≤ 25 * 500^20 := by norm_num
  have hp : ((24 : ℕ) * 501^20)^50 ≤ (25 * 500^20)^50 := by gcongr
  simp only [mul_pow, ← pow_mul] at hp
  change (24 : ℕ)^50 * 501^1000 ≤ 25^50 * 500^1000 at hp
  have hc : (1000000 : ℕ) * 25^50 < 2^23 * 24^50 := by norm_num
  have h : (24 : ℕ)^50 * (1000000 * 501^1000) <
      24^50 * (2^23 * 500^1000) := by
    calc
      _ = 1000000 * (24^50 * 501^1000) := by ac_rfl
      _ ≤ 1000000 * (25^50 * 500^1000) := Nat.mul_le_mul_left _ hp
      _ = (1000000 * 25^50) * 500^1000 := by ac_rfl
      _ < (2^23 * 24^50) * 500^1000 :=
        Nat.mul_lt_mul_of_pos_right hc (by positivity)
      _ = _ := by ac_rfl
  by_contra! hn
  exact (not_lt_of_ge (Nat.mul_le_mul_left _ hn)) h

theorem six_regular_exponent_margin :
    (1/42 : ℚ) - 23/1000 = 17/21000 ∧ (0 : ℚ) < 17/21000 := by
  norm_num

end BranchingProgramCore.QuadraticRectangle
