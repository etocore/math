import SpectralMixing
import Mathlib.Analysis.Matrix.Hermitian
import Mathlib.Analysis.InnerProductSpace.Spectrum
import Mathlib.Combinatorics.SimpleGraph.AdjMatrix

open scoped BigOperators InnerProductSpace
open Matrix WithLp

/-! The ordinary eigenvector condition implies the squared adjacency
operator bound. Mathlib supplies the finite-dimensional spectral theorem.
The existence of an infinite family of suitable graphs is still external. -/
namespace BranchingProgramCore.QuadraticRectangle

open BranchingProgramCore.StructuralPaths

set_option autoImplicit false

variable {V : Type*} [Fintype V] [DecidableEq V]

/-- A symmetric Euclidean operator is bounded on zero-sum vectors if
every eigenvector with squared eigenvalue exceeding the bound is constant.
The constant exceptional directions have zero coefficient in the expansion. -/
theorem symmetric_zero_sum_eigen_bound
    (T : EuclideanSpace ℝ V →ₗ[ℝ] EuclideanSpace ℝ V)
    (hT : T.IsSymmetric) (K : ℝ)
    (hEigen : ∀ (μ : ℝ) (v : EuclideanSpace ℝ V), T v = μ • v →
      μ^2 ≤ K ∨ ∃ c : ℝ, ∀ j : V, v j = c)
    (x : EuclideanSpace ℝ V) (hx : (∑ j : V, x j) = 0) :
    ‖T x‖^2 ≤ K * ‖x‖^2 := by
  classical
  let n := Module.finrank ℝ (EuclideanSpace ℝ V)
  let b := hT.eigenvectorBasis (rfl : Module.finrank ℝ (EuclideanSpace ℝ V) = n)
  let eig := hT.eigenvalues (rfl : Module.finrank ℝ (EuclideanSpace ℝ V) = n)
  have hdiag (i : Fin n) : b.repr (T x) i = eig i * b.repr x i :=
    hT.eigenvectorBasis_apply_self_apply
      (rfl : Module.finrank ℝ (EuclideanSpace ℝ V) = n) x i
  have hterm (i : Fin n) : (b.repr (T x) i)^2 ≤ K * (b.repr x i)^2 := by
    have he : T (b i) = eig i • b i :=
      hT.apply_eigenvectorBasis
        (rfl : Module.finrank ℝ (EuclideanSpace ℝ V) = n) i
    rcases hEigen (eig i) (b i) he with hgood | ⟨c,hc⟩
    · rw [hdiag,mul_pow]
      exact mul_le_mul_of_nonneg_right hgood (sq_nonneg _)
    · have hz : b.repr x i = 0 := by
        rw [b.repr_apply_apply,EuclideanSpace.inner_eq_star_dotProduct]
        change (∑ j : V, x j * star ((b i) j)) = 0
        simp only [hc,star_trivial,← Finset.sum_mul,hx,zero_mul]
      rw [hdiag,hz]
      simp
  have hsum := Finset.sum_le_sum (fun i (_ : i ∈ (Finset.univ : Finset (Fin n))) =>
    hterm i)
  have hnorm (y : EuclideanSpace ℝ V) :
      (∑ i : Fin n, (b.repr y i)^2) = ‖y‖^2 := by
    rw [← EuclideanSpace.real_norm_sq_eq,b.repr.norm_map]
  rw [← Finset.mul_sum,hnorm (T x),hnorm x] at hsum
  exact hsum

/-- Adjacency in the Euclidean-space representation used by Mathlib. -/
noncomputable def realAdjLinear (G : SimpleGraph V) :
    EuclideanSpace ℝ V →ₗ[ℝ] EuclideanSpace ℝ V := by
  classical
  exact (G.adjMatrix ℝ).toEuclideanLin

theorem realAdjLinear_apply (G : SimpleGraph V) (x : V → ℝ) (u : V) :
    realAdjLinear G (toLp 2 x) u = realAdjAction G x u := by
  classical
  change ((G.adjMatrix ℝ).mulVec x) u = _
  rw [G.adjMatrix_mulVec_apply]
  simp [realAdjAction,adjacentIn,SimpleGraph.neighborFinset_eq_filter]

theorem realAdjLinear_symmetric (G : SimpleGraph V) :
    (realAdjLinear G).IsSymmetric := by
  classical
  unfold realAdjLinear
  apply Matrix.isSymmetric_toEuclideanLin_iff.mpr
  exact Matrix.isHermitian_iff_isSymm.mpr G.isSymm_adjMatrix

/-- Formulate the Ramanujan eigenvalue condition without dividing by the
graph order: any eigendirection outside the interval [-sqrt 20,sqrt 20]
must be constant. A connected, nonbipartite six-regular Ramanujan graph
satisfies this condition by the classical graph spectral results. -/
def DegreeSixEigenBound (G : SimpleGraph V) : Prop :=
  ∀ (μ : ℝ) (x : V → ℝ), (∀ u : V, realAdjAction G x u = μ*x u) →
    μ^2 ≤ 20 ∨ ∃ c : ℝ, ∀ u : V, x u = c

theorem degree_six_eigen_implies_spectral (G : SimpleGraph V)
    (heig : DegreeSixEigenBound G) : DegreeSixSpectralBound G := by
  intro x hx
  have hEigen : ∀ (μ : ℝ) (v : EuclideanSpace ℝ V),
      realAdjLinear G v = μ • v →
      μ^2 ≤ 20 ∨ ∃ c : ℝ, ∀ j : V, v j = c := by
    intro μ v hv
    let w : V → ℝ := ofLp v
    have hvec : toLp 2 w = v := toLp_ofLp 2 v
    have haction : ∀ u : V, realAdjAction G w u = μ*w u := by
      intro u
      rw [← realAdjLinear_apply G w u,hvec,hv]
      rfl
    exact heig μ w haction
  have hbound := symmetric_zero_sum_eigen_bound (realAdjLinear G)
    (realAdjLinear_symmetric G) 20 hEigen (toLp 2 x) hx
  simp only [EuclideanSpace.real_norm_sq_eq] at hbound
  simpa only [realAdjLinear_apply] using hbound

/-- End-to-end lower bound using a condition on the adjacency eigenvectors
instead of assuming an operator norm or expansion inequality. -/
theorem degree_six_eigen_block_bound {S : Type*}
    [LinearOrder V] [Fintype S] (G : SimpleGraph V) (P : Program V S)
    (hcomp : Computes P (graphPredicate G)) (t h : ℕ)
    (hn : Fintype.card V = 21000*t) (hh : h ≤ 21*t)
    (hq : SyntacticQuota P 1 h)
    (hreg : ∀ v : V, (adjacentIn G v Finset.univ).card = 6)
    (heig : DegreeSixEigenBound G) :
    2^(60*t) ≤ 8*Fintype.card S :=
  degree_six_spectral_block_bound G P hcomp t h hn hh hq hreg
    (degree_six_eigen_implies_spectral G heig)

/-- Arithmetic part of the LPS graph-order compatibility. This theorem
does not construct the graph, establish primality, or assert the LPS theorem. -/
theorem lps_order_block_multiple (q : ℕ) (hq : q % 42000 = 1) :
    ∃ t : ℕ, q*(q^2-1)/2 = 21000*t := by
  let k := q/42000
  have he : q = 42000*k+1 := by
    dsimp only [k]
    omega
  have hsq : q^2 = (42000*k)*(42000*k+2)+1 := by rw [he]; ring
  refine ⟨q*k*(42000*k+2),?_⟩
  rw [hsq]
  have hsub : (42000*k*(42000*k+2)+1)-1 = 42000*k*(42000*k+2) := by omega
  rw [hsub]
  have hmul : q*(42000*k*(42000*k+2)) =
      2*(21000*(q*k*(42000*k+2))) := by ring
  rw [hmul]
  omega

end BranchingProgramCore.QuadraticRectangle
