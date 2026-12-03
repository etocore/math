import SpectralWitness.RawHankel
import SpectralWitness.Symmetric2
import Mathlib.Tactic

namespace SpectralWitness

/-- A vector in the two observed interaction channels. -/
structure ChannelVec where
  x : ℝ
  y : ℝ

namespace ChannelVec

def normSq (z : ChannelVec) : ℝ := z.x ^ 2 + z.y ^ 2

def inner (z w : ChannelVec) : ℝ := z.x * w.x + z.y * w.y

def add (z w : ChannelVec) : ChannelVec := ⟨z.x + w.x, z.y + w.y⟩

def smul (a : ℝ) (z : ChannelVec) : ChannelVec := ⟨a * z.x, a * z.y⟩

theorem normSq_nonneg (z : ChannelVec) : 0 ≤ z.normSq := by
  dsimp [normSq]
  positivity

theorem inner_self (z : ChannelVec) : z.inner z = z.normSq := by
  dsimp [inner, normSq]
  ring

end ChannelVec

/-- Two channel blocks, corresponding to the two rows of a block Hankel vector. -/
structure LiftedVec where
  top : ChannelVec
  bot : ChannelVec

namespace LiftedVec

def normSq (z : LiftedVec) : ℝ := z.top.normSq + z.bot.normSq

def inner (z w : LiftedVec) : ℝ := z.top.inner w.top + z.bot.inner w.bot

def lincomb (p q : LiftedVec) (u v : ℝ) : LiftedVec where
  top := ChannelVec.add (ChannelVec.smul u p.top) (ChannelVec.smul v q.top)
  bot := ChannelVec.add (ChannelVec.smul u p.bot) (ChannelVec.smul v q.bot)

theorem normSq_nonneg (z : LiftedVec) : 0 ≤ z.normSq := by
  dsimp [normSq]
  exact add_nonneg (ChannelVec.normSq_nonneg _) (ChannelVec.normSq_nonneg _)

theorem inner_self (z : LiftedVec) : z.inner z = z.normSq := by
  dsimp [inner, normSq]
  rw [ChannelVec.inner_self, ChannelVec.inner_self]

/-- `PᵀP` for a compression basis whose columns are `p` and `q`. -/
def gram (p q : LiftedVec) : Symmetric2 where
  xx := p.inner p
  xy := p.inner q
  yy := q.inner q

/-- The quadratic form of `PᵀP` is exactly the raw squared norm of `P(u,v)`. -/
theorem gram_form (p q : LiftedVec) (u v : ℝ) :
    (gram p q).form u v = (lincomb p q u v).normSq := by
  rcases p with ⟨⟨px, py⟩, ⟨pr, ps⟩⟩
  rcases q with ⟨⟨qx, qy⟩, ⟨qr, qs⟩⟩
  dsimp [gram, inner, ChannelVec.inner, lincomb, ChannelVec.add,
    ChannelVec.smul, normSq, ChannelVec.normSq, Symmetric2.form]
  ring

end LiftedVec

/-- Bilinear form associated with a real symmetric 2-by-2 coefficient matrix. -/
def Symmetric2.bilin (m : Symmetric2) (z w : ChannelVec) : ℝ :=
  m.xx * z.x * w.x + m.xy * (z.x * w.y + z.y * w.x) + m.yy * z.y * w.y

theorem Symmetric2.bilin_self (m : Symmetric2) (z : ChannelVec) :
    m.bilin z z = m.form z.x z.y := by
  dsimp [Symmetric2.bilin, Symmetric2.form]
  ring

theorem Symmetric2.bilin_symm (m : Symmetric2) (z w : ChannelVec) :
    m.bilin z w = m.bilin w z := by
  dsimp [Symmetric2.bilin]
  ring

/-- Bilinear form of the symmetric block Hankel `[[c0,c1],[c1,c2]]`. -/
def hankelBilin (c0 c1 c2 : Symmetric2) (z w : LiftedVec) : ℝ :=
  c0.bilin z.top w.top + c1.bilin z.top w.bot +
  c1.bilin z.bot w.top + c2.bilin z.bot w.bot

/-- Quadratic form of the same block Hankel. -/
def hankelForm (c0 c1 c2 : Symmetric2) (z : LiftedVec) : ℝ :=
  c0.form z.top.x z.top.y + 2 * c1.bilin z.top z.bot +
  c2.form z.bot.x z.bot.y

theorem hankelBilin_self (c0 c1 c2 : Symmetric2) (z : LiftedVec) :
    hankelBilin c0 c1 c2 z z = hankelForm c0 c1 c2 z := by
  dsimp [hankelBilin, hankelForm]
  rw [Symmetric2.bilin_self c0 z.top,
      Symmetric2.bilin_self c2 z.bot,
      Symmetric2.bilin_symm c1 z.bot z.top]
  ring

/-- Compression `Pᵀ H P`, represented by its three symmetric entries. -/
def compressHankel (c0 c1 c2 : Symmetric2) (p q : LiftedVec) : Symmetric2 where
  xx := hankelBilin c0 c1 c2 p p
  xy := hankelBilin c0 c1 c2 p q
  yy := hankelBilin c0 c1 c2 q q

/-- Compressed quadratic forms equal raw Hankel forms evaluated on `P(u,v)`. -/
theorem compressHankel_form (c0 c1 c2 : Symmetric2)
    (p q : LiftedVec) (u v : ℝ) :
    (compressHankel c0 c1 c2 p q).form u v =
      hankelForm c0 c1 c2 (LiftedVec.lincomb p q u v) := by
  rcases p with ⟨⟨px, py⟩, ⟨pr, ps⟩⟩
  rcases q with ⟨⟨qx, qy⟩, ⟨qr, qs⟩⟩
  dsimp [compressHankel, hankelBilin, hankelForm, LiftedVec.lincomb,
    ChannelVec.add, ChannelVec.smul, Symmetric2.bilin, Symmetric2.form]
  ring

/--
A coefficient-matrix error budget in bilinear operator-norm form. `nrm` is a
nonnegative channel norm whose square is the Euclidean squared norm used by
`PᵀP`. This is the exact hypothesis needed from an operator-norm certificate.
-/
def CoeffErrorBound (observed exact : Symmetric2) (eps : ℝ)
    (nrm : ChannelVec → ℝ) : Prop :=
  0 ≤ eps ∧
  (∀ z : ChannelVec, 0 ≤ nrm z) ∧
  (∀ z : ChannelVec, (nrm z) ^ 2 = z.normSq) ∧
  ∀ z w : ChannelVec,
    |observed.bilin z w - exact.bilin z w| ≤ eps * nrm z * nrm w

/--
Raw two-channel coefficient errors imply the checker's block-Hankel error
radius `max (eps0+eps1) (eps1+eps2)` on every lifted vector.
-/
theorem two_channel_hankel_error_bound
    (obs0 obs1 obs2 ex0 ex1 ex2 : Symmetric2)
    (eps0 eps1 eps2 : ℝ) (nrm : ChannelVec → ℝ)
    (h0 : CoeffErrorBound obs0 ex0 eps0 nrm)
    (h1 : CoeffErrorBound obs1 ex1 eps1 nrm)
    (h2 : CoeffErrorBound obs2 ex2 eps2 nrm)
    (z : LiftedVec) :
    |hankelForm obs0 obs1 obs2 z - hankelForm ex0 ex1 ex2 z| ≤
      max (eps0 + eps1) (eps1 + eps2) * z.normSq := by
  rcases h0 with ⟨heps0, hnrm0, hnrmSq0, herr0⟩
  rcases h1 with ⟨heps1, _hnrm1, _hnrmSq1, herr1⟩
  rcases h2 with ⟨heps2, _hnrm2, hnrmSq2, herr2⟩
  let nu := nrm z.top
  let nv := nrm z.bot
  have hnu : 0 ≤ nu := hnrm0 z.top
  have hnv : 0 ≤ nv := hnrm0 z.bot
  let e0 := obs0.form z.top.x z.top.y - ex0.form z.top.x z.top.y
  let e1 := obs1.bilin z.top z.bot - ex1.bilin z.top z.bot
  let e2 := obs2.form z.bot.x z.bot.y - ex2.form z.bot.x z.bot.y
  have he0 : |e0| ≤ eps0 * nu ^ 2 := by
    dsimp [e0, nu]
    rw [← Symmetric2.bilin_self obs0 z.top,
        ← Symmetric2.bilin_self ex0 z.top]
    simpa [pow_two, mul_assoc] using herr0 z.top z.top
  have he1 : |e1| ≤ eps1 * nu * nv := by
    exact herr1 z.top z.bot
  have he2 : |e2| ≤ eps2 * nv ^ 2 := by
    dsimp [e2, nv]
    rw [← Symmetric2.bilin_self obs2 z.bot,
        ← Symmetric2.bilin_self ex2 z.bot]
    simpa [pow_two, mul_assoc] using herr2 z.bot z.bot
  have hraw := hankel_quadratic_error_bound
    e0 e1 e2 eps0 eps1 eps2 nu nv
    heps0 heps1 heps2 hnu hnv he0 he1 he2
  have hnuSq : nu ^ 2 = z.top.normSq := hnrmSq0 z.top
  have hnvSq : nv ^ 2 = z.bot.normSq := hnrmSq2 z.bot
  dsimp [hankelForm, e0, e1, e2] at hraw ⊢
  rw [hnuSq, hnvSq] at hraw
  dsimp [LiftedVec.normSq] at hraw ⊢
  convert hraw using 1
  ring_nf

/--
After compression, the same raw Hankel error radius is measured relative to
`S=PᵀP`, exactly as in the executable certificate checker.
-/
theorem two_channel_compressed_error_bound
    (obs0 obs1 obs2 ex0 ex1 ex2 : Symmetric2)
    (eps0 eps1 eps2 : ℝ) (nrm : ChannelVec → ℝ)
    (p q : LiftedVec)
    (h0 : CoeffErrorBound obs0 ex0 eps0 nrm)
    (h1 : CoeffErrorBound obs1 ex1 eps1 nrm)
    (h2 : CoeffErrorBound obs2 ex2 eps2 nrm) :
    ∀ u v : ℝ,
    |(compressHankel obs0 obs1 obs2 p q).form u v -
      (compressHankel ex0 ex1 ex2 p q).form u v| ≤
      max (eps0 + eps1) (eps1 + eps2) * (LiftedVec.gram p q).form u v := by
  intro u v
  rw [compressHankel_form, compressHankel_form, LiftedVec.gram_form]
  exact two_channel_hankel_error_bound
    obs0 obs1 obs2 ex0 ex1 ex2 eps0 eps1 eps2 nrm h0 h1 h2
    (LiftedVec.lincomb p q u v)

end SpectralWitness
