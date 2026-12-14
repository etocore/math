import Std

/-!
A constant-explicit quadratic special case of effective Roth over the rationals.
The ambient ordered commutative ring hosts the chosen root. The theorem is
stated without division or fractional powers. See README.md for the real form.
-/
namespace QuadraticRoth
open Lean.Grind
open Lean.Grind.OrderedRing

def form (a b c x y : Int) : Int := a*x*x + b*x*y + c*y*y

def height (a b c : Int) : Nat := a.natAbs + b.natAbs + c.natAbs

def cutoffBase (a b c : Int) : Nat := a.natAbs + height a b c

variable {R : Type} [CommRing R] [LE R] [LT R] [Std.IsLinearOrder R]
  [Std.LawfulOrderLT R] [OrderedRing R] [DecidableLT R]

attribute [local instance] Semiring.natCast Ring.intCast

def mag (a : R) : R := if a < 0 then -a else a

private theorem mag_nonneg (a : R) : 0 ≤ mag a := by
  unfold mag
  split <;> grind

private theorem mag_eq (a : R) (ha : 0 ≤ a) : mag a = a := by
  unfold mag
  split <;> grind

omit [LE R] [Std.IsLinearOrder R] [Std.LawfulOrderLT R] [OrderedRing R] in
private theorem mag_sq (a : R) : (mag a)^2 = a^2 := by
  unfold mag
  split <;> grind

private theorem mag_add (a b : R) : mag (a+b) ≤ mag a + mag b := by
  unfold mag
  split <;> split <;> split <;> grind

omit [DecidableLT R] in
private theorem by_sq (a b : R) (hb : 0 ≤ b) (h : a^2 ≤ b^2) : a ≤ b := by
  apply Classical.byContradiction
  intro hn
  have hd : 0 < a - b := by grind
  have ht : 0 < a + b := by grind
  have hp := mul_pos hd ht
  have he : (a-b)*(a+b) = a^2-b^2 := by grind
  rw [he] at hp
  grind

private theorem mag_mul (a b : R) : mag (a*b) = mag a * mag b := by
  have h := mul_nonneg (mag_nonneg a) (mag_nonneg b)
  have hsq : (mag a * mag b)^2 = (a*b)^2 := by
    rw [CommSemiring.mul_pow, mag_sq, mag_sq, CommSemiring.mul_pow]
  have hsq' := mag_sq (a*b)
  have h' := mag_nonneg (a*b)
  have hle := by_sq _ _ h (Std.le_of_eq (hsq'.trans hsq.symm))
  have hge := by_sq _ _ h' (Std.le_of_eq (hsq.trans hsq'.symm))
  grind

private theorem mag_cast (z : Int) : mag (z : R) = (z.natAbs : R) := by
  rw [← Ring.intCast_natCast]
  by_cases hz : 0 ≤ z
  · rw [Int.natAbs_of_nonneg hz,mag_eq _ (nonneg_intCast_of_nonneg _ hz)]
  · have hn : z < 0 := by omega
    rw [Int.ofNat_natAbs_of_nonpos (by omega : z ≤ 0),Ring.intCast_neg]
    exact if_pos (neg_intCast_of_neg _ hn)

/-- At either root the derivative is controlled by the coefficient sum. -/
private theorem derivative (a b c t : R) (root : a*t*t + b*t + c = 0) :
    mag (2*a*t+b) ≤ mag a + mag b + mag c := by
  have ha := mag_nonneg a
  have hb := mag_nonneg b
  have hc := mag_nonneg c
  apply by_sq _ _ (by grind)
  have h1 : (2*a*t+b)^2 = b^2 - 4*a*c := by grind
  have h2 : -(a*c) ≤ mag a * mag c := by
    rw [← mag_mul]
    unfold mag
    split <;> grind
  have h3 : 0 ≤ (mag a - mag c)^2 := sq_nonneg
  have h4 := mul_nonneg hb (show 0 ≤ mag a + mag c by grind)
  have h5 : (mag a + mag b + mag c)^2 =
      (mag a - mag c)^2 + (mag b)^2 + 4*(mag a*mag c) + 2*(mag b*(mag a + mag c)) := by grind
  rw [mag_sq,h1,h5,mag_sq]
  grind

/-- Homogeneous evaluation at (x,y) is a nonzero integer, hence has
magnitude at least 1 in any ordered host ring. -/
private theorem magnitude_floor (z : Int) (nz : z ≠ 0) : 1 ≤ mag (z : R) := by
  rw [mag_cast,← Semiring.natCast_one]
  exact natCast_le_natCast_of_le _ _ (Int.natAbs_pos.mpr nz)

omit [DecidableLT R] in
private theorem mul_floor {a b : R} (ha : 1 ≤ a) (hb : 1 ≤ b) : 1 ≤ a*b := by
  have h := mul_le_mul_of_nonneg_right ha (show 0 ≤ b by grind)
  rw [Semiring.one_mul] at h
  grind

omit [DecidableLT R] in
private theorem pow_floor {a : R} (ha : 1 ≤ a) (m : Nat) : 1 ≤ a^m := by
  induction m with
  | zero => rw [Semiring.pow_zero]; exact Std.le_refl _
  | succ m ih => rw [Semiring.pow_succ]; exact mul_floor ih ha

/-- Exact Liouville inequality for a quadratic, in denominator-cleared form. -/
theorem separation (a b c x y : Int) (t : R)
    (ha : a ≠ 0) (root : (a:R)*t*t + (b:R)*t + (c:R) = 0)
    (hy : 0 < y) (nz : form a b c x y ≠ 0) :
    1 ≤ (cutoffBase a b c : R) * ((y : R) * mag ((x : R) - t*(y : R))) := by
  have hy1 : 1 ≤ (y:R) := by
    have hi := nonneg_intCast_of_nonneg (R := R) (y-1) (by omega)
    rw [Ring.intCast_sub, Ring.intCast_one] at hi
    grind
  have hk : 1 ≤ (cutoffBase a b c : R) := by
    have hp := Int.natAbs_pos.mpr ha
    rw [← Semiring.natCast_one]
    exact natCast_le_natCast_of_le _ _ (by unfold cutoffBase; omega)
  let e := (x:R)-t*(y:R)
  by_cases near : mag e ≤ (y:R)
  · have bound : mag ((a:R)*e + (2*(a:R)*t+(b:R))*(y:R)) ≤
        (cutoffBase a b c : R) * (y:R) := by
      have h1 := mag_add ((a:R)*e) ((2*(a:R)*t+(b:R))*(y:R))
      have hp : 0 ≤ (y:R) := by grind
      rw [mag_mul,mag_mul (2*(a:R)*t+(b:R)),mag_eq (y:R) hp] at h1
      have h2 := mul_le_mul_of_nonneg_left near (mag_nonneg (a:R))
      have h3 := mul_le_mul_of_nonneg_right (derivative _ _ _ t root) hp
      have h4 := OrderedAdd.add_le_add h2 h3
      have heq : (cutoffBase a b c : R) * (y:R) = mag (a:R)*(y:R) +
          (mag (a:R)+mag (b:R)+mag (c:R))*(y:R) := by
        simp only [mag_cast,cutoffBase,height,Semiring.natCast_add,Semiring.right_distrib]
      rw [heq]
      exact Std.le_trans h1 h4
    have id : (form a b c x y : R) = e * ((a:R)*e + (2*(a:R)*t+(b:R))*(y:R)) := by
      simp only [form, Ring.intCast_add, Ring.intCast_mul, e]
      grind
    have h1 := magnitude_floor (R := R) _ nz
    rw [id, mag_mul] at h1
    have h2 := mul_le_mul_of_nonneg_left bound (mag_nonneg e)
    have h3 := Std.le_trans h1 h2
    have eq : mag e * ((cutoffBase a b c : R) * (y:R)) =
        (cutoffBase a b c : R) * ((y:R)*mag e) := by grind
    rw [eq] at h3
    exact h3
  · exact mul_floor hk (mul_floor hy1 (show 1 ≤ mag e by grind))

/-- No rational root, stated in homogeneous coordinates. -/
def noRationalRoot (a b c : Int) : Prop :=
  ∀ x y : Int, 0 < y → form a b c x y ≠ 0

/-- For an integer quadratic with no rational root, once y exceeds
K^(n+1), the (n+1)-th power of y*|x − t*y| times y is strictly above one.
Over the reals this is equivalent to the Roth exponent 2 + 1/(n+1). -/
theorem effectiveQuadraticRoth (a b c x y : Int) (t : R) (n : Nat)
    (ha : a ≠ 0) (irr : noRationalRoot a b c)
    (root : (a:R)*t*t + (b:R)*t + (c:R) = 0)
    (hy : 0 < y) (large : cutoffBase a b c ^ (n+1) < y.natAbs) :
    1 < (y:R) * ((y:R) * mag ((x:R) - t*(y:R))) ^ (n+1) := by
  have lower := pow_floor (separation a b c x y t ha root hy (irr x y hy)) (n+1)
  rw [CommSemiring.mul_pow] at lower
  have ht := natCast_lt_natCast_of_lt (R := R) _ _ large
  rw [Semiring.natCast_pow, ← Ring.intCast_natCast y.natAbs, Int.natAbs_of_nonneg (by omega : 0 ≤ y)] at ht
  have hK : 0 ≤ (cutoffBase a b c : R)^(n+1) := by
    rw [← Semiring.natCast_pow]
    exact natCast_nonneg
  have hpos := (mul_pos_iff.mp (Std.lt_of_lt_of_le zero_lt_one lower))
  rcases hpos with h | h
  · exact Std.lt_of_le_of_lt lower (mul_lt_mul_of_pos_right ht h.2)
  · have bad := h.1
    grind

/-- Integer descent. A rational square root of an integer is integral. -/
theorem square_descent (D x y : Int) (hy : 0 < y)
    (h : x*x = D*y*y) : ∃ z : Int, z*z = D := by
  let q := x / y
  let r := x % y
  have hq : r + q*y = x := Int.emod_add_ediv_mul x y
  have hr : 0 ≤ r := Int.emod_nonneg _ (by omega)
  have hlt : r < y := Int.emod_lt_of_pos _ hy
  by_cases hz : r = 0
  · refine ⟨q,Int.eq_of_mul_eq_mul_right (Int.mul_ne_zero
      (by omega : y ≠ 0) (by omega : y ≠ 0)) ?_⟩
    have e : q*y = x := by omega
    calc
      q*q*(y*y) = (q*y)*(q*y) := by grind
      _ = D*(y*y) := by rw [e,h]; grind
  · have hn : (D*y-q*x)*(D*y-q*x) = D*r*r := by
      have e : r = x - q*y := by omega
      rw [e]
      grind
    exact square_descent D (D*y-q*x) r (by omega) hn
termination_by y.toNat
decreasing_by omega

/-- A nonsquare discriminant certifies the no-rational-root hypothesis. -/
theorem noRoot_of_discriminant (a b c : Int)
    (hd : ∀ z : Int, z*z ≠ b*b - 4*a*c) : noRationalRoot a b c := by
  intro x y hy e
  unfold form at e
  have h : (2*a*x+b*y)*(2*a*x+b*y) = (b*b-4*a*c)*y*y := by grind
  obtain ⟨z,hz⟩ := square_descent _ _ _ hy h
  exact hd z hz

theorem roth_of_discriminant (a b c x y : Int) (t : R) (n : Nat)
    (ha : a ≠ 0) (hd : ∀ z : Int, z*z ≠ b*b - 4*a*c)
    (root : (a:R)*t*t + (b:R)*t + (c:R) = 0)
    (hy : 0 < y) (large : cutoffBase a b c ^ (n+1) < y.natAbs) :
    1 < (y:R) * ((y:R) * mag ((x:R) - t*(y:R))) ^ (n+1) :=
  effectiveQuadraticRoth a b c x y t n ha (noRoot_of_discriminant a b c hd)
    root hy large

/-- A residue certificate for both real roots of X² − 2.
The discriminant 8 is a nonsquare modulo 3. -/
theorem sqrtTwo (x y : Int) (t : R) (n : Nat) (root : t*t = 2)
    (hy : 0 < y) (large : 4 ^ (n+1) < y.natAbs) :
    1 < (y:R) * ((y:R) * mag ((x:R) - t*(y:R))) ^ (n+1) := by
  apply roth_of_discriminant 1 0 (-2) x y t n (by decide) _ _ hy
  · exact large
  · intro z hz
    have hv : z*z % 3 = 2 := by rw [hz]; decide
    rw [Int.mul_emod] at hv
    have h : z%3 = 0 ∨ z%3 = 1 ∨ z%3 = 2 := by omega
    rcases h with h|h|h <;> rw [h] at hv <;> contradiction
  · rw [Ring.intCast_one,Ring.intCast_zero,Ring.intCast_neg,Ring.intCast_ofNat]
    grind

#print axioms separation
#print axioms effectiveQuadraticRoth
#print axioms roth_of_discriminant
#print axioms sqrtTwo
end QuadraticRoth
