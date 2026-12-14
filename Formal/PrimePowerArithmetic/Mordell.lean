import Std

/-!
Fermat descent and a restricted effective Mordell calculation.
The core is elementary integer arithmetic. See the accompanying note
for the bridge from a smooth projective model to the integer equations.
-/

namespace MordellFamily

/-- The square of an integer is zero or one modulo four. -/
theorem squareModFour (a : Nat) : a ^ 2 % 4 = a % 2 := by
  rw [Nat.pow_mod, ← Nat.mod_mod_of_dvd a (by decide : 2 ∣ 4)]
  have h : a % 4 = 0 ∨ a % 4 = 1 ∨ a % 4 = 2 ∨ a % 4 = 3 := by omega
  rcases h with h | h | h | h <;> rw [h] <;> decide

private theorem factorOfOne {a b d : Nat} (g : a.gcd b = 1)
    (ha : d ∣ a) (hb : d ∣ b) : d = 1 :=
  Nat.dvd_one.mp (g ▸ Nat.dvd_gcd ha hb)

private theorem squareGcdLeft {a b : Nat} (g : a.gcd b = 1) :
    (a ^ 2).gcd b = 1 := by
  let d := (a ^ 2).gcd b
  have h : d ∣ a := by
    have h1 : d ∣ a * a := by rw [← Nat.pow_two]; exact Nat.gcd_dvd_left _ _
    have h2 : d ∣ a * b := Nat.dvd_mul_left_of_dvd (Nat.gcd_dvd_right _ _) _
    have h3 := Nat.dvd_gcd h1 h2
    simpa [Nat.gcd_mul_left, g] using h3
  exact factorOfOne g h (Nat.gcd_dvd_right _ _)

private theorem squareGcdRight {a b : Nat} (g : a.gcd b = 1) :
    a.gcd (b ^ 2) = 1 := by
  rw [Nat.gcd_comm]
  exact squareGcdLeft (by rwa [Nat.gcd_comm])

private theorem squareGcdBoth {a b : Nat} (g : a.gcd b = 1) :
    (a ^ 2).gcd (b ^ 2) = 1 := squareGcdRight (squareGcdLeft g)

private theorem gcdFromSquares {a b : Nat} (g : (a ^ 2).gcd (b ^ 2) = 1) :
    a.gcd b = 1 := by
  rw [Nat.pow_two, Nat.pow_two] at g
  exact factorOfOne g (Nat.dvd_mul_right_of_dvd (Nat.gcd_dvd_left _ _) _)
    (Nat.dvd_mul_right_of_dvd (Nat.gcd_dvd_right _ _) _)

/-- If x and y are coprime and xy = t², then x = gcd(t,x)². -/
theorem splitSquare {x y t : Nat} (g : x.gcd y = 1) (h : x*y = t^2) :
    (t.gcd x)^2 = x := by
  rw [Nat.pow_two] at h ⊢
  apply Nat.dvd_antisymm
  · have h1 : t.gcd x * t.gcd x ∣ x*x :=
      Nat.mul_dvd_mul (Nat.gcd_dvd_right _ _) (Nat.gcd_dvd_right _ _)
    have h2 : t.gcd x * t.gcd x ∣ x*y := by
      rw [h]
      exact Nat.mul_dvd_mul (Nat.gcd_dvd_left _ _) (Nat.gcd_dvd_left _ _)
    simpa [Nat.gcd_mul_left,g] using Nat.dvd_gcd h1 h2
  · have h1 : x ∣ t * t := h ▸ Nat.dvd_mul_right x y
    have h2 : x ∣ t * x := Nat.dvd_mul_left _ _
    have h3 : x ∣ t * t.gcd x := by simpa [Nat.gcd_mul_left] using Nat.dvd_gcd h1 h2
    have h4 : x ∣ x * t.gcd x := Nat.dvd_mul_right _ _
    simpa [Nat.gcd_mul_right] using Nat.dvd_gcd h3 h4

private theorem bothSquares {x y t : Nat} (g : x.gcd y = 1) (h : x*y = t^2) :
    ∃ p q : Nat, p^2 = x ∧ q^2 = y ∧ p.gcd q = 1 := by
  have a := splitSquare g h
  have b := splitSquare (x := y) (y := x) (t := t)
    (by rwa [Nat.gcd_comm]) (by rwa [Nat.mul_comm])
  exact ⟨_, _, a, b, gcdFromSquares (by rwa [a,b])⟩

private theorem parity {a b c : Nat} (ha : a % 2 = 1) (h : a^2+b^2=c^2) :
    b % 2 = 0 ∧ c % 2 = 1 := by
  have t := congrArg (fun x : Nat => x % 4) h
  simp only [Nat.add_mod (a ^ 2) (b ^ 2) 4, squareModFour] at t
  omega

private theorem primitiveHyp {a b c : Nat} (g : a.gcd b = 1) (h : a^2+b^2=c^2) :
    a.gcd c = 1 := by
  apply gcdFromSquares
  rw [← h, Nat.add_comm, Nat.gcd_add_self_right]
  exact squareGcdBoth g

private theorem halfProduct {a b c r s k : Nat} (h : a^2+b^2=c^2)
    (hr : r+s=c) (hs : a+s=r) (hk : 2*k=b) : r*s=k^2 := by
  subst r c b
  grind

/-- Parametrization of a primitive Pythagorean triple, odd leg first. -/
theorem pythagorean {a b c : Nat} (ha : a % 2 = 1)
    (g : a.gcd b = 1) (h : a^2+b^2=c^2) :
    ∃ p q : Nat, p.gcd q = 1 ∧ a + q^2 = p^2 ∧ 2*(p*q) = b ∧ p^2+q^2 = c := by
  have hgc := primitiveHyp g h
  obtain ⟨be,co⟩ := parity ha h
  have hle : a ≤ c := by
    apply Nat.mul_self_le_mul_self_iff.mp
    rw [← Nat.pow_two, ← Nat.pow_two, ← h]
    omega
  let r := (c+a)/2
  let s := (c-a)/2
  let k := b/2
  have hr : r+s=c := by unfold r s; omega
  have hs : a+s=r := by unfold r s; omega
  have hk : 2*k=b := by unfold k; omega
  have g' : r.gcd s = 1 := by
    have dr := Nat.gcd_dvd_left r s
    have ds := Nat.gcd_dvd_right r s
    have da : r.gcd s ∣ a := (Nat.dvd_add_iff_left ds).mpr (by rw [hs]; exact dr)
    have dc : r.gcd s ∣ c := by rw [← hr]; exact Nat.dvd_add dr ds
    exact factorOfOne hgc da dc
  obtain ⟨p,q,hp,hq,gpq⟩ := bothSquares g' (halfProduct h hr hs hk)
  have hpq : p*q=k := by
    apply (Nat.pow_left_inj (by decide : 2 ≠ 0)).mp
    rw [Nat.mul_pow, hp, hq, halfProduct h hr hs hk]
  exact ⟨p, q, gpq, by rwa [hq,hp], by rwa [hpq], by rwa [hp,hq]⟩

private theorem quarterSquare {p q u v y : Nat}
    (h : 2*(p*q) = y^2) (k : 2*(u*v)=q) : p*(u*v) = (y/2)^2 := by
  have e : 2*(y/2)=y := by have := squareModFour y; omega
  apply Nat.mul_left_cancel (by decide : 0 < 4)
  calc
    4*(p*(u*v)) = 2*(p*(2*(u*v))) := by grind
    _ = y^2 := by rw [k,h]
    _ = 4*(y/2)^2 := by
      calc
        y^2 = (2*(y/2))^2 := by rw [e]
        _ = _ := by grind

private theorem componentsPositive {p q a : Nat} (h : 2*(p*q)=a^2)
    (ha : 0<a) : 0<p ∧ 0<q := by
  have h' : 0 < a^2 := Nat.pow_pos ha
  have h0 : p*q ≠ 0 := by omega
  rw [ne_eq, Nat.mul_eq_zero] at h0
  omega

private theorem descendOdd {x y z : Nat} (hx : x % 2 = 1) (hy : 0 < y)
    (g : x.gcd y = 1) (h : x^4 + y^4 = z^2) :
    ∃ r s t : Nat, 0 < r ∧ 0 < s ∧ r.gcd s = 1 ∧ r^4 + s^4 = t^2 ∧ t < z := by
  have he : x^2 % 2 = 1 := by have := squareModFour x; omega
  obtain ⟨p,q,gpq,hp,hq,hz⟩ := pythagorean he (squareGcdBoth g) (c := z) (by grind)
  have gxq : x.gcd q = 1 := by
    have dx := Nat.gcd_dvd_left x q
    have dq := Nat.gcd_dvd_right x q
    have dp : x.gcd q ∣ p^2 := by
      rw [← hp, Nat.pow_two, Nat.pow_two]
      exact Nat.dvd_add (Nat.dvd_mul_right_of_dvd dx _) (Nat.dvd_mul_right_of_dvd dq _)
    exact factorOfOne (squareGcdLeft gpq) dp dq
  obtain ⟨u,v,guv,_,huv,hpuv⟩ := pythagorean hx gxq hp
  have g' : p.gcd (u*v) = 1 := by
    have d := Nat.gcd_dvd_right p (u*v)
    exact factorOfOne gpq (Nat.gcd_dvd_left _ _) (by
      rw [← huv]
      exact Nat.dvd_mul_left_of_dvd d _)
  obtain ⟨t,k,ht,hk,_⟩ := bothSquares g' (quarterSquare hq huv)
  obtain ⟨r,s,hr,hs,grs⟩ := bothSquares guv hk.symm
  have qpos := (componentsPositive hq hy).2
  have uvpos : u*v ≠ 0 := by omega
  rw [ne_eq,Nat.mul_eq_zero] at uvpos
  have rpos : 0<r := by
    cases r with
    | zero => simp at hr; omega
    | succ => omega
  have spos : 0<s := by
    cases s with
    | zero => simp at hs; omega
    | succ => omega
  have tle := Nat.le_self_pow (by decide : 2 ≠ 0) t
  have ple := Nat.le_self_pow (by decide : 2 ≠ 0) p
  have qle := Nat.le_self_pow (by decide : 2 ≠ 0) q
  refine ⟨r,s,t,rpos,spos,grs,?_,by omega⟩
  rw [ht, ← hpuv, ← hr, ← hs]
  grind

/-- Fermat's infinite descent, in the primitive form needed here. -/
theorem noQuartic (x y z : Nat) (hx : 0<x) (hy : 0<y)
    (g : x.gcd y = 1) (h : x^4+y^4=z^2) : False := by
  induction z using Nat.strongRecOn generalizing x y with
  | ind z ih =>
    have descent : ∃ r s t : Nat, 0 < r ∧ 0 < s ∧ r.gcd s = 1 ∧
        r^4 + s^4 = t^2 ∧ t < z := by
      by_cases xo : x % 2 = 1
      · exact descendOdd xo hy g h
      have yo : y % 2 = 1 := by
        by_cases ye : y % 2 = 0
        · have := factorOfOne (d := 2) g (Nat.dvd_of_mod_eq_zero (by omega))
            (Nat.dvd_of_mod_eq_zero ye)
          omega
        · omega
      exact descendOdd yo hx (by rwa [Nat.gcd_comm]) (by rwa [Nat.add_comm])
    obtain ⟨r,s,t,hr,hs,grs,he,lt⟩ := descent
    exact ih t lt r s hr hs grs he

/-- The positive-factor obstruction in a denominator-cleared hyperelliptic equation. -/
theorem noPositiveFactor {A b w : Nat} (ha : 0<A) (hb : 0<b) (g : A.gcd b = 1)
    (h : A*(A^2+b^4) = w^2) : False := by
  have gc : A.gcd (A^2+b^4) = 1 := by
    have d := Nat.gcd_dvd_left A (A^2+b^4)
    have db : A.gcd (A^2+b^4) ∣ b^4 :=
      (Nat.dvd_add_iff_right (by simpa only [Nat.pow_two] using Nat.dvd_mul_right_of_dvd d A)).mpr
        (Nat.gcd_dvd_right _ _)
    have g4 : A.gcd (b^4) = 1 := by
      have h4 : b^4 = (b^2)^2 := by grind
      rw [h4]
      exact squareGcdRight (squareGcdRight g)
    exact factorOfOne g4 d db
  obtain ⟨x,z,he,hz,_⟩ := bothSquares gc h
  have xp : 0 < x := by
    cases x with
    | zero => simp at he; omega
    | succ => omega
  have gp : x.gcd b = 1 := by
    refine factorOfOne g ?_ (Nat.gcd_dvd_right _ _)
    rw [← he, Nat.pow_two]
    exact Nat.dvd_mul_right_of_dvd (Nat.gcd_dvd_left _ _) _
  apply noQuartic x b z xp hb gp
  rw [hz, ← he]
  grind

private theorem sqNonneg (x : Int) : 0 ≤ x^2 := by
  rcases Int.natAbs_eq x with h|h
  · exact Int.pow_nonneg (by omega)
  · calc
      0 ≤ (x.natAbs : Int)^2 := Int.pow_nonneg (by omega)
      _ = _ := by grind

private theorem absGcd {a b d : Int} (g : a.natAbs.gcd b.natAbs = 1) :
    (a^2+d*b^2).natAbs.gcd b.natAbs = 1 := by
  let m := (a^2+d*b^2).natAbs.gcd b.natAbs
  have hb : m ∣ b.natAbs := Nat.gcd_dvd_right _ _
  have hf : m ∣ (a^2+d*b^2).natAbs := Nat.gcd_dvd_left _ _
  have hb' : (m : Int) ∣ b := Int.natAbs_dvd_natAbs.mp (by simpa using hb)
  have hf' : (m : Int) ∣ a^2+d*b^2 := Int.natAbs_dvd_natAbs.mp (by simpa using hf)
  have ht : (m : Int) ∣ d*b^2 := by
    obtain ⟨k,hk⟩ := hb'
    exact ⟨d*(m:Int)*k^2, by grind⟩
  have hs : (m : Int) ∣ a^2 := by simpa using Int.dvd_sub hf' ht
  have hs' : m ∣ a.natAbs^2 := by
    simpa [Int.natAbs_pow] using Int.natAbs_dvd_natAbs.mpr hs
  exact factorOfOne (squareGcdLeft g) hs' hb

/-- Integer form for the affine chart, with x=a/b in lowest terms and w=b³y. -/
theorem affine_iff (d a b w : Int) (hb : b ≠ 0) (g : a.natAbs.gcd b.natAbs = 1) :
    w^2 = (a^2+d*b^2)*((a^2+d*b^2)^2+b^4) ↔ a^2+d*b^2 = 0 ∧ w=0 := by
  constructor
  · intro h
    have he : a^2+d*b^2 = 0 := by
      apply Classical.byContradiction
      intro ne
      have h4 : 0 ≤ b^4 := by
        rw [show b^4=(b^2)^2 by grind]
        exact sqNonneg _
      have H := congrArg Int.natAbs h.symm
      rw [Int.natAbs_mul, Int.natAbs_add_of_nonneg (sqNonneg _) h4,
          Int.natAbs_pow, Int.natAbs_pow, Int.natAbs_pow] at H
      exact noPositiveFactor (Int.natAbs_pos.mpr ne) (Int.natAbs_pos.mpr hb)
        (absGcd g) H
    refine ⟨he, ?_⟩
    rw [he,Int.zero_mul] at h
    exact Classical.byContradiction (fun hw => Int.pow_ne_zero hw h)
  · rintro ⟨hf,hw⟩
    rw [hf,hw]
    simp

private theorem natSquare {m n c : Nat} (hn : n ≠ 0)
    (he : m ^ 2 = c * n ^ 2) : ∃ t : Nat, t ^ 2 = c := by
  let k := m.gcd n
  obtain ⟨r,hr⟩ : k ∣ m := Nat.gcd_dvd_left _ _
  obtain ⟨s,hs⟩ : k ∣ n := Nat.gcd_dvd_right _ _
  have kp : 0 < k := by
    have hk : k ≠ 0 := by
      intro hz
      rw [hz, Nat.zero_mul] at hs
      contradiction
    omega
  have g : r.gcd s = 1 := by
    apply Nat.mul_left_cancel kp
    rw [← Nat.gcd_mul_left, ← hr, ← hs, Nat.mul_one]
  have h : r^2 = c*s^2 := by
    apply Nat.mul_left_cancel (Nat.pow_pos kp : 0 < k ^ 2)
    rw [hr, hs, Nat.mul_pow, Nat.mul_pow] at he
    rw [Nat.mul_left_comm c] at he
    exact he
  have so : s^2 = 1 := factorOfOne (squareGcdBoth g)
    (by rw [h]; exact Nat.dvd_mul_left _ _) (Nat.dvd_refl _)
  exact ⟨r,by simpa [so] using h⟩

private theorem vanishingFactor {d a b u v : Int}
    (hb : b ≠ 0) (hv : v ≠ 0) (g : a.natAbs.gcd b.natAbs = 1)
    (h : (u*b^3)^2 = ((a^2+d*b^2)*((a^2+d*b^2)^2+b^4))*v^2) :
    a^2+d*b^2=0 := by
  apply Classical.byContradiction
  intro ne
  have h4 : 0 ≤ b^4 := by
    rw [show b^4=(b^2)^2 by grind]
    exact sqNonneg _
  have H := congrArg Int.natAbs h
  rw [Int.natAbs_pow, Int.natAbs_mul _ (v^2), Int.natAbs_mul (a^2+d*b^2),
    Int.natAbs_add_of_nonneg (sqNonneg _) h4,
    Int.natAbs_pow, Int.natAbs_pow, Int.natAbs_pow] at H
  obtain ⟨w,hw⟩ := natSquare (Int.natAbs_ne_zero.mpr hv) H
  exact noPositiveFactor (Int.natAbs_pos.mpr ne) (Int.natAbs_pos.mpr hb) (absGcd g) hw.symm

/-- With x=a/b reduced and y=u/v arbitrary, this is exactly the cleared curve
equation. Its solutions have b=±1, a²=−d and u=0. -/
theorem rational_iff (d a b u v : Int) (hb : b ≠ 0) (hv : v ≠ 0)
    (g : a.natAbs.gcd b.natAbs = 1) :
    (u*b^3)^2 = ((a^2+d*b^2)*((a^2+d*b^2)^2+b^4))*v^2 ↔
    (b=1 ∨ b = -1) ∧ a^2 = -d ∧ u = 0 := by
  constructor
  · intro h
    have hz := vanishingFactor hb hv g h
    have hu : u = 0 := by
      rw [hz, Int.zero_mul, Int.zero_mul] at h
      apply Classical.byContradiction
      intro ne
      exact Int.pow_ne_zero (Int.mul_ne_zero ne (Int.pow_ne_zero hb)) h
    have hb1 : b.natAbs = 1 := by
      have G := absGcd (d := d) g
      simpa [hz] using G
    have be : b=1 ∨ b = -1 := by omega
    refine ⟨be,?_,hu⟩
    rcases be with h1|h1 <;> rw [h1] at hz <;> grind
  · rintro ⟨h1,h2,h3⟩
    rcases h1 with e|e <;> rw [e,h2,h3] <;> grind

/-- Rational solutions in the infinity chart at t=0, with Y=u/v. -/
theorem infinity_iff (d u v : Int) :
    u^2 = ((1+d*(0:Int)^2)*((1+d*(0:Int)^2)^2+0^4))*v^2 ↔
    u=v ∨ u = -v := by
  simp only [show (1+d*(0:Int)^2)*((1+d*(0:Int)^2)^2+0^4)=1 by simp, Int.one_mul]
  constructor
  · intro h
    have he : (u-v)*(u+v) = 0 := by grind
    have := Int.mul_eq_zero.mp he
    omega
  · rintro (h|h) <;> grind

#print axioms noQuartic
#print axioms affine_iff
#print axioms rational_iff
#print axioms infinity_iff
end MordellFamily
