import SquareOrder

/-!
Lagrange's four-square theorem over the integers with Lean Std.
We use a collision of two lists of quadratic residues to represent
a small multiple of a prime. An even multiplier can be halved by
pairing coordinates of like parity. An odd multiplier decreases by
rounding the four coordinates and using the four-square identity.
-/
namespace FourSquares
open PartitionGeometry

def Rep (m : Int) : Prop :=
  ∃ a b c d : Int, m = a*a + b*b + c*c + d*d

theorem product {m n : Int} (hm : Rep m) (hn : Rep n) : Rep (m*n) := by
  obtain ⟨a,b,c,d,rfl⟩ := hm
  obtain ⟨e,f,g,h,rfl⟩ := hn
  exact ⟨a*e+b*f+c*g+d*h, a*f-b*e-c*h+d*g, a*g+b*h-c*e-d*f, a*h-b*g+c*f-d*e,
    by grind⟩

/-- A list indexed by 0 through n cannot take distinct values in [0,n). -/
private theorem pigeon (n : Nat) (f : Nat → Int)
    (hf : ∀ i, i ≤ n → 0 ≤ f i ∧ f i < n)
    (inj : ∀ i j, i < j → j ≤ n → f i ≠ f j) : False := by
  induction n generalizing f with
  | zero =>
    have := hf 0 (by omega)
    omega
  | succ n ih =>
    have last := hf (n+1) (by omega)
    let g : Nat → Int := fun i => if f i = n then f (n+1) else f i
    apply ih g
    · intro i hi
      have hi' := hf i (by omega)
      have ne := inj i (n+1) (by omega) (by omega)
      unfold g
      split <;> omega
    · intro i j lt le
      have i_last := inj i (n+1) (by omega) (by omega)
      have j_last := inj j (n+1) (by omega) (by omega)
      have ij := inj i j lt (by omega)
      unfold g
      split <;> split <;> omega

private theorem residue_ne {p : Nat} (hp : Prime p) {x y : Int}
    (hx : 0 ≤ x) (lt : x < y) (hy : 2*y < p) : ¬ (p : Int) ∣ y*y-x*x := by
  intro h
  rw [show y*y-x*x = (y-x)*(y+x) by grind] at h
  have hv := Int.natAbs_dvd_natAbs.mpr h
  rw [Int.natAbs_natCast, Int.natAbs_mul] at hv
  have hx' := Nat.not_dvd_of_pos_of_lt (n := (y-x).natAbs) (m := p) (by omega) (by omega)
  have hy' := Nat.not_dvd_of_pos_of_lt (n := (y+x).natAbs) (m := p) (by omega) (by omega)
  exact hy' (removePrime hp hx' hv)

private theorem congr_sub {p a b : Int} (h : a % p = b % p) : p ∣ a-b := by
  rw [Int.dvd_iff_emod_eq_zero, Int.sub_emod, h]
  simp

private theorem collision {p : Nat} (hp : Prime p) (hodd : p%2 = 1) :
    ∃ x y : Int, 0 ≤ x ∧ 0 ≤ y ∧ 2*x < p ∧ 2*y < p ∧ (p : Int) ∣ 1+x*x+y*y := by
  apply Classical.byContradiction
  intro no
  let f : Nat → Int := fun i =>
    (if 2*i < p then (i : Int)*i else -1 - ((p : Int)-i)*(p-i)) % p
  have pp := hp.1
  apply pigeon p f
  · intro i _
    exact ⟨Int.emod_nonneg _ (by omega),Int.emod_lt_of_pos _ (by omega)⟩
  · intro i j lt le eq
    unfold f at eq
    split at eq <;> split at eq
    · exact residue_ne hp (x := i) (y := j) (by omega) (by omega) (by omega)
        (congr_sub eq.symm)
    · have dv := congr_sub eq
      apply no
      refine ⟨i,(p : Int)-j,by omega,by omega,by omega,by omega,?_⟩
      obtain ⟨w,hw⟩ := dv
      exact ⟨w,by omega⟩
    · omega
    · have dv := congr_sub eq.symm
      apply residue_ne hp (x := (p : Int)-j) (y := (p : Int)-i) (by omega) (by omega) (by omega)
      obtain ⟨w,hw⟩ := dv
      exact ⟨w,by omega⟩

private theorem nonneg (x : Int) : 0 ≤ x*x := by
  simpa [Int.pow_succ] using Int.sq_nonneg x

private theorem small {m x : Int} (lo : -m < 2*x) (hi : 2*x < m) :
    4*(x*x) < m*m := by
  have t := Int.mul_pos (show 0 < m+2*x by omega) (show 0 < m-2*x by omega)
  rw [show (m+2*x)*(m-2*x) = m*m - 4*(x*x) by grind] at t
  omega

private theorem start {p : Nat} (hp : Prime p) (hodd : p%2 = 1) :
    ∃ m : Int, 0 < m ∧ m < p ∧ Rep (m*p) := by
  obtain ⟨x,y,hx,hy,sx,sy,n,d⟩ := collision hp hodd
  have h := hp.1
  have pp : 0 < (p : Int) := by omega
  have sq := Int.mul_le_mul (show (2 : Int) ≤ p by omega)
    (show (2 : Int) ≤ p by omega) (by omega) (by omega)
  have s := small (m := p) (x := x) (by omega) sx
  have t := small (m := p) (x := y) (by omega) sy
  have nx := nonneg x
  have ny := nonneg y
  refine ⟨n,?_,?_,1,x,y,0,by rw [Int.mul_comm]; omega⟩
  · exact Int.lt_of_mul_lt_mul_left (a := (p : Int)) (by rw [Int.mul_zero]; omega) (by omega)
  · exact Int.lt_of_mul_lt_mul_left (a := (p : Int)) (by omega) (by omega)

private theorem parity (x : Int) : (x*x)%2 = x%2 := by
  rw [Int.mul_emod]
  have h : x%2 = 0 ∨ x%2 = 1 := by omega
  rcases h with h|h <;> rw [h] <;> decide

private theorem halve_pair (a b : Int) (h : a%2 = b%2) :
    ∃ u v : Int, a*a+b*b = 2*(u*u+v*v) := by
  let u := (a+b)/2
  let v := (a-b)/2
  have e : a = u+v := by unfold u v; omega
  have f : b = u-v := by unfold u v; omega
  refine ⟨u,v,?_⟩
  rw [e,f]
  grind

private theorem paired {z a b c d : Int} (h : 2*z = a*a+b*b+c*c+d*d)
    (e : a%2 = b%2) (f : c%2 = d%2) : Rep z := by
  obtain ⟨u,v,hu⟩ := halve_pair a b e
  obtain ⟨w,t,hw⟩ := halve_pair c d f
  exact ⟨u,v,w,t,by omega⟩

theorem halve {z : Int} (h : Rep (2*z)) : Rep z := by
  obtain ⟨a,b,c,d,h⟩ := h
  have ha := parity a
  have hb := parity b
  have hc := parity c
  have hd := parity d
  by_cases e : a%2 = b%2
  · exact paired h e (by omega)
  by_cases f : a%2 = c%2
  · exact paired (a := a) (b := c) (c := b) (d := d) (by omega) f (by omega)
  exact paired (a := a) (b := d) (c := b) (d := c) (by omega) (by omega) (by omega)

private theorem round {m : Int} (pos : 0 < m) (odd : m%2 = 1) (a : Int) :
    ∃ u r : Int, u = a-m*r ∧ 4*(u*u) < m*m := by
  have lo := Int.emod_nonneg a (show m ≠ 0 by omega)
  have hi := Int.emod_lt_of_pos a pos
  by_cases h : 2*(a%m) < m
  · exact ⟨a%m,a/m,Int.emod_def a m,small (by omega) h⟩
  · refine ⟨a%m-m,a/m+1,?_,small (by omega) (by omega)⟩
    rw [Int.emod_def]
    grind

private theorem descent_identity {m p a b c d : Int}
    (h : m*p = a*a+b*b+c*c+d*d) (e f g i : Int) :
    ∃ n : Int, m*n = (a-m*e)*(a-m*e) + (b-m*f)*(b-m*f) +
      (c-m*g)*(c-m*g) + (d-m*i)*(d-m*i) ∧ Rep (n*p) := by
  let w := a*e+b*f+c*g+d*i
  let r := e*e+f*f+g*g+i*i
  let n := p - 2*w + m*r
  refine ⟨n,?_,p-w, a*f-b*e-c*i+d*g, a*g+b*i-c*e-d*f, a*i-b*g+c*f-d*e,?_⟩
  · calc
      m*n = m*p - 2*m*w + m*m*r := by unfold n; grind
      _ = _ := by rw [h]; unfold w r; grind
  · calc
      n*p = p*p - 2*p*w + (m*p)*r := by unfold n; grind
      _ = _ := by rw [h]; unfold w r; grind

private theorem prime_no_factor {p : Nat} (hp : Prime p) {m : Int} (hm : 1 < m)
    (lt : m < p) : ¬ m ∣ (p : Int) := by
  intro h
  have H := Int.natAbs_dvd_natAbs.mpr h
  rw [Int.natAbs_natCast] at H
  have := hp.2 _ H
  omega

theorem descend_odd {p : Nat} (hp : Prime p) {m : Int} (hm : 1 < m)
    (lt : m < p) (odd : m%2 = 1) (h : Rep (m*p)) :
    ∃ n : Int, 0 < n ∧ n < m ∧ Rep (n*p) := by
  obtain ⟨a,b,c,d,h⟩ := h
  have pos : 0 < m := by omega
  obtain ⟨u,e,he,eu⟩ := round pos odd a
  obtain ⟨v,f,hf,fv⟩ := round pos odd b
  obtain ⟨w,g,hg,gw⟩ := round pos odd c
  obtain ⟨t,i,hi,it⟩ := round pos odd d
  obtain ⟨n,H,hn⟩ := descent_identity h e f g i
  rw [← he,← hf,← hg,← hi] at H
  refine ⟨n,?_,Int.lt_of_mul_lt_mul_left (a := m) (by omega) (by omega),hn⟩
  have nu := nonneg u
  have nv := nonneg v
  have nw := nonneg w
  have nt := nonneg t
  by_cases z : m*n = 0
  · have zero (x : Int) (xzero : x*x = 0) : x = 0 := by
      rcases Int.mul_eq_zero.mp xzero with e|e <;> exact e
    have zu := zero u (by omega)
    have zv := zero v (by omega)
    have zw := zero w (by omega)
    have zt := zero t (by omega)
    have ha : a = m*e := by omega
    have hb : b = m*f := by omega
    have hc : c = m*g := by omega
    have hd : d = m*i := by omega
    have eq : m*p = m * (m * (e*e+f*f+g*g+i*i)) := by
      rw [h,ha,hb,hc,hd]
      grind
    have hx : (p : Int) = m * (e*e+f*f+g*g+i*i) := by
      have tv : m * ((p : Int) - m * (e*e+f*f+g*g+i*i)) = 0 := by
        rw [Int.mul_sub,eq,Int.sub_self]
      rcases Int.mul_eq_zero.mp tv with hh|hh <;> omega
    exact False.elim (prime_no_factor hp hm lt ⟨_,hx⟩)
  · exact Int.lt_of_mul_lt_mul_left (a := m) (by rw [Int.mul_zero]; omega) (by omega)

private theorem descent {p : Nat} (hp : Prime p) (m : Nat) (pos : 0 < m) (lt : m < p)
    (h : Rep ((m : Int)*p)) : Rep p := by
  induction m using Nat.strongRecOn with
  | ind m ih =>
    by_cases one : m = 1
    · simpa [one] using h
    by_cases even : m%2 = 0
    · have e : (m : Int) = 2*((m/2 : Nat) : Int) := by omega
      rw [e,Int.mul_assoc] at h
      exact ih (m/2) (by omega) (by omega) (by omega) (halve h)
    · obtain ⟨n,hn,hlt,H⟩ := descend_odd hp (m := m) (by omega) (by omega) (by omega) h
      exact ih n.toNat (by omega) (by omega) (by omega)
        (by simpa [Int.toNat_of_nonneg (show 0 ≤ n by omega)] using H)

theorem of_prime {p : Nat} (hp : Prime p) : Rep p := by
  by_cases even : p%2 = 0
  · have H := hp.2 2 (by omega)
    have e : p = 2 := by omega
    exact ⟨1,1,0,0,by omega⟩
  · obtain ⟨m,hm,lt,h⟩ := start hp (by omega)
    exact descent hp m.toNat (by omega) (by omega)
      (by simpa [Int.toNat_of_nonneg (show 0 ≤ m by omega)] using h)

theorem of_nat (n : Nat) : Rep n := by
  induction n using Nat.strongRecOn with
  | ind n ih =>
    by_cases smalln : n ≤ 1
    · rcases (show n = 0 ∨ n = 1 by omega) with e|e
      · exact ⟨0,0,0,0,by omega⟩
      · exact ⟨1,0,0,0,by omega⟩
    obtain ⟨p,hp,m,e⟩ := hasPrime (n := n) (by omega)
    have hm : 0 < m := by
      by_cases hz : m = 0
      · rw [hz,Nat.mul_zero] at e
        omega
      · omega
    have lt : m < n := by
      rw [e]
      simpa using Nat.mul_lt_mul_of_pos_right hp.1 hm
    have t := product (of_prime hp) (ih m lt)
    rwa [e,Int.natCast_mul]

/-- This discharges the sole premise in SquareOrder.lt_iff. -/
theorem four : SquareOrder.Four := by
  intro n hn
  have t := of_nat n.toNat
  rw [Int.toNat_of_nonneg hn] at t
  exact t

theorem order_iff (x y : Int) : SquareOrder.Lt x y ↔ x < y :=
  SquareOrder.lt_iff four x y

#print axioms product
#print axioms halve
#print axioms descend_odd
#print axioms of_prime
#print axioms of_nat
#print axioms four
#print axioms order_iff

end FourSquares
