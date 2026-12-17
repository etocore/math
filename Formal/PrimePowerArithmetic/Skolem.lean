import Std

/-!
A sufficient, executable certificate for a finite zero set of an integer
linear recurrence. Coefficients are newest first, states oldest first.
Only the transient is evaluated over the integers when decoding a certificate.
-/

namespace ModularSkolem

abbrev State := List Int

def start (c u : State) : State :=
  (List.range c.length).map fun i => u.getD i 0

def dot (a v : State) : Int := (List.zipWith (· * ·) a v).sum

def step (c v : State) : State :=
  if c.isEmpty then [] else v.tail ++ [dot c v.reverse]

def orbit (c u : State) : Nat → State
  | 0 => start c u
  | n+1 => step c (orbit c u n)

def term (c u : State) (n : Nat) : Int := (orbit c u n).headD 0

def reduce (m : Nat) (v : State) : State := v.map (fun z => z % (m : Int))

def residue (c u : State) (m : Nat) : Nat → State
  | 0 => reduce m (start c u)
  | n+1 => reduce m (step c (residue c u m n))

theorem dot_reduce (a v : State) (m : Nat) :
    dot a (reduce m v) % (m : Int) = dot a v % (m : Int) := by
  induction a generalizing v with
  | nil => simp [dot]
  | cons z a ih =>
    cases v with
    | nil => simp [dot,reduce]
    | cons y v =>
      change (z * (y % (m : Int)) + dot a (reduce m v)) % (m : Int) =
             (z * y + dot a v) % (m : Int)
      rw [Int.add_emod, Int.add_emod (z*y) (dot a v), ih, Int.mul_emod,
          Int.emod_emod, ← Int.mul_emod]

theorem step_reduce (c v : State) (m : Nat) :
    reduce m (step c (reduce m v)) = reduce m (step c v) := by
  have twice : reduce m (reduce m v) = reduce m v := by
    simp [reduce, List.map_map, Function.comp_def]
  have tail : reduce m (reduce m v).tail = reduce m v.tail := by
    unfold reduce at *
    rw [List.map_tail, twice, List.map_tail]
  have rev : (reduce m v).reverse = reduce m v.reverse := by
    simp [reduce]
  unfold step
  split
  · rfl
  · rw [rev]
    have hs := dot_reduce c v.reverse m
    unfold reduce at *
    simp only [List.map_append, tail, List.map_cons, List.map_nil,
               hs]

theorem residue_orbit (c u : State) (m n : Nat) :
    residue c u m n = reduce m (orbit c u n) := by
  induction n with
  | zero => rfl
  | succ n ih => rw [residue, ih, step_reduce, orbit]

theorem head_residue (c u : State) (m n : Nat) :
    (residue c u m n).headD 0 = term c u n % (m : Int) := by
  rw [residue_orbit]
  unfold term reduce
  cases orbit c u n <;> simp

/-- A positive loop length, a repeated entire modular state, and
no modular zero anywhere in one full pass around the loop. -/
def tailCert (c u : State) (m b q : Nat) : Bool :=
  decide (2 ≤ m) && decide (0 < q) &&
  decide (residue c u m (b+q) = residue c u m b) &&
  (List.range q).all (fun i => decide ((residue c u m (b+i)).headD 0 ≠ 0))

def prefixZeros (c u : State) (b : Nat) : List Nat :=
  (List.range b).filter fun n => decide (term c u n = 0)

theorem repeat_state {c u : State} {m b q : Nat}
    (h : residue c u m (b+q) = residue c u m b) (i : Nat) :
    residue c u m (b+q+i) = residue c u m (b+i) := by
  induction i with
  | zero => exact h
  | succ i ih => rw [← Nat.add_assoc, ← Nat.add_assoc b i 1, residue, residue, ih]

theorem tail_sound_mod {c u : State} {m b q : Nat}
    (h : tailCert c u m b q = true) {n : Nat} (hn : b ≤ n) :
    term c u n % (m : Int) ≠ 0 := by
  simp only [tailCert, Bool.and_eq_true, decide_eq_true_eq,
    List.all_eq_true, List.mem_range] at h
  obtain ⟨⟨⟨_,hq⟩,hrep⟩,hpass⟩ := h
  have hsafe (i : Nat) : (residue c u m (b+i)).headD 0 ≠ 0 := by
    induction i using Nat.strongRecOn with
    | ind i ih =>
      by_cases hi : i < q
      · exact hpass i hi
      · rw [show b+i = b+q+(i-q) by omega, repeat_state hrep]
        exact ih (i-q) (by omega)
  have hw := hsafe (n-b)
  rw [show b+(n-b) = n by omega, head_residue] at hw
  exact hw

theorem tail_sound {c u : State} {m b q : Nat}
    (h : tailCert c u m b q = true) {n : Nat} (hn : b ≤ n) :
    term c u n ≠ 0 := by
  have hw := tail_sound_mod h hn
  intro hz
  simp [hz] at hw

theorem complete_zero_set {c u : State} {m b q : Nat}
    (h : tailCert c u m b q = true) (n : Nat) :
    term c u n = 0 ↔ n ∈ prefixZeros c u b := by
  simp only [prefixZeros, List.mem_filter, List.mem_range, decide_eq_true_eq]
  constructor
  · intro hzero
    have : ¬ b ≤ n := fun hle => tail_sound h hle hzero
    exact ⟨by omega, hzero⟩
  · exact fun hp => hp.2

theorem certified_decision {c u : State} {m b q : Nat}
    (h : tailCert c u m b q = true) :
    (∃ n, term c u n = 0) ↔ (prefixZeros c u b).isEmpty = false := by
  simp only [complete_zero_set h]
  cases prefixZeros c u b <;> simp

theorem witnessed_zero {c u : State} {n : Nat}
    (h : decide (term c u n = 0) = true) : ∃ k, term c u k = 0 :=
  ⟨n, of_decide_eq_true h⟩


/- An example with a transient and a true zero at index one. -/
theorem one_hit (n : Nat) : term [1,0,0] [5,0,7] n = 0 ↔ n = 1 := by
  have h : tailCert [1,0,0] [5,0,7] 2 2 1 = true := by decide
  rw [complete_zero_set h]
  have h' : prefixZeros [1,0,0] [5,0,7] 2 = [1] := by decide
  simp [h']

/- This 4-term recurrence is separated modulo 6 but not at any
individual prime power, even when an arbitrary prefix can be discarded. -/
def coeff : State := [0,2,0,-1]
def initial : State := [1,1,3,4]
def zig (i : Nat) : Int := term coeff initial i

theorem zig_cert : tailCert coeff initial 6 0 12 = true := by decide

theorem zig_no_zero (n : Nat) : zig n ≠ 0 :=
  tail_sound zig_cert (Nat.zero_le n)

theorem zig_state (k : Nat) :
    orbit coeff initial (2*k) =
      [2*(k : Int)+1,3*(k : Int)+1,2*(k : Int)+3,3*(k : Int)+4] := by
  induction k with
  | zero => rfl
  | succ k ih =>
    rw [show 2*(k+1) = 2*k+1+1 by omega, orbit, orbit, ih]
    simp [step, coeff, dot]
    <;> omega

theorem zig_even (k : Nat) : zig (2*k) = 2*(k : Int)+1 := by
  simp [zig,term,zig_state]

theorem zig_odd (k : Nat) : zig (2*k+1) = 3*(k : Int)+1 := by
  unfold zig term
  rw [orbit, zig_state]
  rfl

theorem zig_mod6 (n : Nat) : ¬ (6 : Int) ∣ zig n := by
  intro h
  have h6 := Int.emod_eq_zero_of_dvd h
  by_cases he : n%2 = 0
  · rw [show n = 2*(n/2) by omega, zig_even] at h6; omega
  · rw [show n = 2*(n/2)+1 by omega, zig_odd] at h6; omega

/-- The modular tail obstruction vanishes precisely at multiples of six. -/
theorem zig_sharp (m : Nat) :
    (∃ b : Nat, ∀ n ≥ b, ¬ (m : Int) ∣ zig n) ↔ 6 ∣ m := by
  constructor
  · rintro ⟨b,hb⟩
    by_cases hz : m = 0
    · simp [hz]
    have hge : b ≤ m*b := Nat.le_mul_of_pos_left b (by omega)
    by_cases he : m%2 = 0
    · by_cases ht : m%3 = 0
      · exact Nat.dvd_of_mod_eq_zero (by omega)
      · have ex : ∃ t r : Nat, 3*t+1 = m*r := by
          by_cases h1 : m%3 = 1
          · exact ⟨m/3,1,by omega⟩
          · exact ⟨(2*m)/3,2,by omega⟩
        obtain ⟨t,r,h⟩ := ex
        apply False.elim
        apply hb (2*(t+m*b)+1) (by omega)
        rw [zig_odd]
        refine ⟨((r+3*b : Nat) : Int), ?_⟩
        have heq : 3*(t+m*b)+1 = m*(r+3*b) := by grind
        exact_mod_cast heq
    · apply False.elim
      apply hb (2*(m/2+m*b)) (by omega)
      rw [zig_even]
      refine ⟨((1+2*b : Nat) : Int), ?_⟩
      have heq : 2*(m/2+m*b)+1 = m*(1+2*b) := by
        have h : 2*(m/2)+1 = m := by omega
        grind
      exact_mod_cast heq
  · intro h
    have hm : (6 : Int) ∣ (m : Int) := Int.natCast_dvd_natCast.mpr h
    exact ⟨0, fun n _ d => zig_mod6 n (Int.dvd_trans hm d)⟩


theorem zig_exact_cert (m : Nat) (hm : 2 ≤ m) :
    tailCert coeff initial m 0 (2*m) = true ↔ 6 ∣ m := by
  constructor
  · intro h
    exact (zig_sharp m).mp ⟨0, fun _ hn dv =>
      tail_sound_mod h hn (Int.emod_eq_zero_of_dvd dv)⟩
  · intro h
    simp only [tailCert, Bool.and_eq_true, decide_eq_true_eq, Nat.zero_add,
      List.all_eq_true, List.mem_range]
    refine ⟨⟨⟨hm,by omega⟩,?_⟩,?_⟩
    · rw [residue_orbit, residue_orbit, zig_state]
      have hstart : orbit coeff initial 0 = [1,1,3,4] := rfl
      rw [hstart]
      simp only [reduce, List.map_cons, List.map_nil, Int.mul_add_emod_self_right]
    · intro i _ hz
      rw [head_residue] at hz
      have hd := Int.dvd_of_emod_eq_zero hz
      have h6 : (6 : Int) ∣ (m : Int) := Int.natCast_dvd_natCast.mpr h
      exact zig_mod6 i (Int.dvd_trans h6 hd)


theorem zig_prime_power_hits (p k b : Nat) (_hp : 1 < p)
    (hprime : ∀ d : Nat, d ∣ p → d = 1 ∨ d = p) :
    ∃ n ≥ b, (↑(p^k) : Int) ∣ zig n := by
  apply Classical.byContradiction
  intro hn
  have h6 := (zig_sharp (p^k)).mp
    ⟨b,fun n hle dv => hn ⟨n,hle,dv⟩⟩
  have h0 : p^k % 6 = 0 := Nat.mod_eq_zero_of_dvd h6
  by_cases he : 2 ∣ p
  · have eq : p = 2 := by
      rcases hprime 2 he with h|h <;> omega
    have ht (i : Nat) : p^i % 3 ≠ 0 := by
      induction i with
      | zero => simp
      | succ i ih =>
        rw [Nat.pow_succ, eq] at *
        omega
    have := ht k; omega
  · have hodd : p % 2 = 1 := by
      by_cases h : p % 2 = 0
      · exact False.elim (he (Nat.dvd_of_mod_eq_zero h))
      · omega
    have ht (i : Nat) : p^i % 2 = 1 := by
      induction i with
      | zero => simp
      | succ i ih =>
        rw [Nat.pow_succ, Nat.mul_mod, ih, hodd]
    have := ht k; omega

/-- An obstruction to completeness. Every modulus admits arbitrarily
late hits on the sequence 1, 2, 3, ... and no term is zero. -/
theorem linear_state (n : Nat) :
    orbit [2,-1] [1,2] n = [(n : Int)+1,(n : Int)+2] := by
  induction n with
  | zero => rfl
  | succ n h =>
    rw [orbit,h]
    simp [step,dot]
    <;> omega

theorem linear_term (n : Nat) : term [2,-1] [1,2] n = (n : Int)+1 := by
  simp [term,linear_state]

theorem incomplete :
    (∀ n, term [2,-1] [1,2] n ≠ 0) ∧
    (∀ m b q, tailCert [2,-1] [1,2] m b q = false) := by
  constructor
  · intro n; rw [linear_term]; omega
  · intro m b q
    apply Bool.eq_false_iff.mpr
    intro h
    have hm : 2 ≤ m := by
      have h' := h
      simp only [tailCert, Bool.and_eq_true, decide_eq_true_eq] at h'
      exact h'.1.1.1
    have hge : b+1 ≤ m*(b+1) := Nat.le_mul_of_pos_left _ (by omega)
    have hmod := tail_sound_mod h (n := m*(b+1)-1) (by omega)
    rw [linear_term] at hmod
    apply hmod
    apply Int.emod_eq_zero_of_dvd
    refine ⟨↑(b+1),?_⟩
    rw [← Int.natCast_mul]
    omega

#print axioms complete_zero_set
#print axioms certified_decision
#print axioms witnessed_zero
#print axioms one_hit
#print axioms zig_no_zero
#print axioms zig_sharp
#print axioms zig_exact_cert
#print axioms zig_prime_power_hits
#print axioms incomplete
end ModularSkolem

