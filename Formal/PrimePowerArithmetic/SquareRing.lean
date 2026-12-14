import Std

/-!
Reconstruct arithmetic using only order and a directed odd-square step.
All existentially quantified point variables range over Int. Shift and
Adjust unroll finitely, and never quantify over integers as path lengths.
The numerical definitions below the Language section are used for proofs.
-/
namespace SquareRing

section Language
variable (D L : Int → Int → Prop)

def Next (x y : Int) := L x y ∧ ¬ ∃ t, L x t ∧ L t y

def Shift : Nat → Int → Int → Prop
  | 0, x, y => x = y
  | n+1, x, y => ∃ t, Shift n x t ∧ Next L t y

/-- Two consecutive forward steps from s. -/
def Before (x y s : Int) :=
  L x y ∧ D s x ∧ D s y ∧ ¬ ∃ t, L x t ∧ L t y ∧ D s t

/-- Two consecutive backward steps from s. -/
def After (x y s : Int) :=
  L x y ∧ D x s ∧ D y s ∧ ¬ ∃ t, L x t ∧ L t y ∧ D t s

def Left (x y z : Int) :=
  ∃ y₁ y₂ s₁ s₂ t, Shift L 8 y y₁ ∧ Shift L 8 y₁ y₂ ∧
    Before D L x y₁ s₁ ∧ Before D L x y₂ s₂ ∧ Shift L 8 s₂ t ∧ After D L t s₁ z

def Mirror8 (x y z : Int) :=
  (x = y ∧ z = x) ∨ Left D L x y z ∨ Left D L x z y

def Adjust : Nat → Int → Int → Int → Prop
  | 0, x, y, z => Mirror8 D L x y z
  | n+1, x, y, z => Mirror8 D L x y z ∨
      ∃ t w, Next L y t ∧ Next L w z ∧ Adjust n x t w

def Mirror (x y z : Int) := Adjust D L 7 x y z

def Add (a b c : Int) :=
  ∃ t u v, Mirror D L b 0 t ∧ Mirror D L 0 t u ∧
    Mirror D L a u v ∧ Mirror D L c 0 v

def Fourfold (x z : Int) := ∃ y, Add D L x x y ∧ Add D L y y z

def Sq (x y : Int) :=
  ∃ n t u v w s a b c, (n = x ∨ Mirror D L 0 x n) ∧ ¬ L n 0 ∧
    Next L n t ∧ Fourfold D L t u ∧ Add D L u u v ∧ Before D L 0 v s ∧
    Fourfold D L y w ∧ Fourfold D L n a ∧ Add D L w a b ∧ Next L b c ∧
    Add D L s c 0

def Mul (a b c : Int) :=
  ∃ x y z t u v, Sq D L a x ∧ Sq D L b y ∧ Add D L a b t ∧
    Sq D L t z ∧ Add D L x y u ∧ Add D L c c v ∧ Add D L u v z
end Language

def oddSq (i : Int) : Int := (2*i+1)*(2*i+1)
def Jump (x y : Int) := ∃ i : Int, 0 ≤ i ∧ y-x = oddSq i

private theorem inc {i j : Int} (hi : 0 ≤ i) (h : i < j) : oddSq i < oddSq j := by
  have h1 := Int.mul_pos (show 0 < j-i by omega) (show 0 < j+i+1 by omega)
  have h2 : oddSq j - oddSq i = 4*((j-i)*(j+i+1)) := by unfold oddSq; grind
  omega

private theorem reflect_le {i j : Int} (hj : 0 ≤ j) (h : oddSq i ≤ oddSq j) : i ≤ j := by
  apply Classical.byContradiction
  intro hn
  have bad : j < i := by omega
  exact (Int.not_lt_of_ge h) (inc hj bad)

theorem next_iff (x y : Int) : Next (· < ·) x y ↔ y=x+1 := by
  constructor
  · rintro ⟨h,k⟩
    apply Classical.byContradiction
    intro bad
    exact k ⟨x+1, by omega, by omega⟩
  · rintro rfl
    exact ⟨by omega, by rintro ⟨t,h,g⟩; omega⟩

theorem shift_iff (n : Nat) (x y : Int) : Shift (· < ·) n x y ↔ y=x+n := by
  induction n generalizing y with
  | zero => simp [Shift,eq_comm]
  | succ n ih =>
    simp only [Shift, ih, next_iff]
    constructor
    · rintro ⟨t,h,g⟩
      omega
    · intro h
      exact ⟨x+n,rfl,by omega⟩

theorem before_iff (x y s : Int) :
    Before Jump (· < ·) x y s ↔ ∃ i : Int, 0 ≤ i ∧ y-x=8*(i+1) ∧ x-s=oddSq i := by
  unfold Before Jump
  constructor
  · rintro ⟨h,⟨i,hi,ei⟩,⟨j,hj,ej⟩,hn⟩
    have ij := reflect_le hj (show oddSq i ≤ oddSq j by omega)
    have eq : j = i+1 := by
      by_cases hj' : i+1<j
      · have l := inc hi (show i<i+1 by omega)
        have u := inc (by omega : 0≤i+1) hj'
        exact False.elim (hn ⟨s+oddSq (i+1), by omega,by omega,i+1,by omega,by omega⟩)
      · have : i ≠ j := by intro he; subst j; omega
        omega
    subst j
    exact ⟨i,hi,by unfold oddSq at *; grind,ei⟩
  · rintro ⟨i,hi,h,ei⟩
    have ej : y-s = oddSq (i+1) := by unfold oddSq at *; grind
    refine ⟨by omega,⟨i,hi,ei⟩,⟨i+1,by omega,ej⟩,?_⟩
    rintro ⟨t,l,u,j,hj,e⟩
    have ij := reflect_le hj (show oddSq i ≤ oddSq j by omega)
    have ji := reflect_le (by omega : 0 ≤ i+1) (show oddSq j ≤ oddSq (i+1) by omega)
    rcases (show j=i ∨ j=i+1 by omega) with rfl|rfl <;> omega

theorem after_iff (x y s : Int) :
    After Jump (· < ·) x y s ↔ ∃ i : Int, 0 ≤ i ∧ y-x=8*(i+1) ∧ s-y=oddSq i := by
  have rev : After Jump (· < ·) x y s ↔ Before Jump (· < ·) (-y) (-x) (-s) := by
    have step (a b : Int) : Jump (-a) (-b) ↔ Jump b a := by
      unfold Jump
      rw [show -b- -a=a-b by omega]
    unfold Before After
    rw [step,step]
    constructor
    · rintro ⟨h,u,v,k⟩
      refine ⟨by omega,v,u,?_⟩
      rintro ⟨t,ht,ht',e⟩
      exact k ⟨-t,by omega,by omega,(step _ _).mp (by simpa using e)⟩
    · rintro ⟨h,u,v,k⟩
      refine ⟨by omega,v,u,?_⟩
      rintro ⟨t,ht,ht',e⟩
      exact k ⟨-t,by omega,by omega,(step _ _).mpr e⟩
  rw [rev,before_iff,show -x- -y=y-x by omega,show -y- -s=s-y by omega]

theorem left_iff (x y z : Int) :
    Left Jump (· < ·) x y z ↔ x < y ∧ (y-x)%8=0 ∧ z=2*x-y := by
  unfold Left
  simp only [shift_iff,before_iff,after_iff]
  constructor
  · rintro ⟨y₁,y₂,s₁,s₂,t,e₁,e₂,⟨i,hi,di,ei⟩,⟨j,_,dj,ej⟩,et,k,_,dk,ek⟩
    have hj : j = i+1 := by omega
    subst j
    have delta : s₁-t=8*i := by unfold oddSq at *; grind
    have eq : i = k+1 := by omega
    subst i
    refine ⟨by omega,by omega,?_⟩
    have : z=x-8*(k+1) := by unfold oddSq at *; grind
    omega
  · rintro ⟨lt,dv,rfl⟩
    let i := (y-x)/8
    have hi : 1 ≤ i := by unfold i; omega
    have eq : y=x+8*i := by unfold i; omega
    refine ⟨y+8,y+16,x-oddSq i,x-oddSq (i+1),x-oddSq (i+1)+8,by omega,by omega,
      ⟨i,by omega,by omega,by omega⟩,⟨i+1,by omega,by omega,by omega⟩,by omega,
      i-1,by omega,?_,?_⟩ <;> unfold oddSq <;> grind

theorem mirror8_iff (x y z : Int) :
    Mirror8 Jump (· < ·) x y z ↔ (y-x)%8=0 ∧ z=2*x-y := by
  simp only [Mirror8,left_iff]
  omega

theorem adjust_iff (n : Nat) (x y z : Int) :
    Adjust Jump (· < ·) n x y z ↔
       (∃ i : Nat, i ≤ n ∧ (y+i-x)%8=0) ∧ z=2*x-y := by
  induction n generalizing y z with
  | zero =>
    rw [Adjust,mirror8_iff]
    simp
  | succ n ih =>
    rw [Adjust,mirror8_iff]
    constructor
    · rintro (⟨h,e⟩|⟨t,w,ht,hw,k⟩)
      · exact ⟨⟨0,by omega,by omega⟩,e⟩
      · rw [next_iff] at ht hw
        obtain ⟨⟨i,hi,di⟩,he⟩ := (ih t w).mp k
        exact ⟨⟨i+1,by omega,by omega⟩,by omega⟩
    · rintro ⟨⟨i,hi,di⟩,e⟩
      cases i with
      | zero => exact .inl ⟨by omega,e⟩
      | succ i =>
        refine .inr ⟨y+1,z-1,(next_iff ..).mpr rfl,(next_iff ..).mpr (by omega),
          (ih ..).mpr ⟨⟨i,by omega,by omega⟩,by omega⟩⟩

theorem mirror_iff (x y z : Int) :
    Mirror Jump (· < ·) x y z ↔ z=2*x-y := by
  rw [Mirror,adjust_iff]
  exact ⟨And.right,fun e => ⟨⟨((x-y)%8).toNat,by omega,by omega⟩,e⟩⟩

theorem add_iff (a b c : Int) : Add Jump (· < ·) a b c ↔ c=a+b := by
  simp only [Add,mirror_iff]
  constructor
  · rintro ⟨t,u,v,h,k,l,j⟩
    omega
  · rintro rfl
    exact ⟨2*b,-2*b,2*(a+b),by omega,by omega,by omega,by omega⟩

theorem fourfold_iff (x z : Int) : Fourfold Jump (· < ·) x z ↔ z=4*x := by
  simp only [Fourfold,add_iff]
  exact ⟨by rintro ⟨y,h,k⟩; omega, fun h => ⟨2*x,by omega,by omega⟩⟩

theorem sq_iff (x y : Int) : Sq Jump (· < ·) x y ↔ y=x*x := by
  simp only [Sq,mirror_iff,next_iff,fourfold_iff,add_iff,before_iff]
  constructor
  · rintro ⟨n,t,u,v,w,s,a,b,c,hn,_,ht,hu,hv,⟨i,_,di,ei⟩,hw,ha,hb,hc,hf⟩
    have : i = n := by omega
    subst i
    unfold oddSq at ei
    rcases hn with hn|hn <;> grind
  · rintro rfl
    obtain ⟨n,hn,he⟩ : ∃ n : Int, (n=x ∨ n=2*0-x) ∧ 0 ≤ n := by
      by_cases h : 0 ≤ x
      · exact ⟨x,.inl rfl,h⟩
      · exact ⟨-x,.inr (by omega),by omega⟩
    refine ⟨n,n+1,4*(n+1),8*(n+1),4*(x*x),-oddSq n,4*n,4*(x*x)+4*n,4*(x*x)+4*n+1,
      hn,by omega,rfl,rfl,by omega,⟨n,he,by omega,by omega⟩,rfl,rfl,rfl,rfl,?_⟩
    unfold oddSq
    rcases hn with hn|hn <;> grind

theorem mul_iff (a b c : Int) : Mul Jump (· < ·) a b c ↔ c=a*b := by
  simp only [Mul,sq_iff,add_iff]
  constructor
  · rintro ⟨x,y,z,t,u,v,hx,hy,ht,hz,hu,hv,h⟩
    subst x y t z u v
    grind
  · rintro rfl
    exact ⟨a*a,b*b,(a+b)*(a+b),a+b,a*a+b*b,a*b+a*b,rfl,rfl,rfl,rfl,rfl,rfl,by grind⟩

#print axioms before_iff
#print axioms after_iff
#print axioms left_iff
#print axioms mirror_iff
#print axioms add_iff
#print axioms sq_iff
#print axioms mul_iff
end SquareRing
