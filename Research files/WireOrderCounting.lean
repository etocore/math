import Std

/-! Self-contained Lean 4.13.0 version of the exact wire-order contraction and
    conservative native finite-precision certificates. No external packages. -/


/-!
Exact signed fraction arithmetic for the native Cauchy kernel.
A pair (n,d) denotes the ordinary fraction n/d. A residue certificate supplies
a nonzero common scale and a denominator invertible modulo three; no division
modulo a nonunit is used.
-/
namespace WireKernel

abbrev Frac := Int × Int

def whole (n : Int) : Frac := (n, 1)
def mul (x y : Frac) : Frac := (x.1*y.1, x.2*y.2)
def add (x y : Frac) : Frac := (x.1*y.2 + y.1*x.2, x.2*y.2)

def HasResidue (x : Frac) (r : Int) : Prop :=
  ∃ g u e : Int, g ≠ 0 ∧ u%3 ≠ 0 ∧ x.1 = g*(r*u + 3*e) ∧ x.2 = g*u

private theorem unit_mul {u v : Int} (hu : u%3 ≠ 0) (hv : v%3 ≠ 0) :
    (u*v)%3 ≠ 0 := by
  rw [Int.mul_emod]
  have u12 : u%3=1 ∨ u%3=2 := by omega
  have v12 : v%3=1 ∨ v%3=2 := by omega
  rcases u12 with h|h <;> rcases v12 with k|k <;> rw [h,k] <;> decide

theorem int_residue (r : Int) : HasResidue (whole r) r := by
  exact ⟨1,1,0,by decide,by decide,by simp [whole],by simp [whole]⟩

theorem mul_residue {x y : Frac} {r s : Int}
    (hx : HasResidue x r) (hy : HasResidue y s) : HasResidue (mul x y) (r*s) := by
  rcases hx with ⟨g,u,e,hg,hu,hx1,hx2⟩
  rcases hy with ⟨h,v,f,hh,hv,hy1,hy2⟩
  refine ⟨g*h, u*v, r*u*f+e*(s*v+3*f), Int.mul_ne_zero hg hh, unit_mul hu hv, ?_, ?_⟩
  · change x.1*y.1 = _
    rw [hx1,hy1]
    simp only [Int.mul_add,Int.add_mul]
    ac_rfl
  · change x.2*y.2 = _
    rw [hx2,hy2]; ac_rfl

theorem add_residue {x y : Frac} {r s : Int}
    (hx : HasResidue x r) (hy : HasResidue y s) : HasResidue (add x y) (r+s) := by
  rcases hx with ⟨g,u,e,hg,hu,hx1,hx2⟩
  rcases hy with ⟨h,v,f,hh,hv,hy1,hy2⟩
  refine ⟨g*h, u*v, e*v+f*u, Int.mul_ne_zero hg hh, unit_mul hu hv, ?_, ?_⟩
  · change x.1*y.2 + y.1*x.2 = _
    rw [hx1,hy1,hx2,hy2]
    simp only [Int.mul_add,Int.add_mul]
    ac_rfl
  · change x.2*y.2 = _
    rw [hx2,hy2]; ac_rfl

/-- For every nonzero signed offset smaller in magnitude than T=3^b,
    cancel a common scale until its denominator is a unit and T retains a three. -/
theorem peel (b : Nat) (j : Int) (hj : j ≠ 0)
    (lo : -((3:Int)^b) < j) (hi : j < (3:Int)^b) :
    ∃ g u e : Int, g ≠ 0 ∧ u%3 ≠ 0 ∧ j = g*u ∧ (3:Int)^b = g*(3*e) := by
  induction b generalizing j with
  | zero => simp at lo hi; omega
  | succ b ih =>
    rw [Int.pow_succ] at lo hi ⊢
    by_cases hd : j%3 = 0
    · have hq : 3*(j/3)=j := by omega
      have b0 : j/3 ≠ 0 := by omega
      obtain ⟨g,u,e,hg,hu,hju,hte⟩ := ih (j/3) b0 (by omega) (by omega)
      refine ⟨3*g,u,e,Int.mul_ne_zero (by decide) hg,hu,?_,?_⟩
      · calc j = 3*(j/3) := hq.symm
             _ = _ := by rw [hju]; ac_rfl
      · rw [hte]; ac_rfl
    · exact ⟨1,j,(3:Int)^b,by decide,hd,by simp,by simp [Int.mul_comm]⟩

/-- Keep the ordinary diagonal factor (j–T)/j; replace it by (−T)/j
    at the removed offset j=k (the numerator's zero-grid factor takes its place). -/
def factor (T k j : Int) : Frac := (if k=j then -T else j-T, j)

theorem factor_residue (b : Nat) (j k : Int) (hj : j≠0)
    (lo : -((3:Int)^b)<j) (hi : j<(3:Int)^b) :
    HasResidue (factor ((3:Int)^b) k j) (if k=j then 0 else 1) := by
  obtain ⟨g,u,e,hg,hu,hj',hT⟩ := peel b j hj lo hi
  by_cases he : k=j
  · refine ⟨g,u,-e,hg,hu,?_,hj'⟩
    simp [factor,he,hT]
  · refine ⟨g,u,-e,hg,hu,?_,hj'⟩
    simp only [factor,if_neg he,Int.one_mul]; rw [hT,hj']; simp [Int.sub_eq_add_neg,Int.mul_add]

/-- The native canceled numerator and derivative denominator as a fraction product.
    For the actual grid each nonzero signed grid point appears exactly once. -/
def kernel (T k : Int) : List Int → Frac
  | [] => whole 1
  | j::js => mul (factor T k j) (kernel T k js)

theorem kernel_on_list (b : Nat) (k : Int) (js : List Int)
    (bound : ∀ j ∈ js, j≠0 ∧ -((3:Int)^b)<j ∧ j<(3:Int)^b) :
    HasResidue (kernel ((3:Int)^b) k js) (if k ∈ js then 0 else 1) := by
  induction js with
  | nil => simpa [kernel] using int_residue 1
  | cons j js ih =>
    have hj := bound j (by simp)
    have step := mul_residue (factor_residue b j k hj.1 hj.2.1 hj.2.2)
      (ih (fun v hv => bound v (by simp [hv])))
    by_cases e : k=j <;> by_cases h : k ∈ js <;>
      simpa [kernel,e,h] using step


/-- All signed points of the interpolation grid, omitting its zero point. -/
def grid (L : Nat) : List Int :=
  ((List.range (2*L)).map (fun (i : Nat) => (i:Int)-(L:Int))).filter (fun j => j≠0)

theorem mem_grid (L : Nat) (j : Int) :
    j ∈ grid L ↔ -(L:Int) ≤ j ∧ j < (L:Int) ∧ j ≠ 0 := by
  simp only [grid,List.mem_filter,List.mem_map,List.mem_range,decide_eq_true_eq]
  constructor
  · rintro ⟨⟨i,hi,rfl⟩,hne⟩
    omega
  · rintro ⟨hlo,hhi,hne⟩
    refine ⟨⟨(j+(L:Int)).toNat,?_,?_⟩,hne⟩ <;> omega

/-- The signed-offset native factors reduce to the Kronecker delta at 3^b.
    It is enough for the sample to exceed the packet capacity. -/
theorem kernel_residue (b L : Nat) (k : Int) (size : (L:Int)<(3:Int)^b)
    (lo : -(L:Int) ≤ k) (hi : k < (L:Int)) :
    HasResidue (kernel ((3:Int)^b) k (grid L)) (if k=0 then 1 else 0) := by
  have h := kernel_on_list b k (grid L) (by
    intro j hj
    obtain ⟨hl,hu,hn⟩ := (mem_grid L j).mp hj
    exact ⟨hn,by omega,by omega⟩)
  by_cases hk : k=0 <;> simpa [mem_grid,lo,hi,hk] using h

/-- A packet address is (packet identifier, slot). Equality of addresses is
    equality of original wires whenever the addressing map is injective. -/
def packedEntry (b L : Nat) (x y : Nat × Fin L) : Frac :=
  if x.1 = y.1 then kernel ((3:Int)^b) ((y.2.val:Int)-(x.2.val:Int)) (grid L)
  else whole 0

theorem packedEntry_residue (b L : Nat) (size : (L:Int)<(3:Int)^b) (x y : Nat × Fin L) :
    HasResidue (packedEntry b L x y) (if x=y then 1 else 0) := by
  rcases x with ⟨p,i⟩
  rcases y with ⟨q,j⟩
  have hi := i.isLt
  have hj := j.isLt
  by_cases hp : p=q
  · subst q
    have h := kernel_residue b L ((j.val:Int)-(i.val:Int)) size (by omega) (by omega)
    by_cases hij : i=j
    · subst j; simpa [packedEntry] using h
    · have hdiff : (j.val:Int)-(i.val:Int) ≠ 0 := by
        intro hc; apply hij; apply Fin.ext; omega
      simpa [packedEntry,hij,hdiff] using h
  · simpa [packedEntry,hp] using int_residue 0

theorem all_wire_orders {ι : Type} [DecidableEq ι] (b L : Nat)
    (size : (L:Int)<(3:Int)^b) (addr : ι → Nat × Fin L)
    (emb : ∀ x y, addr x = addr y → x = y) (x y : ι) :
    HasResidue (packedEntry b L (addr x) (addr y)) (if x=y then 1 else 0) := by
  have h := packedEntry_residue b L size (addr x) (addr y)
  by_cases same : x=y
  · subst y; simpa using h
  · have ds : addr x ≠ addr y := fun hh => same (emb x y hh)
    simpa [ds,same] using h


/-- Product of the images of the listed integers, retaining their signs. -/
def product (f : Int → Int) : List Int → Int
  | [] => 1
  | j::js => f j * product f js

theorem grid_nodup (L : Nat) : (grid L).Nodup := by
  apply List.Pairwise.filter
  apply List.Pairwise.map _ _ (List.nodup_range _)
  intro x y h e
  exact h (by omega)

private theorem kernel_den (T k : Int) (js : List Int) :
    (kernel T k js).2 = product id js := by
  induction js with
  | nil => rfl
  | cons j js ih => simp [kernel,product,mul,factor,ih]

private theorem kernel_nohit (T k : Int) (js : List Int) (skip : k ∉ js) :
    (kernel T k js).1 = product (fun j => j-T) js := by
  induction js with
  | nil => rfl
  | cons j js ih =>
    have h : k≠j ∧ k∉js := by simpa using skip
    simp [kernel,mul,factor,h.1,ih h.2,product]

private theorem kernel_hit (T k : Int) (js : List Int) (nd : js.Nodup) (hit : k ∈ js) :
    (kernel T k js).1 = -T * product (fun j => j-T) (js.erase k) := by
  induction js with
  | nil => simp at hit
  | cons j js ih =>
    have hd := List.nodup_cons.mp nd
    by_cases e : k=j
    · subst j
      simp [kernel,mul,factor,kernel_nohit _ _ js hd.1]
    · have tk : k ∈ js := (List.mem_cons.mp hit).resolve_left e
      have rev : j ≠ k := Ne.symm e
      simp [kernel,mul,factor,e,ih hd.2 tk,List.erase_cons,rev,product,Int.mul_left_comm]

private theorem flip_signs (T : Int) (js : List Int) :
    product (fun j => T-j) js = (-1:Int)^js.length * product (fun j => j-T) js := by
  induction js with
  | nil => simp [product]
  | cons j js ih =>
    simp only [product,List.length_cons,Int.pow_succ,ih]
    have h : T-j = (-1:Int)*(j-T) := by omega
    rw [h]
    ac_rfl

/-- Here the numerator is the defining Cauchy product with its one canceled
    factor removed, and the denominator is the derivative at zero. -/
def definingEntry (T : Int) (L : Nat) (k : Int) : Frac :=
  (product (fun j => T-j) ((0::grid L).erase k),
   product (fun j => 0-j) (grid L))

theorem common_sign (T : Int) (L : Nat) (k : Int) (lo : -(L:Int)≤k) (hi : k<(L:Int)) :
    let s := (-1:Int)^(grid L).length
    (definingEntry T L k).1 = s * (kernel T k (grid L)).1 ∧
    (definingEntry T L k).2 = s * (kernel T k (grid L)).2 := by
  dsimp only
  have hz : (0:Int) ∉ grid L := by simp [mem_grid]
  have hm : k ∈ (0::grid L) := by by_cases h : k=0 <;> simp [h,mem_grid,lo,hi]
  have hlen : ((0::grid L).erase k).length = (grid L).length := by
    rw [List.length_erase_of_mem hm, List.length_cons]; omega
  constructor
  · change product _ _ = _
    rw [flip_signs,hlen]
    by_cases hk : k=0
    · subst k; rw [List.erase_cons_head,kernel_nohit _ _ _ hz]
    · have hmem : k ∈ grid L := (mem_grid L k).mpr ⟨lo,hi,hk⟩
      rw [kernel_hit _ _ _ (grid_nodup L) hmem]
      have he : (0:Int) ≠ k := Ne.symm hk
      simp [List.erase_cons,he,product]
  · change product _ _ = _
    rw [flip_signs,kernel_den]
    simp [id]
    rfl

private theorem sign_ne_zero (n : Nat) : (-1:Int)^n ≠ 0 := by
  induction n with
  | zero => decide
  | succ n ih => rw [Int.pow_succ]; exact Int.mul_ne_zero ih (by decide)

theorem defining_residue (b L : Nat) (k : Int) (size : (L:Int)<(3:Int)^b)
    (lo : -(L:Int)≤k) (hi : k<(L:Int)) :
    HasResidue (definingEntry ((3:Int)^b) L k) (if k=0 then 1 else 0) := by
  obtain ⟨g,u,e,hg,hu,hn,hd⟩ := kernel_residue b L k size lo hi
  obtain ⟨h1,h2⟩ := common_sign ((3:Int)^b) L k lo hi
  refine ⟨(-1:Int)^(grid L).length * g,u,e,
    Int.mul_ne_zero (sign_ne_zero _) hg,hu,?_,?_⟩
  · rw [h1,hn,Int.mul_assoc]
  · rw [h2,hd,Int.mul_assoc]


def nativeEntry (T : Int) (L : Nat) (x y : Nat × Fin L) : Frac :=
  if x.1=y.1 then definingEntry T L ((y.2.val:Int)-(x.2.val:Int)) else whole 0

theorem all_native_orders {ι : Type} [DecidableEq ι] (b L : Nat)
    (size : (L:Int)<(3:Int)^b) (addr : ι → Nat × Fin L)
    (emb : ∀ x y, addr x = addr y → x = y) (x y : ι) :
    HasResidue (nativeEntry ((3:Int)^b) L (addr x) (addr y)) (if x=y then 1 else 0) := by
  have H : ∀ (a c : Nat × Fin L),
      HasResidue (nativeEntry ((3:Int)^b) L a c) (if a=c then 1 else 0) := by
    rintro ⟨p,i⟩ ⟨q,j⟩
    have hi := i.isLt
    have hj := j.isLt
    by_cases eq : p=q
    · subst q
      have h := defining_residue b L ((j.val:Int)-(i.val:Int)) size (by omega) (by omega)
      by_cases hslot : i=j
      · subst j; simpa [nativeEntry] using h
      · have diff : (j.val:Int)-(i.val:Int) ≠ 0 := by
          intro he; apply hslot; apply Fin.ext; omega
        simpa [nativeEntry,hslot,diff] using h
    · simpa [nativeEntry,eq] using int_residue 0
  have h := H (addr x) (addr y)
  by_cases hxy : x=y
  · subst y; simpa using h
  · have he : addr x ≠ addr y := fun eq => hxy (emb x y eq)
    simpa [he,hxy] using h

private theorem times_cancel {k a b : Int} (hk : k≠0) (hab : k*a=k*b) : a=b := by
  apply Classical.byContradiction
  intro bad
  have h1 : a-b≠0 := by omega
  have h2 : k*(a-b)≠0 := Int.mul_ne_zero hk h1
  rw [Int.mul_sub,hab,Int.sub_self] at h2
  exact h2 rfl

/-- Fractions that represent the same rational and possess certificates
    have the same residue; factors of three in raw denominators are allowed. -/
theorem residue_equiv {x y : Frac} {r s : Int} (equiv : x.1*y.2=y.1*x.2)
    (h : HasResidue x r) (h' : HasResidue y s) : r%3 = s%3 := by
  rcases h with ⟨g,u,e,hg,hu,hn,hd⟩
  rcases h' with ⟨k,v,f,hk,hv,hn',hd'⟩
  have a : (g*k)*((r*u+3*e)*v) = (g*k)*((s*v+3*f)*u) := by
    calc _ = (g*(r*u+3*e))*(k*v) := by ac_rfl
         _ = x.1*y.2 := by rw [← hn,← hd']
         _ = y.1*x.2 := equiv
         _ = (k*(s*v+3*f))*(g*u) := by rw [hn',hd]
         _ = _ := by ac_rfl
  have b := times_cancel (Int.mul_ne_zero hg hk) a
  have c : (r*(u*v)+3*(e*v)) = (s*(u*v)+3*(f*u)) := by
    calc _ = (r*u+3*e)*v := by rw [Int.add_mul]; ac_rfl
         _ = (s*v+3*f)*u := b
         _ = _ := by rw [Int.add_mul]; ac_rfl
  have m := congrArg (fun t : Int => t%3) c
  simp only [Int.add_mul_emod_self_left] at m
  rw [Int.mul_emod, Int.mul_emod s] at m
  have unit := unit_mul hu hv
  have h12 : (u*v)%3=1 ∨ (u*v)%3=2 := by omega
  rcases h12 with he|he <;> rw [he] at m <;> omega


/-- A fixed rational representation has a unique residue. -/
theorem residue_unique {x : Frac} {r s : Int}
    (h : HasResidue x r) (h' : HasResidue x s) : r%3 = s%3 :=
  residue_equiv rfl h h'

/-- The least exponent whose power of three is strictly above L. This slow
    explicit construction is used only to give a transparent specification. -/
def anchorExp : Nat → Nat
  | 0 => 0
  | L+1 => if 3^(anchorExp L) = L+1 then anchorExp L + 1 else anchorExp L

theorem anchor_bounds (L : Nat) :
    L < 3^anchorExp L ∧ (∀ i < anchorExp L, 3^i ≤ L) ∧
    (L=0 ∨ 3^anchorExp L ≤ 3*L) := by
  induction L with
  | zero => simp [anchorExp]
  | succ L ih =>
    obtain ⟨above,minimal,upper⟩ := ih
    by_cases eq : 3^anchorExp L = L+1
    · simp only [anchorExp,if_pos eq,Nat.pow_succ,eq,if_true]
      refine ⟨by omega,?_,by omega⟩
      intro i hi
      by_cases same : i = anchorExp L
      · simp [same,eq]
      · have h := minimal i (by omega); omega
    · simp only [anchorExp,if_neg eq]
      refine ⟨by omega,?_,?_⟩
      · intro i hi; have h := minimal i hi; omega
      · rcases upper with hz|hh
        · subst L; simp [anchorExp]
        · omega

private theorem anchorOdd (b : Nat) : (3:Int)^b % 2=1 := by
  induction b with
  | zero => decide
  | succ b ih => rw [Int.pow_succ, Int.mul_emod, ih]; decide

/-- On every positive even capacity the chosen off-center point has an active
    odd center in the signed grid and uses the ordinary coordinate z=1. -/
theorem anchor_schedule (L : Nat) (pos : L>0) (even : L%2=0) :
    let T := (3:Int)^(anchorExp L)
    let t := T-2*(L:Int)
    (L:Int)<T ∧ T<3*(L:Int) ∧ -(L:Int)≤t ∧ t<(L:Int) ∧ t%2=1 ∧ t≠0 ∧
    t+2*(L:Int)=T := by
  dsimp
  obtain ⟨above,_,upper⟩ := anchor_bounds L
  have upper' : 3^anchorExp L ≤ 3*L := upper.resolve_left (by omega)
  have c : ((3^anchorExp L : Nat):Int) = (3:Int)^anchorExp L := Int.natCast_pow 3 _
  have oddPower := anchorOdd (anchorExp L)
  omega

theorem at_first_anchor {ι : Type} [DecidableEq ι] (L : Nat)
    (addr : ι → Nat × Fin L) (emb : ∀ x y, addr x = addr y → x = y) (x y : ι) :
    HasResidue (nativeEntry ((3:Int)^(anchorExp L)) L (addr x) (addr y))
      (if x=y then 1 else 0) := by
  apply all_native_orders (anchorExp L) L _ addr emb
  have h := (anchor_bounds L).1
  calc (L:Int) < ((3^(anchorExp L):Nat):Int) := Int.ofNat_lt.mpr h
       _ = _ := Int.natCast_pow 3 _

end WireKernel


/-!
The affine contraction over all Boolean row and column assignments, at the
first ternary anchor. All weights on the two sides may be arbitrary integers.
Coordinates are finite wire IDs. A single address map specifies both endpoints.
-/
namespace WireCounting
open WireKernel

abbrev Bits (n : Nat) := Fin n → Bool
noncomputable section
local instance (n : Nat) : DecidableEq (Bits n) := Classical.typeDecidableEq _
def bit (v : Bool) : Int := if v then 1 else 0

def foldWire {α : Type} (zero : α) (combine : α → α → α) :
    (n : Nat) → (Fin n → α) → α
  | 0, _ => zero
  | n+1, f => combine (f 0) (foldWire zero combine n (fun i => f i.succ))

def foldBits {α : Type} (combine : α → α → α) :
    (n : Nat) → (Bits n → α) → α
  | 0, f => f Fin.elim0
  | n+1, f => combine
      (foldBits combine n (fun x => f (Fin.cases false x)))
      (foldBits combine n (fun x => f (Fin.cases true x)))

private theorem wire_sum (n : Nat) (x : Fin n → Frac) (v : Fin n → Int)
    (h : ∀ i, HasResidue (x i) (v i)) :
    HasResidue (foldWire (whole 0) add n x) (foldWire 0 (·+·) n v) := by
  induction n with
  | zero => exact int_residue 0
  | succ n ih => exact add_residue (h 0) (ih _ _ (fun i => h i.succ))

private theorem wire_prod (n : Nat) (x : Fin n → Frac) (v : Fin n → Int)
    (h : ∀ i, HasResidue (x i) (v i)) :
    HasResidue (foldWire (whole 1) mul n x) (foldWire 1 (·*·) n v) := by
  induction n with
  | zero => exact int_residue 1
  | succ n ih => exact mul_residue (h 0) (ih _ _ (fun i => h i.succ))

private theorem bit_sum (n : Nat) (x : Bits n → Frac) (v : Bits n → Int)
    (h : ∀ i, HasResidue (x i) (v i)) :
    HasResidue (foldBits add n x) (foldBits (·+·) n v) := by
  induction n with
  | zero => exact h _
  | succ n ih => exact add_residue (ih _ _ (fun i => h (Fin.cases false i)))
                                   (ih _ _ (fun i => h (Fin.cases true i)))

private theorem zero_wires (n : Nat) : foldWire 0 (·+·) n (fun _ => (0:Int)) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [foldWire,ih]

private theorem delta_lookup (n : Nat) (i : Fin n) (x : Bits n) :
    foldWire 0 (·+·) n (fun j => (if i=j then 1 else 0) * bit (x j)) = bit (x i) := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih =>
    refine Fin.cases ?_ (fun k => ?_) i
    · have h (j : Fin n) : (0 : Fin (n+1)) ≠ j.succ := by intro he; have := congrArg Fin.val he; simp at this
      simp [foldWire, h, zero_wires]
    · have h : k.succ ≠ (0 : Fin (n+1)) := by intro he; have := congrArg Fin.val he; simp at this
      simpa [foldWire,h] using ih k (fun j => x j.succ)

def linear (n : Nat) (w : Fin n → Fin n → Frac) (x : Bits n) (i : Fin n) : Frac :=
  foldWire (whole 0) add n (fun j => mul (w i j) (whole (bit (x j))))

/-- The two literal factors of the multilinear Boolean basis. -/
def literal (y : Bool) (v : Frac) : Frac :=
  if y then v else add (whole 1) (mul (whole (-1)) v)

private theorem lit_hit (x y : Bool) (v : Frac) (h : HasResidue v (bit x)) :
    HasResidue (literal y v) (if x=y then 1 else 0) := by
  cases x <;> cases y
  · exact add_residue (int_residue 1) (mul_residue (int_residue (-1)) h)
  · exact h
  · exact add_residue (int_residue 1) (mul_residue (int_residue (-1)) h)
  · exact h

private theorem delta_product (n : Nat) (x y : Bits n) :
    foldWire 1 (·*·) n (fun i => if x i=y i then (1:Int) else 0) =
      (if x=y then 1 else 0) := by
  induction n with
  | zero =>
    have h : x=y := funext fun i => Fin.elim0 i
    simp [foldWire,h]
  | succ n ih =>
    rw [foldWire,ih (fun i => x i.succ) (fun i => y i.succ)]
    have equiv : x=y ↔ x 0=y 0 ∧ (fun i : Fin n => x i.succ)=(fun i : Fin n => y i.succ) := by
      constructor
      · intro h; subst y; exact ⟨rfl,rfl⟩
      · rintro ⟨h0,ht⟩
        exact funext (Fin.cases h0 (fun i => congrFun ht i))
    by_cases h0 : x 0=y 0 <;> by_cases ht : (fun i : Fin n => x i.succ)=(fun i : Fin n => y i.succ) <;>
      simp [equiv,h0,ht]

private theorem zero_bits (n : Nat) : foldBits (·+·) n (fun _ => (0:Int)) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [foldBits,ih]

private theorem cons_iff {n : Nat} (x : Bits (n+1)) (b : Bool) (y : Bits n) :
    x = Fin.cases b y ↔ x 0=b ∧ (fun i => x i.succ)=y := by
  constructor
  · intro h; subst x; exact ⟨rfl, by funext i; simp⟩
  · rintro ⟨h,ht⟩
    apply funext; exact Fin.cases h (fun i => by simpa using congrFun ht i)

private theorem select_assignment (n : Nat) (x : Bits n) (f : Bits n → Int) :
    foldBits (·+·) n (fun y => f y * (if x=y then 1 else 0)) = f x := by
  induction n with
  | zero =>
    have h : x=Fin.elim0 := funext fun i => Fin.elim0 i
    simp [foldBits,h]
  | succ n ih =>
    let tail : Bits n := fun i => x i.succ
    have all : x = Fin.cases (x 0) tail := (cons_iff _ _ _).2 ⟨rfl,rfl⟩
    rw [foldBits]
    cases h0 : x 0 with
    | false =>
      simp only [cons_iff,h0,Bool.false_eq_true, false_and, if_false,Int.mul_zero,
        true_and, zero_bits, Int.add_zero]
      rw [ih tail (fun y => f (Fin.cases false y))]; rw [h0] at all; rw [←all]
    | true =>
      simp only [cons_iff,h0,Bool.true_eq_false, false_and, if_false,Int.mul_zero,
        true_and, zero_bits, Int.zero_add]
      rw [ih tail (fun y => f (Fin.cases true y))]; rw [h0] at all; rw [←all]

def affine (n : Nat) (w : Fin n → Fin n → Frac) (A B : Bits n → Int) : Frac :=
  foldBits add n (fun x => foldBits add n (fun y =>
    mul (whole (A y * B x)) (foldWire (whole 1) mul n
      (fun i => literal (y i) (linear n w x i)))))

/-- The encoded output is the undeformed contraction, summed exactly over all
    Boolean assignments. The wire layout is arbitrary and may contain holes. -/
theorem all_layouts_exact_residue (n L : Nat) (addr : Fin n → Nat × Fin L)
    (emb : ∀ i j, addr i=addr j → i=j) (A B : Bits n → Int) :
    HasResidue (affine n (fun i j =>
      nativeEntry ((3:Int)^(anchorExp L)) L (addr i) (addr j)) A B)
      (foldBits (·+·) n (fun x => A x * B x)) := by
  apply bit_sum
  intro x
  rw [← select_assignment n x (fun y => A y * B x)]
  apply bit_sum
  intro y
  apply mul_residue (int_residue _)
  rw [← delta_product n x y]
  apply wire_prod
  intro i
  apply lit_hit
  rw [← delta_lookup n i x]
  apply wire_sum
  intro j
  exact mul_residue (at_first_anchor L addr emb i j) (int_residue _)

end
end WireCounting


/-!
Absolute binary precision, signed reconstruction and the ternary decoder.
This file proves the arithmetic and the transfer from per-entry bounds. The
per-entry height estimates for the Cauchy numerator and the common denominator
are separate mathematical inputs, as is the native generator of the row terms.
-/
namespace WirePrecision
open WireKernel

def centered (half value : Int) : Int :=
  let a := value % (2*half)
  if a < half then a else a-2*half

theorem centered_exact {half A read : Int} (H : 0 < half)
    (small : -half ≤ A ∧ A < half)
    (correct : read % (2*half) = A % (2*half)) :
    centered half read = A := by
  simp only [centered,correct]
  by_cases hz : 0≤A
  · rw [Int.emod_eq_of_lt hz (by omega : A<2*half), if_pos small.2]
  · have hp : (A+2*half)%(2*half) = A+2*half :=
      Int.emod_eq_of_lt (by omega) (by omega)
    rw [Int.add_emod_self] at hp
    rw [hp,if_neg (by omega : ¬A+2*half<half)]
    omega

def heightBits (M d L : Nat) := M/2+d+17*d*L
def groups (M u : Nat) := (3*M+u-1)/u
def workingBits (p M u L a : Nat) := p+8*groups M u*L+8*M*(a+1)

theorem native_budget (p M u d L a : Nat) (hm : M>0) (hu : u>0)
    (density : d*u ≤ M) : heightBits M d L+1 < workingBits p M u L a := by
  have h1 : d ≤ d*u := by
    calc d = d*1 := by simp
         _ ≤ _ := Nat.mul_le_mul_left d hu
  have h2 : 3*d ≤ groups M u := by
    apply (Nat.le_div_iff_mul_le hu).mpr
    have _h := Nat.mul_le_mul_left 3 density
    rw [Nat.mul_assoc] at *
    omega
  have h3 := Nat.mul_le_mul_right L h2
  have h4 : 8*M ≤ 8*M*(a+1) := by
    calc 8*M = 8*M*1 := by simp
         _ ≤ _ := Nat.mul_le_mul_left (8*M) (by omega)
  have h5 := Nat.div_le_self M 2
  unfold heightBits workingBits
  rw [Nat.mul_assoc] at h3
  rw [Nat.mul_assoc 17, Nat.mul_assoc 8 (groups M u) L]
  omega

/-- This simple padding condition is enough to invoke native_budget. -/
theorem padding_density (n N u M d : Nat) (core : d≤12*n)
    (logarithmic : u≤2*N) (padding : 200*n*N≤M) : d*u≤M := by
  have h := Nat.mul_le_mul core logarithmic
  have e : (12*n)*(2*N)=24*(n*N) := by
    calc _ = (12*2)*(n*N) := by ac_rfl
         _ = _ := rfl
  rw [e] at h
  rw [Nat.mul_assoc] at padding
  omega

private theorem pow_pos (x : Nat) : 0 < (2:Nat)^x := Nat.pow_pos (by decide)

/-- The absolute-bit budget converts the height exponent into a valid
    signed interval. -/
theorem interval_of_height (H P : Nat) (A : Int) (budget : H+1<P)
    (height : A.natAbs ≤ 2^H) :
    -(↑((2:Nat)^(P-1)):Int) ≤ A ∧ A < ↑((2:Nat)^(P-1)) := by
  have h := Nat.pow_le_pow_right (n:=2) (by decide) (show H+1≤P-1 by omega)
  rw [Nat.pow_succ] at h
  have hp := pow_pos H
  have up := Int.le_natAbs (a:=A)
  have low := Int.le_natAbs (a:= -A)
  rw [Int.natAbs_neg] at low
  omega

theorem bit_modulus {P : Nat} (hP : 0<P) :
    (2:Int)^P = 2*(↑((2:Nat)^(P-1)):Int) := by
  cases P with
  | zero => omega
  | succ k =>
    rw [Int.pow_succ, Nat.succ_sub_one, Int.natCast_pow]
    ac_rfl

private theorem square_unit (c : Int) (hc : c%3≠0) : (c*c)%3=1 := by
  rw [Int.mul_emod]
  have hh : c%3=1 ∨ c%3=2 := by omega
  rcases hh with x|x <;> rw [x] <;> decide

theorem unit_product {c d : Int} (hc : c%3≠0) (hd : d%3≠0) : (c*d)%3≠0 := by
  rw [Int.mul_emod]
  have hh : c%3=1 ∨ c%3=2 := by omega
  have hv : d%3=1 ∨ d%3=2 := by omega
  rcases hh with h|h <;> rcases hv with k|k <;> rw [h,k] <;> decide

theorem unit_pow {c : Int} (hc : c%3≠0) (d : Nat) : c^d%3 ≠ 0 := by
  induction d with
  | zero => rw [Int.pow_zero]; decide
  | succ d ih => rw [Int.pow_succ]; exact unit_product ih hc

/-- Read a dyadic sample, clear the denominator, take the signed lift, then
    multiply by the inverse of the combined denominator/padding unit mod 3.
    Every nonzero element of the field of order three is its own inverse. -/
def decode3 (P : Nat) (read denom paddingFactor : Int) : Int :=
  (centered (↑((2:Nat)^(P-1)):Int) (denom*read) * (denom*paddingFactor))%3

theorem recover3 (P H : Nat) (read A denom pad count : Int)
    (height : A.natAbs≤2^H) (budget : H+1<P)
    (denUnit : denom%3≠0) (padUnit : pad%3≠0)
    (raw : HasResidue (A,denom) (pad*count))
    (reading : (denom*read)%(2:Int)^P = A%(2:Int)^P) :
    decode3 P read denom pad = count%3 := by
  have hP : 0<P := by omega
  rw [bit_modulus hP] at reading
  have ha := centered_exact (half:=(↑((2:Nat)^(P-1)):Int)) (by
    have hp := pow_pos (P-1); omega) (interval_of_height H P A budget height) reading
  have E : (whole A).1 * (mul (A,denom) (whole denom)).2 =
      (mul (A,denom) (whole denom)).1 * (whole A).2 := by simp [whole,mul]
  have R := residue_equiv E (int_residue A) (mul_residue raw (int_residue denom))
  have unit := square_unit (denom*pad) (unit_product denUnit padUnit)
  unfold decode3; rw [ha]
  calc
    _ = ((A%3)*((denom*pad)%3))%3 := Int.mul_emod _ _ _
    _ = (((pad*count*denom)%3)*((denom*pad)%3))%3 := by rw [R]
    _ = ((pad*count*denom)*(denom*pad))%3 := (Int.mul_emod _ _ _).symm
    _ = (count*((denom*pad)*(denom*pad)))%3 := by congr 1; ac_rfl
    _ = count%3 := by rw [Int.mul_emod count,unit]; simp

theorem recover3_native (p M u d L a B : Nat) (read A Q count : Int)
    (hm : M>0) (hu : u>0) (density : d*u≤M) (qUnit : Q%3≠0)
    (height : A.natAbs ≤ 2^(heightBits M d L))
    (raw : HasResidue (A,Q^d) (((2:Int)^B)*count))
    (reading : (Q^d*read)%(2:Int)^(workingBits p M u L a) =
        A%(2:Int)^(workingBits p M u L a)) :
    decode3 (workingBits p M u L a) read (Q^d) ((2:Int)^B) = count%3 :=
  recover3 _ _ _ _ _ _ _ height (native_budget p M u d L a hm hu density)
    (unit_pow qUnit d) (unit_pow (by decide : (2:Int)%3≠0) B) raw reading


/-- Integer sum and product after clearing denominators in the row expansion. -/
def isum : List Int → Int
  | [] => 0
  | x::xs => x+isum xs

def iprod : List Int → Int
  | [] => 1
  | x::xs => x*iprod xs

theorem sum_height (xs : List Int) (h : Nat) (bound : ∀ z ∈ xs, z.natAbs≤h) :
    (isum xs).natAbs ≤ xs.length*h := by
  induction xs with
  | nil => simp [isum]
  | cons x xs ih =>
    have h1 := bound x (by simp)
    have h2 := ih (fun z hz => bound z (by simp [hz]))
    calc
      (isum (x::xs)).natAbs ≤ x.natAbs+(isum xs).natAbs := Int.natAbs_add_le _ _
      _ ≤ h+xs.length*h := Nat.add_le_add h1 h2
      _ = _ := by simp [Nat.succ_mul,Nat.add_comm]

theorem product_height (xs : List Int) (h : Nat) (bound : ∀ z ∈ xs, z.natAbs≤h) :
    (iprod xs).natAbs ≤ h^xs.length := by
  induction xs with
  | nil => simp [iprod]
  | cons x xs ih =>
    have h1 := bound x (by simp)
    have h2 := ih (fun z hz => bound z (by simp [hz]))
    simp only [iprod,Int.natAbs_mul,List.length_cons,Nat.pow_succ]
    rw [Nat.mul_comm (h^_)]
    exact Nat.mul_le_mul h1 h2

private theorem succ_le_pow2 (n : Nat) : n+1 ≤ 2^n := by
  induction n with
  | zero => decide
  | succ n ih =>
    rw [Nat.pow_succ]
    omega

/-- A row has at most L selected input entries. Both choices of its affine
    Boolean factor meet the height bound, including the complementary 1−sigma. -/
theorem affine_height (L : Nat) (Q : Int) (xs : List Int) (choice : Bool)
    (arity : xs.length≤L) (den : Q.natAbs≤2^(8*L))
    (terms : ∀ z ∈ xs, z.natAbs≤2^(15*L)) :
    (if choice then isum xs else Q-isum xs).natAbs ≤ 2^(17*L) := by
  have h1 := Nat.le_trans (sum_height xs _ terms) (Nat.mul_le_mul_right _ arity)
  have hQ := Nat.le_trans den (Nat.pow_le_pow_right (n:=2) (by decide) (show 8*L≤15*L by omega))
  have h2 : L*2^(15*L)+2^(15*L) ≤ 2^(17*L) := by
    calc
      _ = (L+1)*2^(15*L) := (Nat.succ_mul L (2^(15*L))).symm
      _ ≤ 2^L * 2^(15*L) := Nat.mul_le_mul_right _ (succ_le_pow2 L)
      _ = 2^(L+15*L) := (Nat.pow_add _ _ _).symm
      _ ≤ _ := Nat.pow_le_pow_right (by decide) (by omega)
  cases choice with
  | true => simp only [if_true]; omega
  | false =>
    simp only [Bool.false_eq_true,if_false]
    have ht := Int.natAbs_sub_le Q (isum xs)
    omega

/-- The outer row expansion can be presented as a list of signed products.
    The formal bound uses its term count, maximum term arity, and per-factor
    bound. Terms that are zero may be dropped. -/
theorem contraction_height (M d L : Nat) (summands : List (List Int))
    (number : summands.length ≤ 2^(M/2+d))
    (arity : ∀ term ∈ summands, term.length ≤ d)
    (localBound : ∀ term ∈ summands, ∀ z ∈ term, z.natAbs ≤ 2^(17*L)) :
    (isum (summands.map iprod)).natAbs ≤ 2^(heightBits M d L) := by
  have each : ∀ v ∈ summands.map iprod, Int.natAbs v ≤ 2^(17*d*L) := by
    intro v hv
    obtain ⟨term, ht, rfl⟩ := List.mem_map.mp hv
    calc
      _ ≤ (2^(17*L))^term.length := product_height _ _ (localBound _ ht)
      _ ≤ (2^(17*L))^d := Nat.pow_le_pow_right (pow_pos _) (arity _ ht)
      _ = _ := by rw [← Nat.pow_mul]; congr 1; ac_rfl
  have h := sum_height (summands.map iprod) _ each
  rw [List.length_map] at h
  calc
    _ ≤ summands.length*2^(17*d*L) := h
    _ ≤ 2^(M/2+d)*2^(17*d*L) := Nat.mul_le_mul_right _ number
    _ = _ := (Nat.pow_add _ _ _).symm

end WirePrecision

/-!
A constructive common denominator with a conservative height bound, using only
the defining native signed factors. This bypasses binomial and lcm estimates
at the cost of an extra logarithmic factor in the absolute-bit budget.
-/
namespace NativeHeight
open WireKernel WirePrecision

def remove3 : Nat → Int → Int × Int
  | 0,j => (1,j)
  | b+1,j => if j%3=0 then
      let v := remove3 b (j/3)
      (3*v.1,v.2)
    else (1,j)

private theorem removed (b : Nat) (j : Int) (nonzero : j≠0)
    (lo : -(3:Int)^b<j) (hi : j<(3:Int)^b) :
    let v := remove3 b j
    v.1≠0 ∧ v.2%3≠0 ∧ j=v.1*v.2 ∧ ∃ e, (3:Int)^b=v.1*(3*e) := by
  induction b generalizing j with
  | zero => simp at lo hi; omega
  | succ b ih =>
    rw [Int.pow_succ] at lo hi ⊢
    by_cases h : j%3=0
    · simp only [remove3,if_pos h]
      have he : j=3*(j/3) := by omega
      have hn : j/3≠0 := by omega
      obtain ⟨hg,hu,hr,e,ht⟩ := ih (j/3) hn (by omega) (by omega)
      refine ⟨Int.mul_ne_zero (by decide) hg,hu,?_,e,?_⟩
      · calc j = 3*(j/3) := he
             _ = _ := by rw [Int.mul_assoc]; exact congrArg (fun z : Int => 3*z) hr
      · rw [ht]; ac_rfl
    · simp only [remove3,if_neg h]
      exact ⟨by decide,h,by simp,(3:Int)^b,by simp [Int.mul_comm]⟩

def commonQ (b : Nat) (js : List Int) : Int := product (fun j => (remove3 b j).2) js
def commonScale (b : Nat) (js : List Int) : Int := product (fun j => (remove3 b j).1) js

private theorem cancel_abs {x g u : Int} (hg : g≠0) (h : x=g*u) : u.natAbs ≤ x.natAbs := by
  rw [h, Int.natAbs_mul]
  exact Nat.le_mul_of_pos_left _ (Int.natAbs_pos.mpr hg)

/-- All offsets use one computable denominator prime to three. The numerator
    bounds even include k outside the grid, which simplifies the induction. -/
theorem shared (b L : Nat) (js : List Int)
    (size : (L:Int)<(3:Int)^b) (top : (3:Int)^b ≤ 3*(L:Int))
    (entries : ∀ j∈js, j≠0 ∧ -(L:Int)≤j ∧ j≤(L:Int)) :
    let Q := commonQ b js
    let G := commonScale b js
    G≠0 ∧ Q%3≠0 ∧ Q.natAbs≤L^js.length ∧
    ∀ k, (kernel ((3:Int)^b) k js).2=G*Q ∧
      ∃ w : Int, (kernel ((3:Int)^b) k js).1=G*w ∧ w.natAbs≤(4*L)^js.length := by
  induction js with
  | nil =>
    simp [commonQ,commonScale,product,kernel,whole]
  | cons j js ih =>
    obtain ⟨hj,hlo,hhi⟩ := entries j (by simp)
    obtain ⟨hg,hu,he,e,ht⟩ := removed b j hj (by omega) (by omega)
    obtain ⟨hG,hQ,hB, hW⟩ := ih (fun i hi => entries i (by simp [hi]))
    have hU := cancel_abs hg he
    have hT := cancel_abs hg ht
    have ub : (remove3 b j).2.natAbs≤L := by
      by_cases z : 0≤j
      · have r := Int.natAbs_of_nonneg z; omega
      · have r := Int.natAbs_of_nonneg (a:= -j) (by omega)
        rw [Int.natAbs_neg] at r; omega
    have eb : (3*e).natAbs ≤ 3*L := by
      have hn : 0≤(3:Int)^b := by omega
      have hx := Int.natAbs_of_nonneg hn
      omega
    simp only [commonQ,commonScale,product] at hG hQ hB hW ⊢
    refine ⟨Int.mul_ne_zero hg hG,unit_product hu hQ,?_,?_⟩
    · rw [Int.natAbs_mul,List.length_cons,Nat.pow_succ,Nat.mul_comm (L^_)]
      exact Nat.mul_le_mul ub hB
    · intro k
      obtain ⟨hden,w,hw,wh⟩ := hW k
      have weight : ∃ v : Int, (factor ((3:Int)^b) k j).1=(remove3 b j).1 * v ∧
          v.natAbs≤4*L := by
        by_cases eq : k=j
        · refine ⟨-(3*e),?_,?_⟩
          · simp [factor,eq,ht]
          · rw [Int.natAbs_neg]; omega
        · refine ⟨(remove3 b j).2-3*e,?_,?_⟩
          · simp only [factor,if_neg eq,Int.mul_sub]
            rw [← he,← ht]
          · have h' := Int.natAbs_sub_le (remove3 b j).2 (3*e)
            omega
      obtain ⟨v,hv,hh⟩ := weight
      refine ⟨?_,v*w,?_,?_⟩
      · change j*(kernel ((3:Int)^b) k js).2=_
        rw [hden]; conv => lhs; rw [he]
        ac_rfl
      · change (factor _ k j).1*(kernel _ k js).1=_
        rw [hv,hw]; ac_rfl
      · rw [Int.natAbs_mul,List.length_cons,Nat.pow_succ,Nat.mul_comm ((4*L)^_)]
        exact Nat.mul_le_mul hh wh


/-- For a power-of-two capacity, the conservative price of the easily
    computed denominator is one factor (a+2) in the exponent. The raw
    signed products here are the actual defining numerator and derivative. -/
theorem native_shared (a : Nat) :
    let L := 2^a
    let b := anchorExp L
    let T := (3:Int)^b
    let Q := commonQ b (grid L)
    Q%3 ≠ 0 ∧ Q.natAbs ≤ 2^(8*(L*(a+2))) ∧
      ∀ k : Int, -(L:Int)≤k → k<(L:Int) → ∃ g w : Int, g≠0 ∧
        (definingEntry T L k).2=g*Q ∧ (definingEntry T L k).1=g*w ∧
        w.natAbs ≤ 2^(15*(L*(a+2))) := by
  let L : Nat := 2^a
  let b := anchorExp L
  let T := (3:Int)^b
  let Q := commonQ b (grid L)
  change Q%3 ≠ 0 ∧ _ ∧ _
  have pos : 0<L := Nat.pow_pos (by decide)
  have c : ((3^b : Nat):Int)=T := Int.natCast_pow 3 _
  obtain ⟨hab,_,hceil⟩ := anchor_bounds L
  have hab' : L<3^b := hab
  have hceil' : 3^b≤3*L := hceil.resolve_left (by omega)
  obtain ⟨hg,hq,qd,allK⟩ := shared b L (grid L) (by omega) (by omega) (by
    intro j h; obtain ⟨hl,hu,hn⟩ := (mem_grid L j).mp h; exact ⟨hn,hl,by omega⟩)
  have len : (grid L).length ≤ 2*L := by
    unfold grid; apply Nat.le_trans (List.length_filter_le _ _)
    simp
  have four : 4*L = 2^(a+2) := by
    simp only [L,Nat.pow_add]; rw [Nat.mul_comm]
  have bound : (4*L)^(grid L).length ≤ 2^(2*(L*(a+2))) := by
    calc _ ≤ (4*L)^(2*L) := Nat.pow_le_pow_right (by omega) len
         _ = _ := by rw [four,← Nat.pow_mul]; congr 1; ac_rfl
  have bq := Nat.le_trans (Nat.pow_le_pow_left (show L≤4*L by omega) (grid L).length) bound
  have hq' : Q.natAbs ≤ 2^(8*(L*(a+2))) := Nat.le_trans (Nat.le_trans qd bq)
    (Nat.pow_le_pow_right (by decide) (by omega))
  refine ⟨hq,hq',?_⟩
  intro k lo hi
  obtain ⟨hd,w,hn,hw⟩ := allK k
  obtain ⟨signN,signD⟩ := common_sign T L k lo hi
  have sn : (-1:Int)^(grid L).length ≠ 0 := by
    generalize (grid L).length = n
    induction n with
    | zero => decide
    | succ n ih => rw [Int.pow_succ]; exact Int.mul_ne_zero ih (by decide)
  refine ⟨(-1:Int)^(grid L).length * commonScale b (grid L),w,Int.mul_ne_zero sn hg,?_,?_,?_⟩
  · rw [signD,hd]; ac_rfl
  · rw [signN,hn]; ac_rfl
  · change w.natAbs ≤ 2^(15*(L*(a+2)))
    exact Nat.le_trans (Nat.le_trans hw bound) (Nat.pow_le_pow_right (by decide) (by omega))

theorem log_padding_density (n N M d u a : Nat) (core : d≤12*n) (log_u : u≤2*N)
    (log_a : a+2≤6*N) (padding : 200*n*N*N≤M) : (d*(a+2))*u ≤ M := by
  have h := Nat.mul_le_mul (Nat.mul_le_mul core log_a) log_u
  have e : (12*n*(6*N))*(2*N)=144*(n*N*N) := by
    calc _ = (12*6*2)*(n*N*N) := by ac_rfl
         _ = _ := rfl
  rw [e] at h
  have e' : 200*n*N*N = 200*(n*N*N) := by ac_rfl
  rw [e'] at padding
  omega

theorem conservative_budget (p M d u a L : Nat) (hm : M>0) (hu : u>0)
    (enough : (d*(a+2))*u ≤ M) :
    heightBits M d (L*(a+2))+1 < workingBits p M u L a := by
  have hb := native_budget p M u (d*(a+2)) L a hm hu enough
  have dm : d≤d*(a+2) := Nat.le_mul_of_pos_right d (by omega)
  have eq : 17*(d*(a+2))*L = 17*d*(L*(a+2)) := by ac_rfl
  unfold heightBits at *
  rw [eq] at hb
  omega


/-- A computable common-denominator numerator for an actual native offset. -/
def scaledWeight (a : Nat) (k : Int) : Int :=
  let L := 2^a
  let b := anchorExp L
  let q := commonQ b (grid L)
  let w := definingEntry ((3:Int)^b) L k
  (w.1*q)/w.2

theorem scaled_bound (a : Nat) (k : Int) (lo : -((2^a:Nat):Int)≤k)
    (hi : k<((2^a:Nat):Int)) :
    (scaledWeight a k).natAbs ≤ 2^(15*((2^a)*(a+2))) := by
  obtain ⟨qunit,_,hw⟩ := native_shared a
  obtain ⟨g,w,hg,hd,hn,hb⟩ := hw k lo hi
  let L := 2^a
  let b := anchorExp L
  let Q := commonQ b (grid L)
  have hq : Q≠0 := by intro e; change Q%3≠0 at qunit; simp [e] at qunit
  unfold scaledWeight
  change (((definingEntry ((3:Int)^b) L k).1*Q)/(definingEntry ((3:Int)^b) L k).2).natAbs≤_
  rw [hd,hn]
  have eq : (g*w)*Q=w*(g*Q) := by ac_rfl
  rw [eq,Int.mul_ediv_cancel w (Int.mul_ne_zero hg hq)]
  exact hb

/-- A retained Boolean row factor lists offsets whose column bit is one and
    states whether the affine value or its complement was selected. -/
abbrev RowFactor := Bool × List Int

def evalFactor (a : Nat) (factor : RowFactor) : Int :=
  let L := 2^a
  let b := anchorExp L
  let q := commonQ b (grid L)
  let v := isum (factor.2.map (scaledWeight a))
  if factor.1 then v else q-v

def evalTerms (a : Nat) (terms : List (List RowFactor)) : Int :=
  isum (terms.map (fun term => iprod (term.map (evalFactor a))))

theorem native_sum_height (a M d : Nat) (terms : List (List RowFactor))
    (number : terms.length ≤ 2^(M/2+d))
    (arity : ∀ term∈terms, term.length≤d)
    (ports : ∀ term∈terms, ∀ f∈term, f.2.length≤2^a)
    (offsets : ∀ term∈terms, ∀ f∈term, ∀ k∈f.2, -((2^a:Nat):Int)≤k ∧ k<((2^a:Nat):Int)) :
    (evalTerms a terms).natAbs ≤ 2^(heightBits M d ((2^a)*(a+2))) := by
  let L := 2^a
  let b := anchorExp L
  let q := commonQ b (grid L)
  let K := L*(a+2)
  obtain ⟨_,qbound,_⟩ := native_shared a
  have mapped := contraction_height M d K (terms.map (List.map (evalFactor a)))
    (by simpa using number) (by
      intro t h
      obtain ⟨term,hm,rfl⟩ := List.mem_map.mp h
      simpa using arity term hm) (by
      intro t ht z hz
      obtain ⟨term,hm,rfl⟩ := List.mem_map.mp ht
      obtain ⟨f,hf,rfl⟩ := List.mem_map.mp hz
      refine affine_height K q _ f.1 ?_ qbound ?_
      · rw [List.length_map]
        exact Nat.le_trans (ports term hm f hf) (Nat.le_mul_of_pos_right L (by omega))
      · intro z hz
        obtain ⟨k,hk,rfl⟩ := List.mem_map.mp hz
        obtain ⟨lo,hi⟩ := offsets term hm f hf k hk
        exact scaled_bound a k lo hi)
  simpa [evalTerms,List.map_map,Function.comp_def,K,L] using mapped


def denominator (a : Nat) : Int := commonQ (anchorExp (2^a)) (grid (2^a))
def delta (k : Int) : Int := if k=0 then 1 else 0

private def same3 (x y : Int) := x%3=y%3

private theorem add3 {x y u v : Int} (h : same3 x y) (h' : same3 u v) :
    same3 (x+u) (y+v) := by
  unfold same3 at *; rw [Int.add_emod x, Int.add_emod y,h,h']

private theorem mul3 {x y u v : Int} (h : same3 x y) (h' : same3 u v) :
    same3 (x*u) (y*v) := by
  unfold same3 at *; rw [Int.mul_emod x, Int.mul_emod y,h,h']

private theorem sub3 {x y u v : Int} (h : same3 x y) (h' : same3 u v) :
    same3 (x-u) (y-v) := by
  unfold same3 at *; rw [Int.sub_emod x, Int.sub_emod y,h,h']

theorem scaled_correct (a : Nat) (k : Int) (lo : -((2^a:Nat):Int)≤k)
    (hi : k<((2^a:Nat):Int)) :
    (scaledWeight a k)%3 = (denominator a * delta k)%3 := by
  let L := 2^a
  let b := anchorExp L
  let T := (3:Int)^b
  let q := denominator a
  let x := definingEntry T L k
  obtain ⟨qunit,_,hw⟩ := native_shared a
  obtain ⟨g,w,hg,hd,hn,_⟩ := hw k lo hi
  change x.2 = g*q at hd
  change x.1 = g*w at hn
  have hq : q≠0 := by intro e; change q%3≠0 at qunit; simp [e] at qunit
  have sw : scaledWeight a k = w := by
    change ((x.1*q)/x.2)=w
    rw [hd,hn]
    have eq : g*w*q=w*(g*q) := by ac_rfl
    rw [eq,Int.mul_ediv_cancel w (Int.mul_ne_zero hg hq)]
  have hL : (L:Int)<T := by
    have h := (anchor_bounds L).1
    have h' : ((3^b:Nat):Int)=T := Int.natCast_pow 3 _
    rw [← h']; exact Int.ofNat_lt.mpr h
  have res : HasResidue x (delta k) := defining_residue b L k hL lo hi
  have equiv : (whole w).1*(mul x (whole q)).2=(mul x (whole q)).1*(whole w).2 := by
    simp only [whole,mul,Int.mul_one]
    rw [hd,hn]; ac_rfl
  have hh := residue_equiv equiv (int_residue w) (mul_residue res (int_residue q))
  rw [sw,Int.mul_comm]; exact hh

/-- An ordinary row factor at the identity matrix, before scaling. -/
def rootFactor (f : RowFactor) : Int :=
  let v := isum (f.2.map delta)
  if f.1 then v else 1-v

def rootOfTerms (terms : List (List RowFactor)) : Int :=
  isum (terms.map (fun term => iprod (term.map rootFactor)))

private theorem sum_scaled {α : Type} (xs : List α) (f g : α → Int) (q : Int)
    (H : ∀ x∈xs, same3 (f x) (q*g x)) :
    same3 (isum (xs.map f)) (q*isum (xs.map g)) := by
  induction xs with
  | nil => simp [isum,same3]
  | cons x xs ih =>
    simp only [List.map_cons,isum,Int.mul_add]
    exact add3 (H x (by simp)) (ih (fun y hy => H y (by simp [hy])))

private theorem prod_scaled {α : Type} (xs : List α) (f g : α → Int) (q : Int)
    (H : ∀ x∈xs, same3 (f x) (q*g x)) :
    same3 (iprod (xs.map f)) (q^xs.length*iprod (xs.map g)) := by
  induction xs with
  | nil => simp [iprod,same3,Int.pow_zero]
  | cons x xs ih =>
    simp only [List.map_cons,List.length_cons,iprod,Int.pow_succ]
    have e : q^xs.length*q*(g x*iprod (List.map g xs)) =
        (q*g x)*(q^xs.length*iprod (List.map g xs)) := by ac_rfl
    rw [e]
    exact mul3 (H x (by simp)) (ih (fun y hy => H y (by simp [hy])))

private theorem factor_correct (a : Nat) (f : RowFactor)
    (legal : ∀ k∈f.2, -((2^a:Nat):Int)≤k ∧ k<((2^a:Nat):Int)) :
    same3 (evalFactor a f) (denominator a * rootFactor f) := by
  have s := sum_scaled f.2 (scaledWeight a) delta (denominator a)
    (fun k hk => scaled_correct a k (legal k hk).1 (legal k hk).2)
  cases h : f.1 with
  | true => simpa [evalFactor,rootFactor,h] using s
  | false =>
    simp only [evalFactor,rootFactor,h,Bool.false_eq_true,if_false,Int.mul_sub,Int.mul_one]
    exact sub3 (show same3 (denominator a) (denominator a) from rfl) s

theorem expansion_correct (a d : Nat) (terms : List (List RowFactor))
    (arity : ∀ term∈terms, term.length=d)
    (legal : ∀ term∈terms, ∀ f∈term, ∀ k∈f.2, -((2^a:Nat):Int)≤k ∧ k<((2^a:Nat):Int)) :
    (evalTerms a terms)%3 = (denominator a^d * rootOfTerms terms)%3 := by
  apply sum_scaled terms (fun t => iprod (t.map (evalFactor a))) (fun t => iprod (t.map rootFactor))
  intro t ht
  rw [← arity t ht]
  exact prod_scaled t _ _ (denominator a) (fun f hf => factor_correct a f (legal t ht f hf))


private theorem cert_from_congruence (A q r : Int) (qunit : q%3≠0) (h : A%3=(q*r)%3) :
    HasResidue (A,q) r := by
  refine ⟨1,q,(A-r*q)/3,by decide,qunit,?_,by simp⟩
  change A=1*(r*q+3*((A-r*q)/3))
  rw [Int.one_mul]
  have eq : (A-r*q)%3=0 := by
    rw [Int.sub_emod,Int.mul_comm r q,← h,Int.sub_self]; decide
  omega

/-- Native single-sample decoding for the explicit equal-arity Boolean row
    expansion, using a constructive denominator and no kernel-height hypothesis.
    A raw SAT compiler must supply this representation and its root-count identity. -/
theorem recover_expansion (p M d u a B : Nat) (terms : List (List RowFactor)) (read count : Int)
    (positive : 0<M) (active : 0<u) (density : (d*(a+2))*u≤M)
    (number : terms.length ≤ 2^(M/2+d))
    (arity : ∀ term∈terms, term.length=d)
    (ports : ∀ term∈terms, ∀ f∈term, f.2.length≤2^a)
    (offsets : ∀ term∈terms, ∀ f∈term, ∀ k∈f.2, -((2^a:Nat):Int)≤k ∧ k<((2^a:Nat):Int))
    (root : rootOfTerms terms=(2:Int)^B*count)
    (reading : (denominator a^d * read)%(2:Int)^(workingBits p M u (2^a) a) =
      (evalTerms a terms)%(2:Int)^(workingBits p M u (2^a) a)) :
    decode3 (workingBits p M u (2^a) a) read (denominator a^d) ((2:Int)^B)=count%3 := by
  have height := native_sum_height a M d terms number (fun t ht => Nat.le_of_eq (arity t ht)) ports offsets
  have hq := (native_shared a).1
  have q := unit_pow hq d
  have pad := unit_pow (by decide : (2:Int)%3≠0) B
  have con := expansion_correct a d terms arity offsets
  rw [root] at con
  exact recover3 _ _ _ _ _ _ _ height (conservative_budget p M d u a (2^a) positive active density)
    q pad (cert_from_congruence _ _ _ q con) reading

end NativeHeight

open WireKernel WirePrecision NativeHeight

-- Exact signed rational checks calculated independently from the raw grid.
example : anchorExp 4 = 2 := by decide
example : denominator 2 = 16 := by decide
example : scaledWeight 2 (-1) = -576576 := by decide
example : scaledWeight 2 0 = -640640 := by decide
example : scaledWeight 2 1 = -720720 := by decide

-- At capacity four, the diagonal sample is -40040. The residue at 24 bits
-- clears and decodes to one, even though the chosen common denominator is even.
example : decode3 24 (-40040) 16 1 = 1 := by decide
-- At 20 bits the signed value -640640 no longer fits; this reading gives two.
example : decode3 20 (-40040) 16 1 = 2 := by decide

-- At the half-modulus boundary both ±4 give the same 3-bit reading.
example : centered 4 4 = centered 4 (-4) := by decide
example : centered 4 (-4) = -4 := by decide

#print axioms WireCounting.all_layouts_exact_residue
#print axioms NativeHeight.recover_expansion
