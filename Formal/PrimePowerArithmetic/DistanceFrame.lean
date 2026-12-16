import Std

/-!
Integer polynomial certificates for the distance readout. The two moments
are sums, before positive normalization by the cube of the sample count.
-/
namespace DistanceFrame

-- Imaginary part of (x + i y)^2 times the conjugate of h + i k.
def signal (x y h k : Int) : Int :=
  2*x*y*h - (x*x-y*y)*k

theorem turn (x y h k a b : Int) :
    signal (a*x-b*y) (b*x+a*y)
      ((a*a-b*b)*h-2*a*b*k) (2*a*b*h+(a*a-b*b)*k) =
    (a*a+b*b)^2 * signal x y h k := by
  unfold signal
  grind

theorem turn_unit (x y h k a b : Int) (unit : a*a+b*b = 1) :
    signal (a*x-b*y) (b*x+a*y)
      ((a*a-b*b)*h-2*a*b*k) (2*a*b*h+(a*a-b*b)*k) =
    signal x y h k := by
  rw [turn, unit]
  simp

theorem mirror (x y h k : Int) :
    signal x (-y) h (-k) = -signal x y h k := by
  unfold signal
  grind

-- Each squared range difference cancels a common perpendicular contribution.
def dot2 (pc ca pa : Int) : Int := pc + ca - pa

theorem unsigned (pc ca pa z : Int) :
    dot2 (pc+z) ca (pa+z) = dot2 pc ca pa := by
  unfold dot2
  omega

theorem neighbor_swap (a b : Int) :
    (-(b+a), b-a) = (-(a+b), -(a-b)) := by
  have h : -(b+a) = -(a+b) := by omega
  have e : b-a = -(a-b) := by omega
  rw [h, e]

theorem symmetric_zero (x y h k : Int)
    (same : signal x y h k = signal x (-y) h (-k)) :
    signal x y h k = 0 := by
  rw [mirror] at same
  omega

-- Two equal-length phasors never give a nonzero handedness test.
theorem two_rays (a b c d : Int) (same : a*a+b*b = c*c+d*d) :
    signal (a+c) (b+d) (a*a-b*b+c*c-d*d) (2*a*b+2*c*d) = 0 := by
  have id : signal (a+c) (b+d) (a*a-b*b+c*c-d*d) (2*a*b+2*c*d) =
      2*(a*d-b*c)*((a*a+b*b)-(c*c+d*d)) := by
    unfold signal
    grind
  rw [id, same]
  simp

#print axioms turn
#print axioms turn_unit
#print axioms mirror
#print axioms unsigned
#print axioms neighbor_swap
#print axioms symmetric_zero
#print axioms two_rays
end DistanceFrame
