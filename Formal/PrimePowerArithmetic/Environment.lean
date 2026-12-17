import Std

/-! Algebraic components of the moving-environment model.
    Differential equations, integrals and real phase angles are in Environment.md. -/
namespace MovingEnvironment

-- Unit response r=(-w*h, -h') to f=h''+w² h. The common scale is cleared.
theorem response (w h h1 h2 : Int) :
    (-w*h1,-h2) = (w*(-h1),-w*(-w*h)-(h2+w^2*h)) := by
  apply Prod.ext <;> simp <;> grind

-- d/dt (h' Q - w h P) on a freely evolving oscillator.
theorem free_phase (w h h1 h2 q p : Int) :
    h2*q + h1*(w*p) - w*(h1*p+h*(-w*q)) = (h2+w^2*h)*q := by grind

-- Multiplying both integrals by 128 and clearing the design factor 7.
theorem moments :
    2*3^2+4^2+1^2 = 35 ∧ 16*35 = 7*(16*(2^2+1^2)) := by decide

-- The coefficient of the action correction exactly cancels the response.
theorem phase_cancel (g w slope moment : Int) :
    g*slope*(-w*g*moment) + g^2*w*moment*slope = 0 := by grind

-- Product rule for r^T J v where v is the frequency derivative of r.
theorem frequency_identity (x y u v w f : Int) :
    w*y*v + x*(-x-w*u) - (-w*x-f)*u - y*(y+w*v) =
    f*u-(x^2+y^2) := by grind

-- Half-sum and half-difference in doubled coordinates.
theorem exchange (x y : Int) :
    ((x+y)-(x-y),(x+y)+(x-y)) = (2*y,2*x) := by
  apply Prod.ext <;> simp <;> omega

-- Logical undo is possible with independent forward motion of the bath.
def step {X E : Type} (move : X → X) (free : E → E) (p : X × E) : X × E :=
  (move p.1, free p.2)

theorem forward_undo {X E : Type} (move undo : X → X) (a b : E → E)
    (inv : ∀ x, undo (move x) = x) (x : X) (e : E) :
    step undo b (step move a (x,e)) = (x,b (a e)) := by
  simp [step,inv]

#print axioms response
#print axioms free_phase
#print axioms moments
#print axioms phase_cancel
#print axioms frequency_identity
#print axioms exchange
#print axioms forward_undo
end MovingEnvironment
