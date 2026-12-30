import Std
/-! Elementary finite certificates for Joint-Passage.pdf. The SLE law,
Hilbert-space arguments, convergence and sampling proof are outside Lean. -/
namespace Joint

-- The general joint law achieved by shifting z from each off-diagonal cell.
theorem shift (p q z : Int) :
    let a := p*(1-q) - z
    let b := q*(1-p) - z
    let c := p*q + z
    let d := (1-p)*(1-q) + z
    a+c = p ∧ b+c = q ∧ c - p*q = z ∧ a+b+c+d = 1 := by grind

-- Clear a common probability denominator. Dg/2 moves to each equal outcome.
theorem discord (a b D G V : Int) (h : D = a+b) :
    D*(V-G)+(a-b)*V = 2*a*V-D*G ∧
    D*(V-G)-(a-b)*V = 2*b*V-D*G := by grind

-- The SLE example exceeds both product and reverse Lüders probabilities.
-- If G=U/V >= 1/9 then P11=(V+5U)/(52V).
theorem reverse_gap (U V : Nat) (hv : 0 < V) (h : V ≤ 9*U) :
    9*(52*V) < 338*(V+5*U) ∧ V < V+5*U := by omega

theorem cusp_step (k : Int) :
    (k+1)*(3*k+1)^3 - k*(3*k+2)^3 = 2*k+1 := by grind

-- Cap inequality: when A=6n, x=c_n, y=c_(n-1), the recurrence
-- (A+1)x-(A-3)y ≤ 2[x-(A-3)y/A] is cleared of denominators.
theorem cap_step (A x y : Int)
    (h : A*((A+1)*x-(A-3)*y) ≤ 2*(A*x-(A-3)*y)) :
    (A-1)*A*x ≤ (A-2)*(A-3)*y := by
  have e : (A-1)*A*x - (A-2)*(A-3)*y =
      A*((A+1)*x-(A-3)*y) - 2*(A*x-(A-3)*y) := by grind
  omega

-- Identity behind the conditional race, homogeneously cleared with g=G/V, t=T/V.
theorem gate (G T V : Int) :
    40*G*V^3 - 5*T*(V+G)^3 =
      4*(V-G)*(5*G-2*T)*V^2 + 20*(V+G)*G*(V-T)*V +
      T*(V-G)*(3*V^2+5*G^2) := by grind

-- The bound for the tail in the walk sampler.
theorem tail_step (k : Nat) :
    (k+2)*(6*k+3)^3 ≤ (k+1)*(6*k+5)^3 := by
  have e : (k+1)*(6*k+5)^3 =
       (k+2)*(6*k+3)^3 + (180*k^2+224*k+71) := by grind
  omega

-- An executable TV certificate using the integer center matrix.
-- e in millionths, 807/1000 bounds the range, and 2 is entry enclosure error.
def Certified (e : Nat) : Prop :=
    4*(2*1000000 + 807000*e + e^2) < 66500*1000000
instance (e : Nat) : Decidable (Certified e) := by unfold Certified; infer_instance

def certify (e : Nat) : Option { v : Nat // Certified v } :=
  if h : Certified e then some ⟨e,h⟩ else none

theorem tv_two_percent : Certified 20000 := by decide
#eval (certify 20000).map Subtype.val

#print axioms shift
#print axioms discord
#print axioms reverse_gap
#print axioms cusp_step
#print axioms cap_step
#print axioms gate
#print axioms tail_step
#print axioms tv_two_percent
end Joint
