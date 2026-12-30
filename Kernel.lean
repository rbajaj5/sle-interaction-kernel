import Std

/-!
Finite algebra for the two-point SLE kernel. These certificates check signs,
coefficient identities, and cross-products after clearing denominators.
The analytic argument, including convergence and Schwarz–Pick, is separate.
-/
namespace Kernel

-- Divide this numerator by 3k + 5 and multiply by b_k to get
-- the coefficient of (1 − s)^(k − 1) in (s G′)′.
def radialNum (k : Int) : Int :=
  k * ((k+1)*(3*k+1) - k*(3*k+5))

theorem radial_factor (k : Int) :
    radialNum k = -(k*(k-1)) := by
  unfold radialNum
  grind

theorem radial_sign (k : Int) (hk : 1 ≤ k) :
    radialNum k ≤ 0 ∧ (radialNum k = 0 ↔ k = 1) := by
  rw [radial_factor]
  by_cases h : k = 1
  · subst k
    decide
  · have hpos : 0 < k*(k-1) := Int.mul_pos (by omega) (by omega)
    omega

-- A pair of unequal indices in the covariance of n and 1/(3n+5).
-- By symmetry we may order i > j before clearing the positive denominators.
theorem slope_pair (i j : Int) (h : j < i) :
    (i-j)*((3*j+5)-(3*i+5)) = -(3*(i-j)^2) ∧
    (i-j)*((3*j+5)-(3*i+5)) < 0 := by
  constructor
  · grind
  · exact Int.mul_neg_of_pos_of_neg (by omega) (by omega)

-- For s = p/q and G = a/b, the numerator after differentiating
-- 3s G′ = (1+s) G/(1-s) − 1 and substituting the same equation.
theorem radial_ode (p q a b : Int) :
    6*p*q*a + (q+p)*((q+p)*a - (q-p)*b) =
      (q^2 + 8*p*q + p^2)*a - (q^2 - p^2)*b := by grind

-- The upper and lower rational bounds have this cross-product difference.
theorem gap_factor (p q : Int) :
    5*(q+p)*(q^2-p^2) - 2*(q-p)*(q^2+8*p*q+p^2) =
      3*(q-p)^3 := by grind

theorem gap_positive (p q : Int) (h : p < q) :
    2*(q-p)*(q^2+8*p*q+p^2) < 5*(q+p)*(q^2-p^2) := by
  apply Int.lt_of_sub_pos
  rw [gap_factor]
  exact Int.mul_pos (by decide) (Int.pow_pos (Int.sub_pos_of_lt h))

#print axioms radial_factor
#print axioms radial_sign
#print axioms slope_pair
#print axioms radial_ode
#print axioms gap_factor
#print axioms gap_positive
end Kernel
