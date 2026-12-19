import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
Algebra for the angular numerator and the two strict positivity tests.
The interval enclosures and geometric arguments are separate.
-/
namespace Retrograde

def numerator (x y X Y a g b P Q : ℝ) : ℝ :=
  (x-X) * (-g - b*x - X*y + Y*x + 2*y*Q) -
  (y+Y) * (-a + b*y - X*x - Y*y - 2*y*P)

theorem outer_expansion (x y X Y a g b P Q : ℝ) :
    numerator x y X Y a g b P Q =
    (Y-b)*(x^2+y^2) + a*Y + g*X +
    (a + Y*(Y-b) + X^2)*y + (b*X-g)*x +
    2*y*(Q*(x-X)+P*(y+Y)) := by
  unfold numerator
  ring

/-- Elimination of the two constant terms by the binding equations. -/
theorem binding_subtraction (x y X Y a g b P Q a₀ g₀ b₀ : ℝ)
    (hP : 2*Y*P = X^2-Y^2+b₀*Y+a₀)
    (hQ : 2*Y*Q = (2*Y-b₀)*X-g₀) :
    numerator x y X Y a g b P Q =
    (Y-b)*((x-X)^2+(y+Y)^2) +
    (a-a₀+(b-b₀)*Y)*(y+Y) - (g-g₀+(b-b₀)*X)*(x-X) +
    2*(y+Y)*(Q*(x-X)+P*(y+Y)) := by
  unfold numerator
  linear_combination -(y+Y)*hP - (x-X)*hQ

/-- The energy secant and the radial divided difference give a quadratic form. -/
theorem secant (x y X Y a g b P Q a₀ g₀ b₀ r u m A E t j k : ℝ)
    (hP : 2*Y*P = X^2-Y^2+b₀*Y+a₀)
    (hQ : 2*Y*Q = (2*Y-b₀)*X-g₀)
    (ha : a-a₀+(b-b₀)*Y = (r-u)*A)
    (hg : g-g₀+(b-b₀)*X = (r-u)*E)
    (hf : m*(r-u) = -r*((x^2+y^2)-(X^2+Y^2)))
    (hx : x-X = t*j) (hy : y+Y = t*k)
    (hn : j^2+k^2 = 1) :
    m * numerator x y X Y a g b P Q =
      t^2 * (m*(Y-b+2*k*(Q*j+P*k)) +
        r*(E*j-A*k)*((x+X)*j+(y-Y)*k)) := by
  have he : m*(r-u) = -r*t*((x+X)*j+(y-Y)*k) := by
    rw [hf]
    linear_combination -r*(x+X)*hx - r*(y-Y)*hy
  rw [binding_subtraction _ _ _ _ _ _ _ _ _ _ _ _ hP hQ, ha, hg, hx, hy]
  linear_combination (A*k-E*j)*t*he + m*(Y-b)*t^2*hn

theorem dot_lower (x y u v s c : ℝ)
    (hs : 0 ≤ s) (hc : 0 ≤ c)
    (h : x^2+y^2 ≤ s^2) (h' : u^2+v^2 ≤ c^2) :
    -(s*c) ≤ x*u+y*v := by
  have e : (x*u+y*v)^2 ≤ (s*c)^2 := by
    have hh := mul_le_mul h h' (by positivity) (sq_nonneg s)
    nlinarith only [hh, sq_nonneg (x*v-y*u)]
  nlinarith only [e, mul_nonneg hs hc]

/-- Positivity by the two Cauchy bounds on the unscaled outer numerator. -/
theorem outer_positive (x y X Y a g b P Q s c d limit : ℝ)
    (hs : 0 ≤ s) (hc : 0 ≤ c) (hd : 0 ≤ d) (hl : 0 ≤ limit)
    (hsq : x^2+y^2 = s^2)
    (hcq : (b*X-g)^2+(a+Y*(Y-b)+X^2)^2 ≤ c^2)
    (hdq : (x-X)^2+(y+Y)^2 ≤ d^2)
    (hpq : P^2+Q^2 ≤ limit^2)
    (margin : s*c+2*s*d*limit < (Y-b)*s^2+a*Y+g*X) :
    0 < numerator x y X Y a g b P Q := by
  have h := dot_lower _ _ _ _ _ _ hs hc hsq.le hcq
  have hq : (y*Q)^2+(y*P)^2 ≤ (s*limit)^2 := by
    have hy : y^2 ≤ s^2 := by nlinarith only [hsq,sq_nonneg x]
    have hh := mul_le_mul hy hpq (by positivity) (sq_nonneg s)
    linarith only [hh]
  have h2 := dot_lower _ _ _ _ _ _ hd (mul_nonneg hs hl) hdq hq
  rw [outer_expansion, hsq]
  linarith only [h,h2,margin]

/-- Complete the square in the unfavorable part of the inner secant. -/
theorem inner_loss (A Y k h c : ℝ)
    (ha : 0 ≤ A) (hy : 0 < Y) (hh : h^2 ≤ c^2) :
    -(A*c^2/(4*Y)) ≤ -A*k*(h-Y*k) := by
  rw [neg_le, le_div_iff₀ (by positivity)]
  have h0 : 4*Y*k*(h-Y*k) ≤ c^2 := by
    nlinarith only [hh,sq_nonneg (2*Y*k-h)]
  linarith only [mul_le_mul_of_nonneg_left h0 ha]

theorem inner_positive (m r t A E j k H P Q Y b loss err : ℝ)
    (hm : 0 < m) (hr : 0 ≤ r) (ht : 0 < t)
    (h1 : -loss ≤ -A*k*H) (h2 : -err ≤ E*j*H)
    (h3 : -(11/100:ℝ) ≤ 2*k*(Q*j+P*k))
    (margin : r*(loss+err) < m*(Y-b-11/100)) :
    0 < t^2 * (m*(Y-b+2*k*(Q*j+P*k)) + r*(E*j-A*k)*H) := by
  apply mul_pos (by positivity)
  linarith only [mul_le_mul_of_nonneg_left h1 hr, mul_le_mul_of_nonneg_left h2 hr,
    mul_le_mul_of_nonneg_left h3 hm.le, margin]

#print axioms outer_expansion
#print axioms binding_subtraction
#print axioms secant
#print axioms dot_lower
#print axioms outer_positive
#print axioms inner_loss
#print axioms inner_positive

end Retrograde
