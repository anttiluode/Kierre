/-
The algebra behind Kierre.  Plain Lean 4 (checked with 4.30.0), no Mathlib, no `sorry`.
If u*v = 1, the magma  x ◇ y = v*x - u*y  satisfies law 1117, and law 2538 misses by exactly (1 - v*u)*(x + u*z).
The analysis (winding number = trace of the commutator) is in PROOF.md and is not formalised here.
-/
namespace Kierre
open Lean.Grind
variable {R : Type u} [Ring R]

def op (u v : R) (x y : R) : R := v * x - u * y

theorem cancel (u v : R) (h : u * v = 1) (t : R) : u * (v * t) = t := by
  rw [← Semiring.mul_assoc, h, Semiring.one_mul]

theorem mn (a b : R) : a * -b = -(a * b) := by grind
theorem nm (a b : R) : -a * b = -(a * b) := by grind
theorem nn (a : R) : - -a = a := by grind
theorem na (a b : R) : -(a + b) = -a + -b := by grind
theorem sn (a b : R) : a - b = a + -b := by grind

/-- Law 1117 always holds. -/
theorem law1117 (u v : R) (h : u * v = 1) (x y z : R) :
    x = op u v y (op u v (op u v y (op u v x z)) z) := by
  have e := cancel u v h
  simp only [op, sn, Semiring.left_distrib, mn, nn, na, e]
  grind

/-- Law 2538 misses by exactly the empty-room projection 1 - v*u applied to x + u*z. -/
theorem law2538_defect (u v : R) (h : u * v = 1) (x y z : R) :
    op u v (op u v y (op u v (op u v y x) z)) z = x - (1 - v * u) * (x + u * z) := by
  have e := cancel u v h
  simp only [op, sn, Semiring.left_distrib, Semiring.right_distrib, mn, nm, nn, na, e,
    Semiring.one_mul, Semiring.mul_assoc]
  grind

/-- The defect is a projection. -/
theorem empty_room_projection (u v : R) (h : u * v = 1) : (1 - v * u) * (1 - v * u) = 1 - v * u := by
  have e := cancel u v h
  simp only [sn, Semiring.left_distrib, Semiring.right_distrib, mn, nm, nn, na, e,
    Semiring.one_mul, Semiring.mul_one, Semiring.mul_assoc]
  grind

/-- Law 2538 holds exactly when the inverse is two-sided. -/
theorem law2538_iff (u v : R) (h : u * v = 1) :
    (∀ x y z : R, x = op u v (op u v y (op u v (op u v y x) z)) z) ↔ v * u = 1 := by
  constructor
  · intro g
    have k := g 1 0 0
    rw [law2538_defect u v h, Semiring.mul_zero, Semiring.add_zero, Semiring.mul_one] at k
    grind
  · intro k x y z
    have p : (1 - v * u : R) = 0 := by rw [k]; grind
    rw [law2538_defect u v h, p, Semiring.zero_mul]
    grind

end Kierre
#print axioms Kierre.law1117
#print axioms Kierre.law2538_defect
#print axioms Kierre.empty_room_projection
#print axioms Kierre.law2538_iff
