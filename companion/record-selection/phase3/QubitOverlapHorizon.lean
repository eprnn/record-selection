import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace QubitOverlapHorizon

/-- After clearing the positive denominators in the one-mark and two-mark comparisons,
    equality forces both deviations of a class effect from proportionality to vanish. -/
theorem equal_prefix_forces_proportional
    (m d q b c : ℝ) (hd : 0 < d) (hm : d ≤ m) (hq : 1 < q)
    (first : b * d * m * (q * m^2 - d^2) = 0)
    (second : b = 0 → 2 * c^2 * d^2 = 0) : b = 0 ∧ c = 0 := by
  have mpos : 0 < m := lt_of_lt_of_le hd hm
  have sqle : d^2 ≤ m^2 := by nlinarith [mul_nonneg (sub_nonneg.mpr hm) (le_of_lt (add_pos mpos hd))]
  have extra : 0 < (q - 1) * m^2 := mul_pos (sub_pos.mpr hq) (sq_pos_of_pos mpos)
  have pos : 0 < q * m^2 - d^2 := by nlinarith
  have nz : d * m * (q * m^2 - d^2) ≠ 0 := ne_of_gt (by positivity)
  have eq : b * (d * m * (q * m^2 - d^2)) = 0 := by simpa only [mul_assoc] using first
  have bz : b = 0 := (mul_eq_zero.mp eq).resolve_right nz
  have cz : c^2 = 0 := by
    have eq2 : c^2 * (2*d^2) = 0 := by nlinarith [second bz]
    exact (mul_eq_zero.mp eq2).resolve_right (ne_of_gt (by positivity))
  exact ⟨bz, by nlinarith⟩

example : (5/19 : ℚ) - 11/42 = 1/798 := by norm_num
example : (29/112 : ℚ) - 31/120 = 1/1680 := by norm_num

end QubitOverlapHorizon
