import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Algebraic certificates for the three-to-two notebook deletion criterion.
The probabilistic reduction to Gaussian moment ratios is a separate argument. -/

open scoped BigOperators

namespace NotebookSpectrum

/-- Fraction-free variance identity for a finite spectrum. -/
theorem trace_variance {ι : Type*} [Fintype ι] (a : ι → ℝ) :
    let t := ∑ i, a i
    let b := ∑ i, a i ^ 2
    let c := ∑ i, a i ^ 3
    t * (t * c - b ^ 2) = ∑ i, a i * (t * a i - b) ^ 2 := by
  dsimp only
  let t := ∑ i, a i
  let b := ∑ i, a i ^ 2
  let c := ∑ i, a i ^ 3
  change t * (t * c - b ^ 2) = ∑ i, a i * (t * a i - b) ^ 2
  calc
    _ = t ^ 2 * c - (2 * t * b) * b + b ^ 2 * t := by ring
    _ = ∑ i, (t ^ 2 * a i ^ 3 - (2 * t * b) * a i ^ 2 + b ^ 2 * a i) := by
      rw [Finset.sum_add_distrib, Finset.sum_sub_distrib]
      simp only [Finset.mul_sum, t, b, c]
    _ = _ := Finset.sum_congr rfl fun i _ => by ring

/-- A nonnegative spectrum has nonnegative trace variance. -/
theorem trace_variance_nonneg {ι : Type*} [Fintype ι]
    (a : ι → ℝ) (ha : ∀ i, 0 ≤ a i) (ht : 0 < ∑ i, a i) :
    0 ≤ (∑ i, a i) * (∑ i, a i ^ 3) - (∑ i, a i ^ 2) ^ 2 := by
  have hs : 0 ≤ ∑ i, a i * ((∑ j, a j) * a i - (∑ j, a j ^ 2)) ^ 2 :=
    Finset.sum_nonneg fun i _ => mul_nonneg (ha i) (sq_nonneg _)
  rw [← trace_variance a] at hs
  exact nonneg_of_mul_nonneg_right hs ht

/-- If the trace variance vanishes then each positive eigenvalue equals the ratio
of the second trace to the first. The conclusion remains fraction-free. -/
theorem positive_eigenvalue_of_zero_variance {ι : Type*} [Fintype ι]
    (a : ι → ℝ) (ha : ∀ i, 0 ≤ a i)
    (hvar : (∑ i, a i) * (∑ i, a i ^ 3) = (∑ i, a i ^ 2) ^ 2)
    (i : ι) (hi : 0 < a i) :
    (∑ j, a j) * a i = ∑ j, a j ^ 2 := by
  let t := ∑ j, a j
  let b := ∑ j, a j ^ 2
  let c := ∑ j, a j ^ 3
  change t * c = b ^ 2 at hvar
  change t * a i = b
  have hs : (∑ j, a j * (t * a j - b) ^ 2) = 0 := by
    rw [← show t * (t * c - b ^ 2) = _ from trace_variance a, hvar, sub_self, mul_zero]
  have hterm : a i * (t * a i - b) ^ 2 ≤ 0 := by
    rw [← hs]
    exact Finset.single_le_sum (fun j _ => mul_nonneg (ha j) (sq_nonneg (t * a j - b)))
      (Finset.mem_univ i)
  by_contra hne
  exact (not_lt_of_ge hterm) (mul_pos hi (sq_pos_of_ne_zero (sub_ne_zero.mpr hne)))

/-- Positive rescaling removes denominators from the repeated-minus-mixed ratio. -/
theorem repeated_mixed_gap (total t b c s : ℝ)
    (ht : t ≠ 0) (hd : t ^ 2 + 2 * b ≠ 0) :
    (t * (t ^ 2 + 2 * b)) *
        ((total + (4*t*b + 8*c)/(t^2 + 2*b)) - (total + 2*(b/t + s))) =
      8*(t*c - b^2) + 2*(b - t*s)*(t^2 + 2*b) := by
  field_simp
  ring

/-- Two repeated ratios equal to their shared mixed ratio force equal normalized
second traces and zero variance in both classes. -/
theorem two_class_rigidity
    (total t b c t' b' c' : ℝ)
    (ht : 0 < t) (ht' : 0 < t') (hb : 0 ≤ b) (hb' : 0 ≤ b')
    (hv : b^2 ≤ t*c) (hv' : b'^2 ≤ t'*c')
    (heq : total + (4*t*b + 8*c)/(t^2 + 2*b) = total + 2*(b/t + b'/t'))
    (heq' : total + (4*t'*b' + 8*c')/(t'^2 + 2*b') = total + 2*(b'/t' + b/t)) :
    b/t = b'/t' ∧ t*c = b^2 ∧ t'*c' = b'^2 := by
  have hd : 0 < t^2 + 2*b := by positivity
  have hd' : 0 < t'^2 + 2*b' := by positivity
  have h := repeated_mixed_gap total t b c (b'/t') ht.ne' hd.ne'
  have h' := repeated_mixed_gap total t' b' c' (b/t) ht'.ne' hd'.ne'
  rw [heq, sub_self, mul_zero] at h
  rw [heq', sub_self, mul_zero] at h'
  have hle : b ≤ t*(b'/t') := by
    by_contra! hc
    have hpos := mul_pos (show 0 < 2*(b - t*(b'/t')) by linarith) hd
    linarith
  have hle' : b' ≤ t'*(b/t) := by
    by_contra! hc
    have hpos := mul_pos (show 0 < 2*(b' - t'*(b/t)) by linarith) hd'
    linarith
  have hr : b/t = b'/t' :=
    le_antisymm ((div_le_iff₀ ht).2 (by simpa [mul_comm] using hle))
      ((div_le_iff₀ ht').2 (by simpa [mul_comm] using hle'))
  have hz : b - t*(b'/t') = 0 := by
    rw [← hr]
    field_simp
    ring
  have hz' : b' - t'*(b/t) = 0 := by
    rw [hr]
    field_simp
    ring
  rw [hz, mul_zero, zero_mul, add_zero] at h
  rw [hz', mul_zero, zero_mul, add_zero] at h'
  exact ⟨hr, by linarith, by linarith⟩

/-- The diagonal/mixed comparison for all distinct classes forces every
positive eigenvalue of every class to agree. No maximum argument is needed. -/
theorem common_positive_spectrum {G ι : Type*} [Nontrivial G] [Fintype ι]
    (a : G → ι → ℝ) (total : ℝ)
    (ha : ∀ g i, 0 ≤ a g i)
    (ht : ∀ g, 0 < ∑ i, a g i)
    (heq : ∀ g h : G, g ≠ h →
      let t := ∑ i, a g i
      let b := ∑ i, a g i ^ 2
      let c := ∑ i, a g i ^ 3
      let t' := ∑ i, a h i
      let b' := ∑ i, a h i ^ 2
      total + (4*t*b + 8*c)/(t^2 + 2*b) = total + 2*(b/t + b'/t')) :
    ∃ r : ℝ, ∀ g i, 0 < a g i → a g i = r := by
  let t (g : G) := ∑ i, a g i
  let b (g : G) := ∑ i, a g i ^ 2
  let c (g : G) := ∑ i, a g i ^ 3
  have hpair (g h : G) (hne : g ≠ h) :
      b g / t g = b h / t h ∧ t g * c g = (b g)^2 ∧ t h * c h = (b h)^2 :=
    two_class_rigidity total (t g) (b g) (c g) (t h) (b h) (c h)
      (ht g) (ht h) (Finset.sum_nonneg fun i _ => sq_nonneg (a g i))
      (Finset.sum_nonneg fun i _ => sq_nonneg (a h i))
      (sub_nonneg.mp (trace_variance_nonneg (a g) (ha g) (ht g)))
      (sub_nonneg.mp (trace_variance_nonneg (a h) (ha h) (ht h)))
      (heq g h hne) (heq h g hne.symm)
  let g₀ : G := Classical.choice (inferInstance : Nonempty G)
  refine ⟨b g₀ / t g₀, fun g i hi => ?_⟩
  obtain ⟨h, hne⟩ := exists_ne g
  have hvar := (hpair g h hne.symm).2.1
  have hv : t g * a g i = b g := positive_eigenvalue_of_zero_variance (a g) (ha g) hvar i hi
  have hval : a g i = b g / t g :=
    (eq_div_iff (ht g).ne').2 (by simpa [mul_comm] using hv)
  rw [hval]
  by_cases hsame : g = g₀
  · rw [hsame]
  · exact (hpair g g₀ hsame).1

end NotebookSpectrum
