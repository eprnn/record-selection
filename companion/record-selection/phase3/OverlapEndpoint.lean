import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! The linear-algebra obstruction once endpoint tails identify the two ranks,
and arithmetic for the noncommuting fourth-success diagnostic. -/

namespace OverlapEndpoint

/-- An injective sum has no common kernel. Its two summands' range dimensions
must cover the input dimension, without any positivity assumption. -/
theorem input_finrank_le_sum_range_finranks
    {V : Type*} [AddCommGroup V] [Module ℝ V] [FiniteDimensional ℝ V]
    (lower upper : V →ₗ[ℝ] V) (hinj : Function.Injective (lower + upper)) :
    Module.finrank ℝ V ≤
      Module.finrank ℝ (LinearMap.range lower) + Module.finrank ℝ (LinearMap.range upper) := by
  have hinf : LinearMap.ker lower ⊓ LinearMap.ker upper = ⊥ := by
    apply le_antisymm _ bot_le
    intro x hx
    have hl : lower x = 0 := hx.1
    have hu : upper x = 0 := hx.2
    have hs : (lower + upper) x = (lower + upper) 0 := by simp [hl, hu]
    simpa only [Submodule.mem_bot] using hinj hs
  have hker := Submodule.finrank_sup_add_finrank_inf_eq
    (LinearMap.ker lower) (LinearMap.ker upper)
  rw [hinf, finrank_bot, add_zero] at hker
  have hsup := Submodule.finrank_le (LinearMap.ker lower ⊔ LinearMap.ker upper)
  have hl := lower.finrank_range_add_finrank_ker
  have hu := upper.finrank_range_add_finrank_ker
  omega

/-- Equal endpoint ranks in the active space and a small extreme eigenspace
are impossible when each compressed endpoint operator has a nonzero kernel.
The hypothesis on each compressed kernel follows from endpoint attainment for
the positive endpoint forms. -/
theorem endpoint_rank_contradiction
    {V E : Type*} [AddCommGroup V] [Module ℝ V] [FiniteDimensional ℝ V]
    [AddCommGroup E] [Module ℝ E] [FiniteDimensional ℝ E]
    (lower upper : V →ₗ[ℝ] V) (lowerE upperE : E →ₗ[ℝ] E)
    (hinj : Function.Injective (lower + upper))
    (hsmall : 2 * Module.finrank ℝ E ≤ Module.finrank ℝ V)
    (hl : 0 < Module.finrank ℝ (LinearMap.ker lowerE))
    (hu : 0 < Module.finrank ℝ (LinearMap.ker upperE))
    (hlrank : Module.finrank ℝ (LinearMap.range lowerE) =
      Module.finrank ℝ (LinearMap.range lower))
    (hurank : Module.finrank ℝ (LinearMap.range upperE) =
      Module.finrank ℝ (LinearMap.range upper)) : False := by
  have hsum := input_finrank_le_sum_range_finranks lower upper hinj
  have hldim := lowerE.finrank_range_add_finrank_ker
  have hudim := upperE.finrank_range_add_finrank_ker
  omega

/-- A common tail with two positive two-sided power bounds has only one
exponent. This applies in particular to the half-integer rank exponents. -/
theorem tail_exponents_eq (f : ℝ → ℝ) (a b l₁ u₁ l₂ u₂ δ : ℝ)
    (hl₁ : 0 < l₁) (hu₁ : 0 < u₁) (hl₂ : 0 < l₂) (hu₂ : 0 < u₂)
    (hδ : 0 < δ)
    (h₁ : ∀ x, 0 < x → x < δ → l₁*x^a ≤ f x ∧ f x ≤ u₁*x^a)
    (h₂ : ∀ x, 0 < x → x < δ → l₂*x^b ≤ f x ∧ f x ≤ u₂*x^b) :
    a = b := by
  have order (s t l u : ℝ) (hl : 0 < l) (hu : 0 < u)
      (h : ∀ x, 0 < x → x < δ → l*x^s ≤ u*x^t) : t ≤ s := by
    by_contra! hst
    let k := t-s
    have hk : 0 < k := sub_pos.mpr hst
    let z : ℝ := (l/(2*u))^(k⁻¹)
    have hz : 0 < z := Real.rpow_pos_of_pos (by positivity) _
    let x := min (δ/2) z
    have hx : 0 < x := lt_min (by positivity) hz
    have hxd : x < δ := lt_of_le_of_lt (min_le_left _ _) (by linarith)
    have hpower : x^k ≤ l/(2*u) := by
      calc
        x^k ≤ z^k := Real.rpow_le_rpow hx.le (min_le_right _ _) hk.le
        _ = l/(2*u) := by
          dsimp only [z]
          rw [← Real.rpow_mul (by positivity), inv_mul_cancel₀ hk.ne', Real.rpow_one]
    have ht : x^t = x^s*x^k := by
      rw [← Real.rpow_add hx]
      congr 1
      dsimp [k]
      ring
    have hcancel : l ≤ u*x^k := by
      have hcross := h x hx hxd
      rw [ht, mul_left_comm u] at hcross
      exact le_of_mul_le_mul_left (by simpa only [mul_comm l] using hcross)
        (Real.rpow_pos_of_pos hx s)
    have hhalf : u * (l/(2*u)) = l/2 := by
      field_simp
    have hle : l ≤ l/2 :=
      hcancel.trans ((mul_le_mul_of_nonneg_left hpower hu.le).trans_eq hhalf)
    linarith
  exact le_antisymm
    (order b a l₂ u₁ hl₂ hu₁ fun x hx hxd => (h₂ x hx hxd).1.trans (h₁ x hx hxd).2)
    (order a b l₁ u₂ hl₁ hu₂ fun x hx hxd => (h₁ x hx hxd).1.trans (h₂ x hx hxd).2)

/-- Completing squares verifies the strict positivity of the two class
quadratic forms, ignoring the overall positive factor of one sixth. -/
theorem example_positive (a x y z : ℝ) (ha : a ^ 2 = 7)
    (hne : x ≠ 0 ∨ y ≠ 0 ∨ z ≠ 0) :
    0 < 3*x^2 + 2*y^2 + z^2 + a*x*y + x*z := by
  have hsplit : 3*x^2 + 2*y^2 + z^2 + a*x*y + x*z =
      (15/8 : ℝ)*x^2 + 2*(y+a*x/4)^2 + (z+x/2)^2 := by
    nlinarith [congrArg (fun t : ℝ => t*x^2) ha]
  rw [hsplit]
  by_cases hx : x = 0
  · simp [hx]
    rcases hne with hx' | hy | hz
    · contradiction
    · exact add_pos_of_pos_of_nonneg (mul_pos (by norm_num : (0 : ℝ) < 2) (sq_pos_of_ne_zero hy)) (sq_nonneg _)
    · exact add_pos_of_nonneg_of_pos (mul_nonneg (by norm_num : (0 : ℝ) ≤ 2) (sq_nonneg _))
        (sq_pos_of_ne_zero hz)
  · positivity

/-- Apply `example_positive` to both signs using a coordinate sign flip. -/
theorem example_negative_sign_positive (a x y z : ℝ) (ha : a ^ 2 = 7)
    (hne : x ≠ 0 ∨ y ≠ 0 ∨ z ≠ 0) :
    0 < 3*x^2 + 2*y^2 + z^2 - a*x*y - x*z := by
  have hn : -x ≠ 0 ∨ y ≠ 0 ∨ z ≠ 0 := by simpa using hne
  have h := example_positive a (-x) y z ha hn
  convert h using 1
  ring

/-- Arithmetic from the Gaussian cumulant and tilted-moment formulas to
the ordered distinct-pair probabilities. -/
theorem fourth_diagnostic :
    let k₁ : ℚ := 3 + 2 + 1
    let k₂ : ℚ := 2*(3^2 + 2^2 + 1)
    let k₃ : ℚ := 8*(3^3 + 2^3 + 1)
    let k₄ : ℚ := 48*(3^4 + 2^4 + 1)
    let s₂ := k₁^2 + k₂
    let s₃ := k₁^3 + 3*k₁*k₂ + k₃
    let s₄ := k₁^4 + 6*k₁^2*k₂ + 3*k₂^2 + 4*k₁*k₃ + k₄
    let d₂ := (7 : ℚ) + 1
    let d₂s := 7*(3*3 + 2*3 + 1) + (3*3 + 2 + 3)
    let d₂s₂ := 7*((3*3 + 2*3 + 1)^2 + 6*(3^2 + 2^2) + 2) +
      ((3*3 + 2 + 3)^2 + 6*(3^2 + 1) + 2*2^2)
    s₂ = 64 ∧ s₃ = 1008 ∧ s₄ = 21312 ∧ d₂s = 126 ∧ d₂s₂ = 2616 ∧
    (1 - d₂/s₂)/4 = 7/32 ∧ (1 - d₂s/s₃)/4 = 7/32 ∧
    (1 - d₂s₂/s₄)/4 = 779/3552 ∧ 779/3552 - (7/32 : ℚ) = 1/1776 := by
  norm_num

end OverlapEndpoint
