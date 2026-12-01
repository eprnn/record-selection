import Mathlib.RingTheory.Polynomial.Basic

namespace FixedDimensionHorizon

/-- A finite prefix suffices to test the vanishing of a sequence of families of
    polynomials in a fixed number of variables, uniformly over evaluations. -/
theorem finite_prefix {k : Type*} [CommRing k] [IsNoetherianRing k] (vars : ℕ)
    (tests : ℕ → Set (MvPolynomial (Fin vars) k)) :
    ∃ h : ℕ, ∀ (K : Ideal (MvPolynomial (Fin vars) k)),
      (∀ j ≤ h, tests j ⊆ K) → ∀ j, tests j ⊆ K := by
  let R := MvPolynomial (Fin vars) k
  let chain : ℕ →o Ideal R :=
    { toFun := fun n => Ideal.span {p | ∃ j ≤ n, p ∈ tests j}
      monotone' := by
        intro a b hab
        apply Ideal.span_mono
        rintro p ⟨j, hja, hp⟩
        exact ⟨j, hja.trans hab, hp⟩ }
  obtain ⟨h, hstable⟩ := monotone_stabilizes_iff_noetherian.mpr
    (inferInstance : IsNoetherianRing (MvPolynomial (Fin vars) k)) chain
  refine ⟨h, ?_⟩
  intro K first j p hp
  have hle : chain h ≤ K := by
    apply Ideal.span_le.mpr
    rintro x ⟨i, hih, hx⟩
    exact first i hih hx
  have belongs : p ∈ chain j := Ideal.subset_span ⟨j, le_rfl, hp⟩
  rcases le_total j h with hj | hj
  · exact hle (chain.monotone hj belongs)
  · exact hle (hstable j hj ▸ belongs)

end FixedDimensionHorizon
