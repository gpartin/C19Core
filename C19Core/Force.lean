/-
Copyright (c) 2026 G. D. Partin.
Authors: G. D. Partin
-/
module

public import C19Core.Variation

@[expose] public section
namespace LeanGauge
open LeanDirac
noncomputable section
variable {S E : Type}
variable [Fintype S] [Fintype E]
/-- Real and imaginary coordinate probes for the unit kinetic metric. -/
def probe (x : S) (i : Fin 3) (z : ℂ) : S → C3 := by
  classical
  exact fun y j => if y = x ∧ j = i then z else 0

/-- The negative directional derivatives in the two real coordinates. -/
def force (s : State S) (b : E → Bond S) (v : ℂ → State S) : ℂ :=
  ⟨-substratePotentialFirstVariation 19 s (v 1) b,
   -substratePotentialFirstVariation 19 s (v Complex.I) b⟩

/-- Native acceleration at B = 1, evaluated before restricting any component. -/
def acceleration (s : State S) (b : E → Bond S) : State S :=
  ⟨fun x i => force s b (fun z => ⟨probe x i z, 0⟩),
   fun x i => force s b (fun z => ⟨0, probe x i z⟩)⟩

theorem force_derivative (s : State S) (b : E → Bond S) (v : ℂ → State S) (z : ℂ) :
    AnalyticHasDerivAt (fun t => substratePotential 19 (stateLine s (v z) t) b)
      (substratePotentialFirstVariation 19 s (v z) b) 0 :=
  substrate_potential_hasDerivAt 19 s (v z) b


end
end LeanGauge
