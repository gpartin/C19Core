/-
Copyright (c) 2026 G. D. Partin.
Authors: G. D. Partin
-/
module

public import C19Core.Force

@[expose] public section
namespace LeanGauge
open LeanDirac
noncomputable section
variable {S E : Type}
variable [Fintype S] [Fintype E]
/-- One position-Verlet step for the two fields. -/
def advance (h : ℝ) (b : E → Bond S) (old now : State S) : State S :=
  let a := acceleration now b
  ⟨fun x i => 2 * now.psi x i - old.psi x i + (h : ℂ)^2 * a.psi x i,
   fun x i => 2 * now.chi x i - old.chi x i + (h : ℂ)^2 * a.chi x i⟩


/-- Reversal for the complete coupled two-layer map. -/
theorem advance_reverse (h : ℝ) (b : E → Bond S) (p q : State S) :
    advance h b (advance h b p q) q = p := by
  cases p
  simp only [advance]
  congr 1 <;> funext x j <;> ring

theorem advance_unique (h : ℝ) (b : E → Bond S) (p q : State S) :
    ∃! next : State S, advance h b next q = p := by
  refine ⟨advance h b p q, advance_reverse h b p q, ?_⟩
  intro next hn
  rw [← hn, advance_reverse]
end
end LeanGauge
