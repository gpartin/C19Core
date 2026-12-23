/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

import Mathlib.Util.AssertNoSorry
import C19Core
import C19Core.Action
import C19Core.Area
import C19Core.Background
import C19Core.BackgroundContract
import C19Core.BondCurrent
import C19Core.Compatibility.Infinite
import C19Core.Compatibility.V37
import C19Core.Compatibility.VariationalTools
import C19Core.Differential
import C19Core.Extensions.Incident
import C19Core.Extensions.InfiniteDynamics
import C19Core.Extensions.Stencil
import C19Core.Fields
import C19Core.Force
import C19Core.Geometry
import C19Core.Normalization
import C19Core.Stationarity
import C19Core.Step
import C19Core.Variation

open Lean Meta Elab Command

private meta def allowedFoundationAxiom (name : Name) : Bool :=
  name == ``propext || name == ``Classical.choice || name == ``Quot.sound

run_cmd do
  let expected : List String := ["C19Core",
    "C19Core.Action",
    "C19Core.Area",
    "C19Core.Background",
    "C19Core.BackgroundContract",
    "C19Core.BondCurrent",
    "C19Core.Compatibility.Infinite",
    "C19Core.Compatibility.V37",
    "C19Core.Compatibility.VariationalTools",
    "C19Core.Differential",
    "C19Core.Extensions.Incident",
    "C19Core.Extensions.InfiniteDynamics",
    "C19Core.Extensions.Stencil",
    "C19Core.Fields",
    "C19Core.Force",
    "C19Core.Geometry",
    "C19Core.Normalization",
    "C19Core.Stationarity",
    "C19Core.Step",
    "C19Core.Variation"]
  let env ← getEnv
  for m in expected do
    unless env.header.moduleNames.any (fun n => n.toString == m) do
      throwError "missing module {m}"
  for h : moduleIdx in *...env.header.moduleNames.size do
    let moduleName := env.header.moduleNames[moduleIdx]
    if expected.contains moduleName.toString then
      logInfo m!"C19Core_AUDITED_MODULE {moduleName}"
      let moduleData := env.header.moduleData[moduleIdx]!
      for h : declarationIdx in *...moduleData.constNames.size do
        let name := moduleData.constNames[declarationIdx]
        let some _info := env.find? name |
          throwError "production declaration missing from environment: {name}"
        let axioms ← Lean.collectAxioms name
        if axioms.contains name then
          throwError "custom axiom declaration in production module: {name}"
        if axioms.contains ``sorryAx then
          throwError "production declaration contains sorry: {name}"
        for axiomName in axioms do
          unless allowedFoundationAxiom axiomName do
            throwError
              "production declaration {name} depends on nonstandard axiom: {axiomName}"
  logInfo "C19Core_ENVIRONMENT_AUDIT_PASS"

#print axioms LeanDirac.substrate_action
#print axioms LeanDirac.substrate_action_variation
#print axioms LeanGauge.force_derivative
#print axioms LeanGauge.advance_reverse
#print axioms LeanGauge.advance_unique
#print axioms LeanEinstein.Stage1.equations_of_motion
#print axioms LeanEinstein.Stage1.incident_is_native

namespace C19Core.Comparison
noncomputable section
open LeanDirac LeanEinstein
def state {S : Type} (q : LeanDirac.State S) : V37Substrate.State S := ⟨q.psi,q.chi⟩
def velocity {S : Type} (v : LeanDirac.Velocity S) : V37Substrate.Velocity S := ⟨v.psiDot,v.chiDot⟩
def lattice {S : Type} (g : LeanDirac.C19Lattice S) : V37Substrate.C19Lattice S :=
  ⟨g.neighbor,g.neighbor_reverse⟩

/-- Equality before linearization, for every state, velocity and reciprocal
C19 geometry, including both directed energy sums and the radial well. -/
theorem action_agrees {S : Type} [Fintype S] (q : LeanDirac.State S)
    (v : LeanDirac.Velocity S) (g : LeanDirac.C19Lattice S) :
    V37Substrate.action (lattice g) (state q) (velocity v)=
      normalizedSubstrateC19Lagrangian q v g := by
  rw [normalized_substrate_action_uses_equal_grade_kinetic_weight]
  rfl

theorem periodic_geometry (L : ℕ) :
    lattice (periodicC19Geometry L)=V37Substrate.periodicC19Geometry L := rfl

end
end C19Core.Comparison
