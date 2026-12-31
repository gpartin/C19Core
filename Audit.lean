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
import C19Core.Extensions.CoarseGraining
import C19Core.Extensions.Incident
import C19Core.Extensions.InfiniteDynamics
import C19Core.Extensions.Stencil
import C19Core.Fields
import C19Core.Force
import C19Core.Geometry
import C19Core.MatterCharge
import C19Core.Normalization
import C19Core.RestoringEnergySelection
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
    "C19Core.Extensions.CoarseGraining",
    "C19Core.Extensions.CoarseGraining.Blocks",
    "C19Core.Extensions.CoarseGraining.Governing",
    "C19Core.Extensions.CoarseGraining.EnergyBalance",
    "C19Core.Extensions.CoarseGraining.Closure",
    "C19Core.Extensions.CoarseGraining.LongWaveSector",
    "C19Core.Extensions.CoarseGraining.LongWaveEquations",
    "C19Core.Extensions.CoarseGraining.LongWaveConvergence",
    "C19Core.Extensions.CoarseGraining.CenteredStability",
    "C19Core.Extensions.CoarseGraining.AreaLongWave",
    "C19Core.Extensions.CoarseGraining.AreaStability",
    "C19Core.Extensions.CoarseGraining.AreaConvergence",
    "C19Core.Extensions.CoarseGraining.AreaProfiles",
    "C19Core.Extensions.CoarseGraining.OperationalOrbit",
    "C19Core.Extensions.CoarseGraining.OperationalScale",
    "C19Core.Extensions.CoarseGraining.SlowEnvelope",
    "C19Core.Extensions.CoarseGraining.CarrierRotation",
    "C19Core.Extensions.CoarseGraining.TwoChiWave",
    "C19Core.Extensions.CoarseGraining.TwoChiPhaseLimit",
    "C19Core.Extensions.CoarseGraining.PhaseModulation",
    "C19Core.Extensions.CoarseGraining.AmplitudeTangent",
    "C19Core.Extensions.CoarseGraining.PhasePopulation",
    "C19Core.Extensions.Incident",
    "C19Core.Extensions.InfiniteDynamics",
    "C19Core.Extensions.Stencil",
    "C19Core.Fields",
    "C19Core.Force",
    "C19Core.Geometry",
    "C19Core.MatterCharge",
    "C19Core.Normalization",
    "C19Core.RestoringEnergySelection",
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
#print axioms LeanGauge.Matter.continuity
#print axioms LeanGauge.Matter.total_charge
#print axioms LeanEinstein.Stage1.equations_of_motion
#print axioms LeanEinstein.Stage1.incident_is_native

section CoarseGrainingChecks
open LeanDirac C19Core.CoarseGraining

private def origin : PeriodicCubicSite 4 := fun _ => 0

-- The west face and southwest edge wrap and cross a block boundary.
example : ((periodicPartition 2 2).label (periodicC19Neighbor 4 origin 1)) 0 = 1 := by decide
example : ((periodicPartition 2 2).label (periodicC19Neighbor 4 origin 6)) 1 = 1 := by decide
example : c19Weight (1 : C19Neighbor) = 2 ∧ c19Weight (6 : C19Neighbor) = 1 := by
  norm_num [c19Weight]

example (q : State (PeriodicCubicSite 4)) :
    let p := Partition.singleton (PeriodicCubicSite 4)
    let g := periodicC19Geometry 4
    blockAcceleration p q (c19Bond g) = LeanGauge.acceleration q (c19Bond g) := by
  exact (blockAcceleration_eq _ q _).trans (Partition.singleton_fields _)

example [DecidableEq (PeriodicCubicSite 4)] (q v : State (PeriodicCubicSite 4))
    (r : Finset (PeriodicCubicSite 4)) :
    outwardPower (Finset.univ \ r) q v (c19Bond (periodicC19Geometry 4)) =
      -outwardPower r q v (c19Bond (periodicC19Geometry 4)) :=
  outwardPower_compl r q v (c19Bond (periodicC19Geometry 4))

#print axioms C19Core.CoarseGraining.Partition.mean_coarsen
#print axioms C19Core.CoarseGraining.block_advance
#print axioms C19Core.CoarseGraining.block_advance_chi
#print axioms C19Core.CoarseGraining.region_energy_hasDerivAt
#print axioms C19Core.CoarseGraining.region_centered_energy_balance
#print axioms C19Core.CoarseGraining.axial_centered_moments
#print axioms C19Core.CoarseGraining.means_do_not_close
example (q r : Amplitudes (PeriodicCubicSite 4)) (h : ℝ) :
    LeanGauge.advance h (c19Bond (periodicC19Geometry 4)) (collinear q) (collinear r) =
      collinear (collinearStep (periodicC19Geometry 4) h q r) :=
  nativeStep_collinear _ _ _ _

example (L : ℕ) [Fintype (PeriodicCubicSite L)] (h : ℝ) (q r : Amplitudes (PeriodicCubicSite L))
    (hh : h ≠ 0) :
    (kickDrift (periodicC19Geometry L) h (phaseFromLayers h q r) 0).position =
      collinearStep (periodicC19Geometry L) h q r :=
  congrArg Phase.position (kickDrift_native _ _ hh _ _)

example (H : Hessian) : ∑ n, c19Weight n * directionalCurvature H n = 12 * trace H :=
  curvature_sum H

#check LeanDirac.c19_second_moment_isotropic
#check C19Core.CoarseGraining.spatialTaylor_of_profile
#print axioms C19Core.CoarseGraining.nativeStep_collinear
#print axioms C19Core.CoarseGraining.spatialTaylor_of_profile
#print axioms C19Core.CoarseGraining.temporalTaylor_of_smooth
#print axioms C19Core.CoarseGraining.coupled_consistency
#print axioms C19Core.CoarseGraining.longWave_convergence
#print axioms C19Core.CoarseGraining.local_limit_convergence
#print axioms C19Core.CoarseGraining.block_longWave_rate
#print axioms C19Core.CoarseGraining.correction_resolved

example (q r : State (PeriodicCubicSite 4)) (h : ℝ) :
    vectorLayer (LeanGauge.advance h (c19Bond (periodicC19Geometry 4)) q r) =
      2 • vectorLayer r - vectorLayer q +
        h^2 • vectorForce (periodicC19Geometry 4) (vectorLayer r) :=
  native_vector_step _ _ _ _

#check C19Core.CoarseGraining.effectiveVectorForce_rows
#print axioms C19Core.CoarseGraining.native_vector_force
#print axioms C19Core.CoarseGraining.effectiveVectorForce_rows
#print axioms C19Core.CoarseGraining.smooth_reference_consistency
#print axioms C19Core.CoarseGraining.vectorForce_lipschitz
#print axioms C19Core.CoarseGraining.full_vector_convergence
#print axioms C19Core.CoarseGraining.full_vector_rate
#print axioms C19Core.CoarseGraining.vector_block_error
#print axioms C19Core.CoarseGraining.transverse_area_response
#print axioms C19Core.CoarseGraining.periodic_area_active
#print axioms C19Core.CoarseGraining.same_bits_same_means_different_area

example := matched_periodic_orbit_exists 8 (by decide) 324 0
  (by norm_num) (by norm_num) (by norm_num)

#print axioms C19Core.CoarseGraining.calibration_exact
#print axioms C19Core.CoarseGraining.axisWave_stencil
#print axioms C19Core.CoarseGraining.matched_periodic_orbit_exists
#print axioms C19Core.CoarseGraining.spatial_ruler_reading
#print axioms C19Core.CoarseGraining.observed_ruler_resolution_bound
#print axioms C19Core.CoarseGraining.observed_slow_clock_rates
#print axioms C19Core.CoarseGraining.clock_rescaling_tradeoff
#print axioms C19Core.CoarseGraining.slow_clock_area_error
#print axioms C19Core.CoarseGraining.slow_clock_rest_lower_bound

#check C19Core.CoarseGraining.native_carrier_removed_pair
#print axioms C19Core.CoarseGraining.native_carrier_removed_pair
#print axioms C19Core.CoarseGraining.measured_envelope_on_chi_clock
#print axioms C19Core.CoarseGraining.chi_phase_converges_on_clock
#print axioms C19Core.CoarseGraining.relative_step_im_formula
#print axioms C19Core.CoarseGraining.chi_on_area_time
#check C19Core.CoarseGraining.periodic_twoChi_exact
#check C19Core.CoarseGraining.periodic_twoChi_slow_phases
#print axioms C19Core.CoarseGraining.periodic_twoChi_exact
#print axioms C19Core.CoarseGraining.twoChi_measured_beat
#print axioms C19Core.CoarseGraining.twoChi_measured_psi_shift
#print axioms C19Core.CoarseGraining.doubled_ruler_from_chord
#print axioms C19Core.CoarseGraining.sample_fixed_measured_time
#print axioms C19Core.CoarseGraining.periodic_twoChi_slow_phases
#print axioms C19Core.CoarseGraining.twoChi_chi_response_witness
#print axioms C19Core.CoarseGraining.twoChi_psi_response_positive
#check C19Core.CoarseGraining.polarized_vector_force
#check C19Core.CoarseGraining.phase_pair_separates_at_measured_time
#print axioms C19Core.CoarseGraining.polarized_vector_force
#print axioms C19Core.CoarseGraining.common_chi_phase_unobserved
#print axioms C19Core.CoarseGraining.common_chi_phase_ripple_tangent
#print axioms C19Core.CoarseGraining.twisted_initial_readouts
#print axioms C19Core.CoarseGraining.phase_closure_witness_histories
#print axioms C19Core.CoarseGraining.phase_pair_separates_at_measured_time
#print axioms C19Core.CoarseGraining.phase_only_closure_counterexample
#check C19Core.CoarseGraining.polarized_native_step_derivative
#check C19Core.CoarseGraining.three_phase_population_counterexample
#print axioms C19Core.CoarseGraining.polarized_force_derivative
#print axioms C19Core.CoarseGraining.polarized_native_step_derivative
#print axioms C19Core.CoarseGraining.three_phase_population_counterexample
#print axioms C19Core.CoarseGraining.occupied_local_density_curvature_negative
end CoarseGrainingChecks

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
