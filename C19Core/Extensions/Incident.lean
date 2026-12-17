import C19Core.Stationarity
import C19Core.Compatibility.Infinite
namespace LeanEinstein.Stage1
noncomputable section
open BigOperators Filter Topology Set V37Substrate
open Stage1Native.SharedAction (CubicSite infiniteGeometry)
/-- The site potential differentiated in the infinite-lattice existence proofs consists
precisely of the onsite term and the two directed copies of each incident V3.7 bond. -/
theorem incident_is_native (q : State CubicSite) (i : CubicSite) (p c : C3) :
    FlatClock.incident 19 q i p c = incidentPotential infiniteGeometry q i p c := by
  rw [incident_expansion]
  unfold FlatClock.incident springSourceSitePotential cubeTraceSitePotential
    chiSpatialIncidentEnergy FlatClock.well onsite radialWell chi0
  ring

def FreelyEvolves (h : ℝ) (q : ℕ → State CubicSite) :=
  ∀ n, EulerStepForSitePotential (incidentPotential infiniteGeometry) 1 h
    (q n) (q (n+1)) (q (n+2))


end
end LeanEinstein.Stage1
namespace LeanEinstein.Stage2
abbrev Site := FlatClock.Site
end LeanEinstein.Stage2
