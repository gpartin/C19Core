/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

module

public import C19Core.Fields

/-! The shared occupied-background contract for canonical LFM runs. -/

@[expose] public section

namespace LeanDirac

noncomputable section

def matterBackgroundDensity (state : State Site) (site : Site) : ℝ :=
  density (state.psi site)

structure OccupiedMatterBackground (state : State Site) : Prop where
  positive : ∀ site, 0 < matterBackgroundDensity state site

/-! New cosmological derivations consume this typed state. -/
structure CanonicalOccupiedState (Site : Type) where
  state : State Site
  background : OccupiedMatterBackground state

end
end LeanDirac
