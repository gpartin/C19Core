# C19Core

A shared Lean foundation for the V3.7 action (Paper 45 v40.5). The root
import exposes two native complex three-component fields, weighted directed
bonds, the potential, its real-coordinate first variation and a coupled
centered time step. It uses only Mathlib as a direct dependency.

## Research preprint

[C19Core: Variational Dynamics, Conservation, and Controlled Long-Wave Approximation for a Reciprocal Two-Field Lattice](paper/C19Core-paper.pdf) (version 1.2, January 1, 2027; [LaTeX source](paper/C19Core-paper.tex)).
The manuscript retains the original action, exact phase-charge balance and conditional full-vector long-wave error estimate, and adds the accepted mean-only closure obstruction and scoped sector identities at [LeanPool PR #1520](https://github.com/LeanPool/lean-pool/pull/1520), source pin `08d4e14fc0b26857a08f631224cb58794a5abeae`.
Version 1.2 additionally documents the accepted [restoring-energy comparison #1807](https://github.com/LeanPool/lean-pool/pull/1807), with the precise finite aligned-domain scope and lower-power counterprofiles. It is a research preprint, published on Zenodo: [version 1.2 DOI 10.5281/zenodo.25884091](https://doi.org/10.5281/zenodo.25884091); [stable concept DOI](https://doi.org/10.5281/zenodo.25642149).
The [version 1.1 deposit](https://doi.org/10.5281/zenodo.25694933), [version 1.0 deposit](https://doi.org/10.5281/zenodo.25642150) and its exact original manuscript files are preserved in the [edition archive](paper/README.md).
All manuscripts are [CC BY-NC-ND 4.0](paper/LICENSE.md); the repository code remains under its applicable MIT license and notices.

## Proof map

| Module | Entry points and scope |
| --- | --- |
| Fields, Normalization, Geometry, Area | Native state and velocity, equal kinetic weights, 6 faces and 12 edges, exterior area |
| Action, Differential, Variation | `LeanDirac.substrate_action` and `LeanDirac.substrate_action_variation` on finite lattices |
| Force, Step | `LeanGauge.force_derivative`, `advance_reverse` and `advance_unique` for both fields |
| MatterCharge | Exact finite-site Ψ phase-charge continuity and total conservation for the full live-χ centered step; this is signed native phase charge, not an identification with electric charge |
| Stationarity | `LeanEinstein.Stage1.equations_of_motion` for a nonzero timestep and all component directions |
| Extensions.Incident | Infinite-lattice local potential, its two-endpoint decomposition and free evolution predicate |
| Extensions.Stencil | Fourier symbol and low-momentum remainder |
| Extensions.InfiniteDynamics | Shared unrestricted two-field gradients, unique centered step and Cauchy history; weighted-stencil equivariance (LeanPool #1497) |
| Extensions.CoarseGraining | Exact block evolution, V3.7 long-wave convergence with active area, and occupied amplitude and phase dynamics |
| RestoringEnergySelection | Finite native spring-to-sixth-well bound and explicit lower-power obstructions; [conditional energy selection and proof scope](research/RESTORING_ENERGY_SELECTION.md) |

The legacy namespaces keep the original APIs usable without importing those
projects. The separate Compatibility implementation retains the independent
stationarity proof. Audit.lean compares both finite actions for arbitrary
states and checks the periodic geometries. Import C19Core.Extensions.Incident
explicitly for the infinite-lattice formulation. Its legacy helpers are
isolated from the default import.

The mathematical scope includes shared coarse-graining and convergence
results. Proofs about particular particles, material clocks and physical
observables belong in their respective projects. Historical actions keep
their original hypotheses and release revisions.

See [action and equations](FRAMEWORK.md). Depend on a reviewed Git commit
using a Lake `[[require]]` entry for `C19Core` with
`git = "https://github.com/gpartin/C19Core.git"` and a full commit as `rev`.

Import `C19Core.Extensions.CoarseGraining` for the shared block identities
and the finite-native-time long-wave limit. The
[coarse-graining plan](COARSE_GRAINING_PLAN.md) states both limiting
equations, the first spatial correction and their verification.

Import `C19Core.RestoringEnergySelection` explicitly for the finite-volume justification of the sixth-power radial well. It leaves the action and existing root import unchanged; the full infinite-vector completion remains a mathematical argument rather than an end-to-end Lean theorem.

## Reproduce

Install elan and Python 3.10 or later. From the repository root run

```sh
lake exe cache get
python verify.py
```

Lean 4.37.0 and Mathlib revision
`b19a33db3379b26e9dd8e640ee93c4f0548fca0a` are pinned.
The verifier builds every local module, checks module coverage and inspects
compiled declarations for dependencies outside propext, Classical.choice
and Quot.sound. Older imports can produce module-system style warnings.

[Sources and original license notices](NOTICE.md). The audit is adapted
from [LeanDirac.EnvironmentAudit](https://github.com/gpartin/LeanDiracDerivation/blob/b8e8807cbb5661446389094e208c5684befb2c74/LeanDirac/EnvironmentAudit.lean).


[Support independent mathematical research](https://emergentphysicslab.com/sponsor)
