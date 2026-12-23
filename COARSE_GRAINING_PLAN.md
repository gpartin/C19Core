# Coarse-graining the V3.7 governing equations

This plan takes the two exact V3.7 governing equations from
[C19Core](README.md) and derives what they imply for blocks of cubes
and for waves resolved over many cubes. The main result is a coupled
Ψ–χ limit with stated preparations, scales, retained terms, and
error bounds. The particle and constant searches stay paused.

Reusable definitions and theorems will live under the optional
`C19Core.Extensions.CoarseGraining` import. A specific limit carries
its hypotheses in its statement. The project keeps C19Core's existing
direct dependency on Mathlib. Review and build the work in
the shared C19Workspace.

## Implementation through stage 4

- [Blocks](C19Core/Extensions/CoarseGraining/Blocks.lean) defines
  finite partitions and a periodic cubic tiling. The Lean audit
  exercises a face and an edge that wrap between blocks.
- [Governing](C19Core/Extensions/CoarseGraining/Governing.lean)
  gives both rows through `block_advance` and `block_advance_chi`.
  In either row the averaged force is minus the sum of the
  onsite gradients and the directed cut gradients divided by
  the block volume. A directed internal bond contributes the
  difference of its two area gradients, with its χ spring
  canceling. A crossing contributes the inside endpoint with
  its orientation sign. `mean_product` and `mean_wedge`
  exhibit the corrections when products are represented by means.
- [Energy balance](C19Core/Extensions/CoarseGraining/EnergyBalance.lean)
  derives the region identity from the full action. Each
  directed bond assigns half its energy to each endpoint.
  Shared interface powers have opposite signs and sum to the
  block's outward power. For the centered scheme the energy
  uses current potential and incoming staggered kinetic energy.
  The exact energy increment is outward power times the negative
  step size plus the explicit centered work defect. A complex 4³
  periodic check independently compared the directed cut and
  next-step energy. The balance residual was below `1e-12`.
  Halving the step reduced the sampled defect by approximately
  four each time, from `0.523799` to `0.130988` to `0.0327495`
  in magnitude on that prepared test. These values are a
  diagnostic of one trajectory step.
- [Closure](C19Core/Extensions/CoarseGraining/Closure.lean)
  derives an exact one-step rule in the real collinear class
  with spatially constant χ at each input layer. The current
  third Ψ amplitude moment enters GOV-01 and the current
  second moment enters GOV-02. The two input means and these
  moments predict both next axial block fields for this class.
  A periodic 2³ counterexample proves that any map using
  only the previous and current block fields fails in general.
  This is a one-step closure. The next χ layer may develop
  intra-block variation, so its iteration needs further work.

Proof review checked endpoint signs against the native convention
`difference u v = v - u`. The source gradient uses the negative
of the stored difference and the target the opposite coefficient.
The review also checked singleton recovery, full-region energy
balance, complex noncollinear directed forces, and separate
two-layer axial preparations with nonzero incoming velocity.
## Implementation of stages 5–7

### Stage 5 · Exact collinear long-wave regime

[LongWaveSector](C19Core/Extensions/CoarseGraining/LongWaveSector.lean)
selects real amplitudes `p` and `c` of Ψ and χ along one common fixed
director. Both amplitudes can vary independently throughout a finite
3D periodic lattice. The full V3.7 update preserves this class for any
two initial layers. The exterior area is zero on every bond by the
wedge identity, while both density forces and the direct χ spring
remain. Positive Ψ and χ below 19 give an occupied preparation. The
proof allows an evolving background and requires no static occupied
equilibrium or forced background.

Use macro coordinates `X = ε i`, a bounded native-time interval
`0 ≤ t ≤ T`, and a centered time step `0 < h ≤ min(1, ε²)`.
Periodic samples of a reference use compatible values across a wrap.
The replay holds the macro-domain, profile, and reporting block
footprints fixed as the number of samples increases. Its initial
layers sample `t = −h` and `t = 0`. The convergence theorem works for
any partition and compares its volume averages to the same averages
of reference samples. An internal clock and ruler would require
another construction on this background. Here `X` and `t` are
mathematical coordinates.

### Stage 6 · Both effective equations

[LongWaveEquations](C19Core/Extensions/CoarseGraining/LongWaveEquations.lean)
proves the spatially corrected pair:

```text
∂²p/∂t² = −(p² + c²)p
∂²c/∂t² = −[p² + 3(c² − 19²)⁵/19⁸]c + 12ε² ΔX c
```

Reversing directed bonds shows why both orientations contribute
to the χ spring. Pairing opposite offsets cancels the odd terms,
and applying C19Core's second-moment identity yields exactly
`12 ΔX c`. The spatial and temporal Taylor lemmas certify the
residual from independently bounded fourth derivatives. For the
spatial certificate, Lean derives the directional quadratic
form from the Fréchet Hessian of a single smooth profile.
The time certificate
uses the second time derivative of each field. The strict
fixed-native-time limit takes ε to zero and keeps the two local
equations. The spring is the first spatial correction. It also
affects Ψ through the live χ dependence of Ψ's local force.
Arbitrary complex noncollinear profiles can activate both area
rows and need a separate consistency and stability calculation.

### Stage 7 · Convergence on a fixed native-time interval

[LongWaveConvergence](C19Core/Extensions/CoarseGraining/LongWaveConvergence.lean)
proves a lattice-size-independent Lipschitz bound for the
exact collinear force. It identifies the position/velocity
recurrence with the native centered step and bootstraps the
native amplitude bound from a bounded reference with slack.
The reference smoothness, curvature consistency, and existence
on the comparison interval are explicit hypotheses.

The local-only approximation has error bounded by a constant
times `h² + ε² + ε⁴`. With the spring included it is bounded by
a constant times `h² + ε⁴` for both fields and both staggered
velocities. Block averaging preserves the position bound. For
`h ≤ ε²` the corrected block error is bounded by `Kε⁴` and the
error divided by the retained `ε²` scale is bounded by `Kε²`.
The constants depend on the chosen reference bounds and time
horizon. The estimate applies for sufficiently small ε with
those bounds fixed. Its stability constant is conservative.

The [3D replay](research/coarse_graining_replay.py) advances the
native directed-bond update on an occupied, spatially varying profile
and compares it to Fourier-in-space reference integrations. It
starts with `18.63 ≤ c ≤ 18.97` and uses one local approximation as
a held-out control. The table gives maximum site errors at
`T = 0.14` and the maximum relative drift of the native Hamiltonian
using centered velocity:

| Cubes per side | Corrected Ψ error | Corrected χ error | Local-only Ψ error | Local-only χ error | Energy drift |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8 | 3.55e−5 | 1.87e−3 | 7.18e−5 | 1.91e−2 | 4.21e−4 |
| 16 | 2.23e−6 | 1.25e−4 | 1.32e−5 | 5.21e−3 | 2.64e−5 |
| 32 | 1.39e−7 | 7.95e−6 | 3.02e−6 | 1.33e−3 | 1.65e−6 |

At 32³ the corrected two-by-two-by-two block errors were
`1.11e−7` and `3.29e−6`. Halving the timestep at 16³ cut the
energy drift to `6.60e−6` while the corrected χ error remained
`1.25e−4`. The replay is an independent diagnostic and the
analytic error bound is the convergence certificate.

### Red-team findings and fixes

- **Stage 5.** The exact update takes complex vector forces and a
  directed bond list. Prove the area vanishes before projecting any
  component and use bond reversal to account for incoming χ forces.
  Then check the full vector update for arbitrary previous and
  current amplitudes. No constancy condition on χ is carried over
  from stage 4.
- **Stage 6.** The one-way stencil has quadratic coefficient 6.
  Its factor of two in the χ acceleration comes from differentiating
  both orientations in the action. Separate spatial and time Taylor
  bounds keep the fourth-order hypothesis independent of the target
  force. The cached `LeanGravityDerivation` stencil theorem at
  `817f6bd669dd590843f4b234f65a0b813e62ada6` checks the one-way
  coefficient. It has no dependency role in this proof.
- **Stage 7.** A local stability estimate requires an amplitude
  bound on every step. The proof obtains it from the smooth
  reference and a small-error bootstrap. It compares staggered
  positions and velocities on the same two input layers and
  averages the same samples over the same blocks. The fourth-order
  rate requires joint spatial and temporal refinement. The broader
  full-vector and operational-scale comparisons remain open.

The Workspace public-source refresh encountered a GitHub DNS
failure. The review used the local proof index and the last
available public snapshot as discovery coverage.

## Noncollinear continuation

**Pass criteria.** Start with arbitrary native complex triplets at both
time layers. Derive both exact acceleration rows with the directed area
force, including its reciprocal sign in the χ row. Derive the first
spatial correction from the same stencil at fixed native time. Certify
bounded smooth reference errors and stability in a norm independent of
the lattice size. Check an occupied preparation with nonzero area force
in both rows. The design permits native wedge, density, spring and time
update operations and uses bits only as a derived diagnostic. It uses no
projection, imposed director, added force, or physical-scale calibration.

**Proof reuse.** C19Core base
`0bf8f898a7d44ce08b3eb03e52262fed489e6a40` supplies
`acceleration_eq_neg_gradient`, `reverse_edge_involutive`, and
`c19_second_moment_isotropic`. Use the existing scalar
`spring_consistency` and `spatialTaylor_of_profile` on each real
and imaginary component of the actual wedge and χ. The collinear
stability proof assumes zero area and its Lipschitz constant is
incompatible with the full force. Obtain a uniform constant from
the polynomial on one fixed-size C19 patch and use it in a normed
centered stability estimate. The public Klein–Gordon proofs listed
below compare a linear transverse branch and supply no nonlinear
area-force bound.

### Equations and scope

Let `W = χ ∧ Ψ` in C19Core's oriented plane basis, let `Jᵤ(z)`
denote `wedgeAdjoint u z`, and use the same macro coordinates
`X = ε i` and bounded native time as stages 5–7. Write
`ρΨ = ‖Ψ‖²` and `ρχ = ‖χ‖²` for the native squared Euclidean
densities. The maximum norm used in the error proof is a separate norm.

```text
Ψ_tt = −(ρΨ + ρχ)Ψ
       + (12ε²/19²) J_χ(ΔX W)
χ_tt = −[ρΨ + 3(ρχ − 19²)⁵/19⁸]χ
       − (12ε²/19²) J_Ψ(ΔX W) + 12ε² ΔX χ
```

[AreaLongWave](C19Core/Extensions/CoarseGraining/AreaLongWave.lean)
uses reciprocal directed bonds to assemble the exact native
acceleration before taking the long-wave expansion. The two
area forces have the adjoints of the two slots in the same wedge
variation. The second spatial moment gives the factor 12 for both
transported channels. The Laplacian is applied to the wedge of the
full fields and therefore includes their mixed spatial variation.
A spatially constant wedge gives zero area force despite nonzero
misalignment. `transverse_area_response` checks both rows when the
transverse fields and their area curvature are nonzero.
`periodic_area_active` exhibits such area transport in the exact
native stencil on a periodic 2³ array with zero direct χ spring
at the prepared layer.

[AreaProfiles](C19Core/Extensions/CoarseGraining/AreaProfiles.lean)
derives the spatial remainders from the smooth reference channels
`(χ ∧ Ψ, χ)` and the time remainder from the two reference fields.
The result assumes a bounded smooth reference on the comparison
interval, verified sampling alignment, and uniform fourth-derivative
bounds. [AreaStability](C19Core/Extensions/CoarseGraining/AreaStability.lean)
proves a uniform force bound on amplitude balls from the polynomial on a
single 19-site patch. [AreaConvergence](C19Core/Extensions/CoarseGraining/AreaConvergence.lean)
compares the actual two-field V3.7 update with the reference using both
matched time layers. With `h ≤ ε²`, the site and block position error
is bounded by a constant times `ε⁴`. The same site estimate controls
staggered velocities. The constants are uniform over grid size for
fixed reference bounds and a fixed native time horizon.

The strict finite-native-time force limit retains the local terms.
The two area terms and the χ spring are the first spatial correction.
An internally calibrated physical-scale limit would need a wave clock
and ruler on the same family, with control of reference preparation
and scale across refinement.

**Red-team review.** The collinear bound could not control a growing
area difference. The repair evaluates the full force on a patch
containing the center and its neighbors, proves smoothness including
the complex conjugate, and transfers its compact-ball Lipschitz bound
to the whole grid. The bond-reversal and component-row proofs expose
the orientation factor and reciprocal sign. The bootstrap assumes
an amplitude bound for the reference with slack and compares both
initial layers of that same reference. The independent derivative
check tests the signs and weights against the action before the
trajectory comparison.

GitHub DNS blocked the public-source refresh. Discovery used the
local index and the available public snapshot.

### Independent replay

The [complex 3D replay](research/area_long_wave_replay.py) launches a
smooth occupied preparation with varied relative orientation and complex
components. Before integration, a directional derivative of the full
action potential agrees with the implemented force to `9.14e−9`.
Both rows have nonzero area forces on the same launch. The
continuum reference uses a Fourier spatial discretization and an
independent time integrator. A second reference omits the area terms.

| Cubes per side | Corrected Ψ site error | Corrected χ site error | Ψ site error with area omitted | χ site error with area omitted |
| --- | ---: | ---: | ---: | ---: |
| 8 | 2.30e−4 | 7.96e−4 | 2.17e−3 | 7.95e−4 |
| 16 | 1.52e−5 | 5.23e−5 | 5.85e−4 | 5.29e−5 |
| 32 | 9.61e−7 | 3.31e−6 | 1.49e−4 | 3.62e−6 |

At 32³, the corrected block errors were `4.27e−7` in Ψ and
`1.32e−6` in χ. The maximum launch area forces were `5.96e−2`
and `1.17e−3`, respectively. χ is less sensitive to the area term
on this preparation. The scope of the numerical comparison is one
finite-time family.

### Bitmap readout

The earlier alignment experiments read a sign of the real inner
product of Ψ and χ. That sign, or the fraction of sites with each sign,
can preserve orientation labels as diagnostic block data.
`same_bits_same_means_different_area` constructs equal site-by-site
alignment bits and equal component sums with different oriented area
sums. The exact `mean_wedge` identity supplies the missing correlation
between the fluctuations. Keeping the oriented wedge mean and its
spatial variation is pertinent to area transport. A self-contained
evolution rule based on the bitmap would need additional information
about these correlations and boundary variation.

## Operational scale test

The pass criterion is a common wave-built clock and ruler on a live
area-active exact V3.7 history, with the same dimensionless ruler
calibration as the number of cubes per resolved wavelength grows.
Both force rows must retain a finite measured limit. A bounded
spatial contribution and a diverging local contribution record a
failed calibration for the original fields. The test permits only
native initial layers, centered evolution, and comparisons of the
resulting phase samples. A simulator cell size, manually fixed χ,
and a background from a different orbit cannot certify the scale.

Reuse C19Core base `0bf8f898a7d44ce08b3eb03e52262fed489e6a40`
with the working-tree `native_vector_step`, the C19 weights,
and the existing `Stage1Native.V2.clock_recurrence` and
`clock_norm` phase identities. The previous area consistency
proof bounds errors in native units. The collinear equal-phase
clock in Compatibility has zero wedge transport. The
LeanLorentzInvariance `PairedPhases` and moving-fringe
constructions at local revision
`94c3efda9308da76dadab1518737b65802139dff` are precedents for
measured phase readouts on their respective branches.
Use two orthogonal Ψ
polarizations and a responsive χ phase on a periodic V3.7
array. Derive all three phase rates from the action before
forming their measured ratios.

### Exact instruments and the resolution test

[OperationalOrbit](C19Core/Extensions/CoarseGraining/OperationalOrbit.lean)
constructs a single exact two-field orbit. Ψ has a uniform oscillation
in one direction and a periodic spatial phase wave in a perpendicular
direction. χ occupies the third direction and can rotate at a rate
selected by the occupied-amplitude balance. The traveling Ψ polarization
and χ exchange reciprocal area-force contributions even with spatially
uniform χ. All three phases obey the synchronous centered update.
The uniform Ψ temporal phase is the primary clock. The traveling
phase supplies a spatial cycle and a second temporal reading on the
same orbit.

Let `N` be the number of cubes in the spatial phase cycle,
`θ = 2π/N`, `D = 24(1 − cos θ)`, and `p,q,s` be the occupations
of the two Ψ polarizations and χ. Lean obtains these squared rates:

```text
uniform Ψ    K₀ = p + q + s
traveling Ψ  K₁ = K₀ + s D/19²
χ            Kχ = p + q + calibrationWell(s) + q D/19²
```

[OperationalScale](C19Core/Extensions/CoarseGraining/OperationalScale.lean)
reads `1 − Re(z_next conj(z_old))/|z_old|²` from two field samples.
For a native harmonic phase the reading is `h² K/2`. Ratios
cancel the time step exactly. The neighboring spatial samples read
`1 − cos θ`, so the spatial pitch is also a field measurement.
This is a spectral ruler calibration with a specified positive
detuning δ relative to the uniform Ψ clock. It gives the bound
`δ N² ≤ 48π²/19²`, uniformly over occupations. At fixed positive
δ the number of cubes per calibrated phase cycle is bounded.

The red-team repair replaces the uniform Ψ clock with a slow χ phase
at `Kχ = θ²`. The amplitudes solve the original χ force balance.
In that clock, `(K₁ − K₀)/Kχ` approaches `12s/19²`
with an explicit quadratic error. The local Ψ rate `K₀/Kχ`
diverges at fixed positive χ occupation. The general rate trade-off
also bounds the area correction by `12θ²/19²` times the local
Ψ rate in any common positive phase-clock units. Subtracting the
rapid local Ψ phase gives a finite measured spectral excess.
A closed continuum evolution of such residual fields would be
a different limit from the previous full-field pair.

### Independent replay and scope

The [operational replay](research/operational_scale_replay.py) uses
ordinary complex samples and the independent full V3.7 force. It
reads both time phases and the neighbor pitch from advanced layers.
For the slow-clock repair, the final three columns compare the
two rates in χ-clock units. Every native history agrees with
its analytic orbit to less than `4e−14` on the tested interval.

| Cubes per cycle | Detuning in Ψ units | Area excess in slow χ units | Local Ψ rate in slow χ units |
| --- | ---: | ---: | ---: |
| 8 | 0.01947 | 10.2277 | 526 |
| 16 | 0.005060 | 10.6324 | 2102 |
| 32 | 0.001277 | 10.7355 | 8405 |
| 48 | 0.000569 | 10.7547 | 18911 |

A second replay gives χ a traveling spatial phase, activating the
direct spring as well as the reciprocal area force. The uniform Ψ
carrier rate in slow-clock units grows from `488` to `8118` from 8³ to 32³, while
the measured area excess rises from `7.62` toward `9.97`.
That is an independent check of the mechanism on another family.
The Lean resolution theorem concerns the exact uniform-χ family.

The test closes a failure for this operational calibration and a
useful relative-frequency limit. The earlier native-coordinate
convergence still describes both fields through their first spatial
correction. A fixed physical continuum for both full fields would
need a common preparation with finite measured local rates and
nonzero finite area transport, or a separately derived limiting
equation for resolved slow variables.

## Carrier-removed evolution on the slow χ clock

**Pass criteria.** Read the relative Ψ phase from the exact traveling
polarization and the uniform carrier on the same occupied history.
Hold the elapsed χ clock reading and the ruler phase coordinate fixed.
A coupled leading limit needs finite nonzero Ψ evolution attributable
to the area interaction and a matched χ response. Compare the measured
phase itself with the previously proved squared-rate excess. Those
observables have different normalizations. If the area contribution
disappears from the relative Ψ phase on the χ clock, test the longer
time suggested by the native dispersion and account for χ on that time.
Treat one cube per electron as the stipulated counting convention for
length. Conversion by a fixed factor leaves the scale exponents intact
and supplies no independent SI length.

**Proof reuse.** At C19Core base
`0bf8f898a7d44ce08b3eb03e52262fed489e6a40` reuse the working
`matched_periodic_orbit_exists`, `observed_slow_clock_rates`,
`harmonicPhaseStep_laws`, and `slow_clock_area_error`. The
local LeanSchrodingerDerivation checkout
`b762a60ce032cb302d7a5471564e4baf21ba030a` gives
`exact_envelope_frequency_has_schrodinger_expansion` for a free
massive branch. Its rest-removal method motivates comparing phase
steps. Its free scalar hypotheses do not apply to the reciprocal
occupied V3.7 orbit.

### Carrier removal and the measured outcome

[CarrierRotation](C19Core/Extensions/CoarseGraining/CarrierRotation.lean)
uses the unit-phase symmetry of the exact native force. If `z` is
the measured uniform Ψ carrier step, write `Ψₙ = zⁿ Aₙ`.
Let `F` be the unchanged V3.7 force written on `(A, χ)`.
The exact two-layer equations in that frame take the form

```text
z (A_next − A_now) − conj(z) (A_now − A_old)
    = h² [FΨ(A_now, χ_now) + K₀ A_now]
χ_next − 2χ_now + χ_old = h² Fχ(A_now, χ_now)
```

The first row contains a first time difference multiplied by the
imaginary part of the carrier. Subtracting the carrier frequency
leaves that term in place. The χ row still includes the reciprocal
area force. The equations are exact for arbitrary complex input
layers with the stated carrier transformation.

[SlowEnvelope](C19Core/Extensions/CoarseGraining/SlowEnvelope.lean)
then tests the exact occupied ruler family rather than assuming
that an envelope has a regular limit. The Ψ observable is the
traveling phase multiplied by the conjugate of its reference
polarization, read from the same evolved layer. If the phase pitch
is θ and χ has squared rate θ², its measured chord per step is
`h θ`. At a fixed elapsed χ clock reading `T`, the accumulated
relative Ψ phase change is bounded by a constant times `Tθ`.
The bound is uniform even if χ occupation is lowered within the
chosen family and the native time step stays in the declared band.
The χ phase itself tends to the unit oscillator on this clock.
Thus the coherent family gives a frozen leading Ψ envelope and
an evolving χ phase. It fails the criterion for a jointly evolving
pair with leading area transport in both rows.

The finite excess of squared rates found previously is consistent
with this result. The relative phase is the difference of the
frequencies, which involves dividing that excess by their sum.
Lean checks the centered counterpart directly from the exact
unit-circle phase steps. The area-driven Ψ phase accumulates on
the longer `θ² t` scale. On that scale the same χ reference
advances at rate `1/θ`. Thus extending the wait repairs the Ψ
readout while losing a finite χ phase rate in those same units.

### Independent replay and fixed length convention

The [slow-envelope replay](research/slow_envelope_replay.py)
uses an axis-periodic three-dimensional configuration with
transverse translation invariance and evolves all native C19
offsets. The first trial stops at one radian of χ phase.
The longer trial holds `θ² t ≈ 1`. The traveling χ
control has both direct χ spring and area forces active.

| Cubes per cycle | Ψ relative phase at one χ radian | Ψ relative phase at longer time | χ phase at longer time |
| --- | ---: | ---: | ---: |
| 8 | 0.22276 | 0.28601 | 1.2763 |
| 16 | 0.11699 | 0.29786 | 2.5464 |
| 32 | 0.05913 | 0.30108 | 5.0928 |
| 48 | 0.03950 | 0.30168 | 7.6392 |

In the traveling χ control, the first Ψ readout falls from
`0.17240` to `0.03696` while the longer-time readout goes
from `0.22135` to `0.28227`. The largest trajectory
disagreement with the exact modal solution was below `5e−11`.
This control is numerical. The Lean phase bounds apply to the
previously proved uniform-χ family.

In the stipulated length convention one cycle on side (N) spans
(N) electron-site lengths. This specifies the microscopic unit
and preserves the measured phase pitch (2π/N). It supplies no
extra time calibration or SI size. The result rules out the
tested common scaling for this pair of observables. Closure of
a more general modulation with different slow variables remains
an open question.

## Two-wave χ reference

Require both readouts on exact V3.7 histories at a fixed ruler phase and
fixed elapsed time in wave-defined units. Use two populated orthogonal χ
polarizations with the same spring dispersion. Test whether their relative
phase still responds to Ψ. Check the reverse direction by redistributing χ
between the two waves at fixed total density and comparing matched Ψ runs.
A symmetric preparation may cancel both χ area loads in the phase comparison.
The alternative uses counterpropagating χ waves and aligns the Ψ wavevector
with one of them. The two area products then have different spatial variation.
The reference must evolve with the full native force. An area-off run may
diagnose the mechanism but cannot supply a passing history.

At C19Core `c5d82485f2fa01bc00cbea40fa033fe6f7405cb3` with the audited
local slow-envelope changes, reuse `native_vector_step`, `clock_recurrence`,
`harmonicPhaseStep_laws`, `axisWave_neighbor` and
`relative_step_im_formula`. The old `calibration_vector_force` assumes one
uniform χ component and cannot evolve the new preparation. The LeanLorentz
packet results use linear sector histories and do not cover reciprocal live
χ. The dark-energy flat-zoom witness uses a single carrier and does not
compare two χ polarizations. Public refresh failed DNS. Discovery reviewed
the last fetched snapshot and the local sources.

### Exact histories and limit

The two χ waves use orthogonal polarizations with the same absolute pitch.
The χ reference travels opposite to the Ψ wave and the χ probe moves with
it. The reference's exterior-area product is spatially uniform. The probe's
product has twice the pitch and the native C19 stencil acts on it. Both χ
components have the same nonzero direct spring shift. The field evolution
is computed before the phase products are read, with no additional source
or term in either governing equation.

Write `p` for the Ψ density, `b` for the χ probe density, `s` for the
total χ density, `L` for the one-pitch stencil rate, and `D` for the
two-pitch rate. The three exact squared rates are

```text
KΨ = p + s + b D / 361
Kref = p + well(s) + L
Kprobe = Kref + p D / 361
```

`periodic_twoChi_exact` proves all three histories solve the full centered
V3.7 update on a periodic cubic lattice. In the χ beat, the common well and
spring shifts cancel as a baseline. The nonzero split is due to the area
interaction. For the reverse response compare Ψ at a common ruler point
on two exact histories with the same `p` and `s` and different probe
occupations `b` and `b'`. Both histories have the same live χ reference
rate and share the same Ψ baseline. The paired readout removes that baseline.

The normalized one-step reference chord is `h √Kref`. Using the same
history, the doubled-pitch relative χ phase at neighboring sites supplies
the ruler chord. Its square times 12 is `D`. The slow measured tick is
`D h √Kref`, so fixed elapsed slow time includes more χ rotations as the
resolution increases. `sample_fixed_measured_time` proves that rounding to
native steps can realize each nonnegative limiting elapsed time.

The limiting normalized phase factors are `exp(i τ ωχ)` and
`exp(i τ ωΨ)`, with

```text
K = p + well(s)
ωχ = (p/361) / [2 K sqrt(1 - h² K/4)]
ωΨ = ((b' - b)/361) / [2 sqrt(p+s) sqrt(1-h²(p+s)/4) sqrt(K)]
```

`periodic_twoChi_slow_phases` proves convergence of the accumulated phases.
The Ψ coefficient is strictly positive when the probe occupation increases.
For `s=256` and `h=1/64`, Lean proves the χ coefficient strictly decreases
when `p` changes from 4 to 6, including the change in the reference clock.
This is a reciprocal phase response. The densities are conserved within
these phase histories, so it gives no claim about energy exchange or closure
for arbitrary slow spatial modulation.

### Replay and scope

The initially tried co-propagating χ preparation with uniform Ψ gave the
same area shift to both χ waves. Its χ beat was `5.3e-16` radians in the
centered replay with both area forces active. Counterpropagating the reference
removed this common shift and passed both phase-response tests.

| Cubes per basic cycle | Ψ shift per slow unit | χ beat per slow unit | χ shift per slow unit |
| ---: | ---: | ---: | ---: |
| 24 | 0.0034556 | 0.0021540 | −0.0003380 |
| 48 | 0.0039658 | 0.0028367 | −0.0007349 |
| 96 | 0.0041335 | 0.0030823 | −0.0008939 |
| Limit | 0.0041943 | 0.0031740 | −0.0009551 |

[Replay script](research/two_chi_wave_replay.py). The largest difference
from the exact forward orbit was below `5e-13`. Ψ uses probe densities 64
and 128 at fixed total χ density 256. The χ comparison uses Ψ densities
4 and 6 at fixed total χ density 256 with the same χ split. These are
initial data for exact V3.7, with independent temporal phases dictated by
the native force.

The fixed spatial chart is the phase-defined ruler. One cube per electron
counts how many electron sites span a ruler wavelength. If the electron
site length is held fixed, the same sequence is a long-wavelength limit
in those units. An independently calibrated fixed physical length and
nonlinear stability remain open.

Framework lock SHA-256 `aa0c54a4adb7a4cc34732a7f4ed6f0c84dc24c1792cdfc629b66cb1da963bc76`.
Framework specification SHA-256 `57b5efb0c7a2121d3c7c0f8bdf1db5f8d5d82b0e47b166c90dded42c4a61cb33`.

## Phase closure with nonuniform carriers

The target is a first-order evolution in the two measured slow phases
alone. Derive the exact scalar rows on the polarized sector before
testing that reduction. In the closure test keep the initial densities,
Ψ phase, relative χ phase and phase ruler fixed. Vary the shared
spatial phase of the two χ waves without changing either governing
equation. Compare native Ψ evolution at the same elapsed slow time.
A different limiting phase rules out that first-order reduction.
An independent phase-only ripple replay tests whether local evolution
is sensitive to that same omitted variable.

At C19Core base `c5d82485f2fa01bc00cbea40fa033fe6f7405cb3` plus the
audited working-tree two-wave modules, reuse `native_vector_step`,
`periodic_twoChi_exact`, `periodic_axis_stencil`,
`measured_relative_rate_limit`, and `relative_phase_at_measured_time`.
The existing coherent proof fixes the shared spatial χ phase. It cannot
establish closure against variations of that phase. LeanLorentz's
`opposite_native_centered_phase` uses a decoupled linear branch. The
LeanDarkEnergy flat-zoom force specializes to a single carrier. Neither
provides the shared-phase perturbation of the reciprocal three-mode sector.
Public refresh failed DNS. The last fetched snapshot and local sources
were reviewed. The pass criteria concern this readout and ruler chart.
They do not imply general nonlinear stability or an SI calibration.

### Exact sector and closure test

For arbitrary spatial profiles let `a` carry Ψ, and `b` and `c` carry the
orthogonal χ probe and reference. The C19 operator Δ includes all native
directed weights. The exact restriction of the V3.7 force is

```text
F_a = -(p+s) a + [conj(b) Δ(ba) + conj(c) Δ(ca)]/361
F_b = -(p+well(s)) b + Δb + conj(a) Δ(ba)/361
F_c = -(p+well(s)) c + Δc + conj(a) Δ(ca)/361
p = |a|²
s = |b|²+|c|²
```

The phase pair consists of Ψ and the phase of `b conj(c)`. Multiplying
both χ components by the same unit phase at each site leaves that pair
and all launch densities unchanged. The change in the Ψ force depends
on `conj(v_i) v_j - 1` across each native bond, where `v` is the common
phase multiplier. A spatially constant multiplier drops out. A ripple
in the common phase contributes at first order through its difference
across neighboring sites. Lean checks this differentiation at zero
ripple amplitude. The additional datum is a common χ phase difference
across cubes already present in the two native waves.

The exact fixed-scale test multiplies the χ probe and reference by one
periodic winding, keeping Ψ and their beat spatially identical at launch.
The products `ba` and `ca` change from pitches `(2θ, 0)` to
`(3θ, θ)`. Both histories obey the native centered update. The ruler is
the unchanged launch χ beat. The matched runs use the original live
reference chord times the squared ruler chord as their time unit.
The observed Ψ phase comparison converges to
`exp(i τ ωtwist)`, where

```text
K = p + well(b+c)
A = p + b + c
ωtwist = [(5b+c)/(4·361)] / [2 sqrt(A) sqrt(1-h²A/4) sqrt(K)]
```

The positive rate means that identical initial phase readings and
populations do not determine the future readout. The
`phase_only_closure_counterexample` theorem puts both exact histories,
their identical launch observations and a finite measured time at
which the normalized Ψ phases are opposite into one statement. The
conclusion concerns autonomous first-order evolution
from these two initial readings. A history-based description or a
different reduced state remains possible.

### Replay

The replay prepares small sinusoidal shifts of Ψ, the χ beat and the
common χ phase, with identical launch magnitudes in both time layers.
It advances exact V3.7 at both signs of the ripple and halves the
amplitude to check the first-order comparison. It records the companion
phase and the magnitude changes at fixed reference time. The test
detects both cross-responses and amplitude changes. The sampled
amplitude responses vary with resolution, so they do not establish
which densities survive at leading order.

For the spatial test, a second launch is supported within phase distance
π/3 and the receiver is a quarter of a basic cycle away. It detects
both cross-responses outside the launch region. The receiver values
still change substantially from 96 through 192 cubes per basic cycle
and the separate amplitude-halving runs agree. This is finite-grid
transport evidence. A converged propagation law for localized ripples
remains open.

The separate coherent winding replay gives normalized Ψ rates
`0.0067322`, `0.0078798` and `0.0082534` at 24, 48 and 96 cubes per
basic cycle. The Lean limit formula gives `0.0083887` for the same
preparation. [Replay script](research/phase_modulation_replay.py).

The proposed reduced state now needs at least the shared χ phase
differences or an equivalent native readout. Closure of a larger
continuum system with general amplitude modulation remains open.

## Three phase readings and amplitude response

Test the stronger readout containing all three component phases at launch.
Keep the two χ modes on the same occupied ruler and reference history in
phase, and hold total χ density and Ψ population fixed. Change only the
χ population split. Check whether the lost information changes a measured
phase at fixed elapsed ruler time after refinement. Derive the full
first variation on the polarized sector and compare it to centered
nonlinear ripple replays at the same receiver and measured elapsed time.
A valid continuum forecast must separately show refinement of that
receiver measurement. Accuracy of the linearization at each finite grid
does not imply continuum convergence.

At C19Core `c5d82485f2fa01bc00cbea40fa033fe6f7405cb3` with the audited
working-tree phase modules, reuse `polarized_vector_force`,
`native_vector_step`, `periodic_twoChi_exact`,
`periodic_twoChi_slow_phases`, and `sample_fixed_measured_time`.
`common_chi_phase_ripple_tangent` differentiates one row in a special
direction. It cannot close amplitude and phase variations jointly. The
LeanDirac `periodic_full_native_tangent_generator_intertwines` result
is for the uniform free transverse sector. Its background and force
do not cover the occupied nonlinear three-mode orbit. GitHub DNS
prevented public refresh. The local discovery and its last cached
public snapshot were consulted.

### Exact tangent and amplitude counterexample

The three polarized complex fields have six real components. At each
site set `p=|a|²`, `s=|b|²+|c|²` and let δ denote a first variation.
The derivative of each population is twice the real part of the field
conjugate times its variation. The two area products vary as
`δ(ba)=δb a+b δa` and `δ(ca)=δc a+c δa`. The derivative of the χ
well multiplier is `15 (s−361)^4/19^8`. In each transported product,
both the exterior-area channel and the conjugate receiver are
differentiated. The direct χ spring also acts on its variation.
`polarized_native_step_derivative` proves the first variation of all
three outputs of the actual centered V3.7 step. This includes the
old-layer and current-layer terms and applies to arbitrary differentiable
perturbations of both polarized layers.

`three_phase_population_counterexample` certifies two exact periodic
histories with `p=4`, total χ population 256 and the two splits
`(64,192)` and `(128,128)`. All three launch phases are identical.
Both χ phase histories agree at every native sample, so the shared
reference clock and χ beat phase ruler agree. The two χ population
splits stay distinct. The Ψ phase shifts on a fixed measured interval
as the grid is refined. The theorem picks an elapsed time at which the
normalized Ψ phases are opposite in the limit. Thus at least one
independent χ occupation, for example the probe fraction of the total,
is required in addition to the three phase readings. The theorem does
not establish that tracking just that occupation closes the system.

### Localized linear forecast and resolution check

[Replay](research/amplitude_tangent_replay.py) compares the derivative
recurrence to two-sided full nonlinear phase-ripple launches, with fixed
ruler position and the original measured elapsed time. The direct
time-domain recurrence and its independent co-rotating Fourier
evaluation gave receiver differences below `4e-10` through 192 cubes
per basic cycle. The nonlinear comparison agreed to within `3e-7` in
the normalized tangent readout through that range. The receiver
signals themselves varied with resolution. At 288 cubes the nonlinear
comparison left this accuracy range even though both tangent
evaluations still agreed to within `4e-8`.

The numerical Fourier matrices of the native tangent have growing
multipliers. The largest is about `1.01099` per native step over the
fine grids. The number of native updates per fixed slow unit grows
approximately as the square of the cubes per cycle. At 384 cubes,
the strongest computed exponential growth is about `41.18` in log
gain per slow unit. The first nonzero spatial mode also grows faster
in these units, from `0.088` at 48 cubes to `0.727` at 384. Lean
proves a negative direction in the onsite density curvature at the
same occupied density. That curvature result is separate from the
numerical spectral screen.

A diagnostic uses one ruler chord in the time normalization where the
longer clock uses its square. This keeps the first mode's log gain per
shorter unit near 0.082 on the finer grids and restores the
finite-grid linearization comparison. It changes the elapsed native
time covered by the test. The localized slow-time propagation law
and the continuum stability or convergence of a larger reduced
system remain open.

**Red-team findings.** The earlier native-time convergence estimate
cannot itself hold the operational ruler fixed. The obstruction here
comes from the exact spatial dispersion and the shared local Ψ
frequency. It is uniform in the chosen positive clock rate. The slow
χ test follows the native force balance and separately reports the
finite excess over the carrier and the diverging carrier. A spatially
traveling χ replay verifies that the observed trade-off survives an
active direct spring on that preparation. The public refresh
encountered a GitHub DNS failure, so discovery used local work and the
last cached public snapshot.

Local verification uses C19Workspace's shared dependency pins
and the V3.7 working-tree base given above. The workspace release
catalog points to a different core revision. Its release check
requires that pinned, clean checkout, so the local audit selects
the working-tree base for C19Core only and still checks the shared
dependency revisions.

The source is C19Core revision
`0bf8f898a7d44ce08b3eb03e52262fed489e6a40`, the directed C19 area
and direct χ spring action with the flat sixth-power density well,
complex triplets, and the synchronous centered update. Use the
Paper 45 v40.5 framework lock with SHA-256
`aa0c54a4adb7a4cc34732a7f4ed6f0c84dc24c1792cdfc629b66cb1da963bc76`.
The equation specification has SHA-256
`57b5efb0c7a2121d3c7c0f8bdf1db5f8d5d82b0e47b166c90dded42c4a61cb33`.

## Derivation stages

### 1. Define how the lattice is grouped

Start with a finite periodic cubic lattice tiled by nonempty blocks.
Define block averages of both complex triplets and of each input
time layer, together with volume weights, block boundaries, and
the induced crossings of every directed C19 bond. Retain face and
edge weights and handle periodic wraparound. Prove that coarsening
blocks again gives the corresponding volume-weighted averages,
and that one-site blocks recover native fields and bonds.

### 2. Derive the exact block form of GOV-01 and GOV-02

Apply the block map to both rows of the centered recurrence.
Express every term using block fields, crossings, and explicit
information about variation inside blocks. Derive the boundary
cancellation for the direct χ spring. For the exterior-area
force, keep both endpoints' different field factors and identify
the internal terms that survive summation. Keep the mean of
`χ × Ψ` distinct from the cross product of the means, and
derive the residuals from local density multiplied by a field.

Pass when the explicit formulas reproduce both aggregated native
updates for arbitrary compatible input layers. Check the one-site
case, constant fields, and an inhomogeneous case with edge bonds.
This stage gives exact identities even where no closed effective
equations exist.

### 3. Derive energy transfer across block boundaries

Define each block's kinetic, on-site, and bond energy with an
explicit convention for sharing bonds between endpoints. Derive
the corresponding normal flux across the block cut from the
action. Prove internal cancellation in the finite-region
continuous-time balance and a centered-step balance with an
explicit work defect wherever the native step requires one.
Check that adjacent blocks agree on the shared transfer and that
summing over a periodic lattice recovers the total balance.
Bound or measure the discrete work defect separately from genuine
transport.

### 4. Find which block data are needed to predict the next step

Construct exact native advances from input histories with the
same two block-average layers and different internal arrangements.
One first witness uses a constant nonzero χ director and Ψ along
it, comparing uniform amplitude `m` with half-block amplitudes
`m+d` and `m−d`. Take both input layers equal in each history.
The wedge vanishes while the density and restoring terms test
whether the shared averages determine both outputs.

Then test which derived data account for the discrepancy, such
as density fluctuations, field correlations or boundary traces.
If same-time statistics leave a history-dependent residual,
derive or bound that residual on an explicit class of histories.
A full microscopic state written as a list is an exact lift.
A useful closure must be expressed in substantially fewer
observables and predict held-out block histories within a stated
error.

### 5. Select and define a zoom regime

Use smoothly varying occupied data near an exact homogeneous
V3.7 preparation as the first controlled class. State amplitude
and derivative bounds, the time interval, initial-layer
preparation, and the relation between lattice spacing, block
width, resolved wavelength and time step. Identify the scales
held fixed when changing the block resolution. Distinguish
averaging a fixed lattice at longer wavelengths from refining
spatial and temporal sampling of a fixed reference problem.

First state the limit in native coordinates. For an
internal-observer claim, specify the reference wave clock and
ruler, verify that they operate on the same preparation and show
that the refinement holds their measurement scales fixed. Treat
that readout as a separate comparison if at first it has only
been checked in the vacuum or in a different occupied state.

### 6. Derive the effective forces and estimate the residual

Expand the exact block equations on the selected family. Reuse
the C19 first and second moments to fix leading spatial
coefficients. Retain both local potentials, both reciprocal
exterior-area rows, and the direct χ spring according to their
derived scale orders. Bound the errors from aggregation, the
C19 stencil, the centered time difference, and any chosen
closure. Where a term is discarded, its estimate must be small
on the claimed space and time scales.

Use the invariant collinear class for the first convergence
target. Check that the area terms vanish from the exact update
and that reciprocal density coupling and the χ spring survive.
Use the full-vector long-wave pair as a subsequent consistency
target before comparing limits that require a nonzero area
force. A pointwise force expansion only completes consistency.

### 7. Prove that the limiting pair predicts the evolution

State the coupled effective initial-value problem and the
correspondence between its initial data and two native time
layers. Prove a stability estimate in a norm that controls both
block fields on the claimed time interval. Combine it with the
residual and initial-data bounds to show convergence of
reconstructed native block trajectories to the effective pair.
If reference existence or smoothness is a hypothesis, expose it
in the theorem. Show explicitly if a scale choice freezes one
field, removes feedback, or only gives a leading correction at
finite native times. Credit a coupled propagation result only
in a regime where its retained terms affect the claimed evolution.

Independently replay the native update on a resolution sequence
with the same initial profiles and compare against the derived
pair. Track both field errors and the energy balance. A sequence
at longer wavelengths and a sequence at fixed physical scales
carry distinct claims. If the physical clock and ruler remain
conditional, report the native-coordinate theorem with that scope.

### 8. Build the governing-equation hierarchy

Compare each derived pair with Paper 45's equation catalogue.
First recover the documented free tangent and its known limits
where their hypotheses apply. For the v39.0.2 comparison, map
both fields, time, couplings, and operators term by term. In
particular test whether a real or scalar χ representation is
dynamically closed in the stated regime, and compare the
restoring well, matter interaction and direct χ spring under
the same scaling. Derive coefficients from the locked action
and the stated reduction.

Record every link as an exact restriction, a proved asymptotic
limit with its error, a conditional comparison, or a failed
match. Partial agreement gives only the proven terms. Use the
same structure for other historical families as they become
relevant. A named downstream law, such as Fourier transport,
requires its own derived relation between flux and the measured
large-scale variables.

### 9. Verify the shared import and downstream handoff

Red-team both governing rows, directed-bond normalization,
assumptions about smoothness and occupancy, scaling, time
defect, and claims about historical equations. Verify the
optional import in C19Core and compile an actual use of a shared
result in a downstream consumer on the shared workspace.
Run the repository audit and workspace impact checks. Record
the exact pins, theorem names, norm, scale range, and limit
assumptions before updating the Paper 45 hierarchy or
any downstream consumer's dependency.

## Milestones

- **Exact block dynamics** through stage 4. Both governing
  rows, energy transfer, and an explicit closure test.
- **First governed zoom regime** through stage 7. One
  controlled pair with a convergence or approximation bound
  that states which coupling actually survives.
- **Shared hierarchy** through stage 9. Checked comparisons
  and an import usable by another C19 project.

## Reuse to verify before proofs

- C19Core at the pinned revision supplies
  `LeanDirac.substrate_action_variation`, `LeanGauge.acceleration`,
  `LeanGauge.advance`, `LeanEinstein.Stage1.equations_of_motion`,
  `LeanDirac.c19_second_moment_isotropic`, and
  `LeanDirac.c19_symbol_exact_quadratic_plus_remainder`. The
  stencil result is a Fourier symbol estimate. It still needs a
  sampled full-vector or controlled envelope application here.
- The local Noether checkout at `63492cd99001653f5e5ce0eb6997ba87d3a6def7`
  supplies `LeanNoether.centeredDefect_eq_energy_difference` and
  `LeanNoether.regionFlux_eq_outgoing_minus_incoming` as references.
  Its boundary flux statement concerns the phase current, so
  derive the block energy flux using the action. Verify the
  generic work identity in C19Core's dependency direction
  before reusing it here.
- LeanKleinGordonDerivation at `9b1b2a559751765e9b89bbc8450436ecde3aa734`
  supplies `KleinGordonFormal.tail_stability`,
  `KleinGordonFormal.reconstruction_converges`, and
  `KleinGordonFormal.smooth_standard_KG_layer_family_converges`
  for specified scalar reference families. Its centered Taylor
  proof is adapted from `KleinGordon013SmoothConsistency` at that
  revision. The KG evolution assumes a linear scalar force.
  The occupied two-field stability proof here uses a separate
  nonlinear bound and introduces no dependency on that repo.
- The public LeanLorentzInvariance snapshot at
  `cac88cf1bc98873871b50d9416b58c112087788f` separates
  fixed-wavelength time refinement from spatial refinement in
  `LeanLorentz.rotation_pair_fixed_wavelength`. Long-wave error
  here must tend to zero after division by the spatial correction
  scale, which is why the proof requires a joint refinement.
- Paper 45's current limit hierarchy supplies the existing
  selected free branch comparison. The historic v39.0.2
  pair remains a comparison target pending stage 8.

Before writing Lean proof code, record the exact provider
revisions and check the proposed applications with `#check` and
a compiled consumer in C19Workspace.
