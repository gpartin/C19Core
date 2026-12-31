# Sixth-order radial-well selection

This research extension documents a mathematical justification of the existing sixth-power potential of the unchanged V3.7 action. It does not propose a replacement action. The formal source is [C19Core.RestoringEnergySelection](../C19Core/RestoringEnergySelection.lean); use this explicit import. Names below are in the `C19Core` namespace. The repository verifier builds the module and audits every compiled declaration against the standard foundation axioms.

## What Lean now proves

1. `SixthOrderSobolev.finite_cube_sobolev`: for any scalar u on Fin(N+1)^3 with u=0 on each coordinate 0 plane, sum |u|^6 <= 16^3 D_x D_y D_z, where D_j=sum squared cyclic differences in that direction. Proof explicitly constructs the cyclic shifts, telescopes each line, applies double Cauchy–Schwarz/Loomis–Whitney and bounds quartic variation. No assumed Sobolev or shell inequality.
2. `SixthOrderNative.native_spring_sobolev`: sixth moment <= 512 E_s^3, with E_s the **actual** directed C19 chi spring energy of aligned scalar chi=19-u, psi=0. The six weight-2 faces bound twice total coordinate D; all additional edge terms nonnegative.
3. `SixthOrderNative.native_radial6_spring_bound`: under same zero-plane conditions and 0<=u<=1, the **actual** summed sixth-power local radial energy <= (8192/361) E_s^3. Finite-volume, near-vacuum, aligned scalar result.
4. `SixthOrderNative.full_tent_obstruction`: for each integer m>0, construct R=m^8 periodic coordinate radius and amplitude a=m^-5, product tent with zero exterior. Both actual aligned and transverse directed spring sums <=24/m^2. Transverse p2 radial energy >=(2/125)m^4; aligned p4 radial >=(37^4/(4*19^4))(8/125)m^4. Hence arbitrarily small tangent spring energy and arbitrarily large lower-power restoration energy. Uses actual C19 reciprocal product geometry, actual spring/density, exact finite tent moments, not assumed coefficients.
5. `transverse_p2_exact`, `transverse_p2_zero_hessian`: p2 transverse well exactly t^4 u^4/4 and its second derivative at zero is zero. `aligned_p2_quadratic`: radial p2 well exactly 361(tu)^2-19(tu)^3+(tu)^4/4. `aligned_p4_exact`, `p4_aligned_lower` and actual spring formulas checked. Family p=6 matches accepted substrateRadialWell exactly.
6. Exact tent spring E_s=a^2 R(16+8/R^2), unique normalized scale-neutral p=6, exact sixth moment ratio and finite error bound checked. Earlier discrete cutoff averaging and adjointness, shell mass lower obstruction, minimum even exponent under bounded shell mass remain intact.

## Strongest analytic theorem (infinite full vector field, not yet end-to-end Lean)

For even integer p>=2 change only the radial well to
V_p(rho)=19^4/4*((rho-361)/361)^p.
Fix the uniform vacuum psi=0, chi=19 n for unit complex n. For perturbations (psi,xi=chi-19n, velocities), let Q_p be the coefficient of t^2 in the actual Hamiltonian expanded along compact perturbations. Then the full nonlinear Hamiltonian admits a unique continuous (indeed smooth) extension to completion under sqrt(Q_p) **iff p>=6**.

For p>=4 Q_p is quadratic kinetic energy + 361/2 ||psi||_2^2 + weighted wedge difference of n∧psi (w/2) + actual chi spring. p2 adds only the real radial mass term (Re <19n,xi>)^2. Thus transverse complex perturbations remain massless even at p2.

Sufficiency, p>=6: a compactly supported scalar lattice deficit embeds into a large finite cyclic cube with zero exterior padding; wrap edges carry zero deficit. Finite Sobolev inequality applies. Extend to decaying finite-gradient fields by sign-preserving amplitude truncations; gradient convergence is dominated by the original gradients and follows pointwise. For complex vector xi, norm difference <= vector difference, so scalar Sobolev on its magnitude gives xi in ell6 and bounded. Psi in ell2 from its tangent mass. chi bounded. Products are controlled: chi∧psi in ell2, finite shifts continuous; mixed intensity bounded by ||chi||_infty^2||psi||_2^2; psi quartic finite; delta rho=2Re<19n,xi>+||xi||^2 in ell6. The radial polynomial terms are homogeneous products of degrees p through 2p; each is continuous multilinear on this completion by six-factor Hölder and remaining sup bounds, so H_p extends smoothly. This is a fixed lattice domain argument, not an unbounded-amplitude continuum theorem.

Necessity: explicit finite tent obstruction above. For p2 choose transverse xi=u e perpendicular to n, real radial projection vanishes identically, delta rho=u^2 and potential u^4/4. For p4 choose aligned deficit xi=-u n; delta rho=-u(38-u). The two well energies diverge despite spring/tangent norm tending to zero. Psi and velocities zero; other terms vanish. Thus no continuous extension even at zero for p2 or p4. More generally, compact-gradient completion identifies with decaying finite-gradient class by sign-preserving amplitude clipping and ell6 Sobolev convergence.

## What this means and what it does not

Six is the smallest stable even restoring power for which every disturbance of finite ordinary tangent wave/spring energy also has finite total energy, with continuous dependence on the tangent norm. Higher even powers also meet this domain condition. Six is uniquely scale-neutral for the leading static 3D gradient/defect energy, with native product-tent spring and radial energies both remaining finite and nonzero under u_R=R^-1/2 U(i/R); p4 diverges and p8 vanishes. Leading continuum nonlinear wave energy-criticality agrees. Neither criterion is an extra axiom already proved from action algebra, nor is this historical proof of why six was first chosen.

Finite-step dynamics alone does not select six: p4 force cubic maps ell6 to ell2 and preserves finite elastic phase for finite centered ticks, though full quartic Hamiltonian may diverge. Its smaller finite-Hamiltonian phase domain is valid. Exact lattice breaks continuous dilation. Canonical 3+1 action scale neutrality differs (quartic); avoid conflating it with 3D energy criticality. No experimental or physical validation claimed.

## Remaining Lean bridge

- Formalize embedding of compactly supported integer-lattice cube into zero-padded finite cyclic cube and exact equality of finite/infinite summed bonds; then monotone amplitude truncation and gradient/Sobolev completion.
- Formalize full complex-vector tangent coefficient, all product continuity and radial polynomial smoothness on homogeneous gradient Hilbert completion. Finite scalar proof and exact transverse p2 Hessian are checked ingredients.
- If required, finish derivative-free cutoff transfer and small prescribed-source existence from accepted Green lemmas (not part of full Hamiltonian-domain proof).
- Prove, independent of desired conclusion, whether full tangent-domain continuity/minimal degree is an essential physical selection principle. Current action algebra does not force p6 rather than p8.

The existing action, numerical coefficients, and archived research preprint are unchanged. This is not an experimental validation or a statement of historical design intent.
