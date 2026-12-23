/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/
module

public import C19Core.Extensions.CoarseGraining.OperationalScale

@[expose] public section
namespace C19Core.CoarseGraining
open LeanDirac Complex
noncomputable section

def relativePhaseStep (h A B : ℝ) : ℂ :=
  harmonicPhaseStep h B * star (harmonicPhaseStep h A)

def relativePsiPhase {Site : Type} (q : State Site) (i : Site) : ℂ :=
  q.psi i 2 * star (q.psi i 1)

/-- Removing the common carrier uses two components of the same native orbit. -/
theorem calibration_relative_phase {Site : Type} (u : Site → ℂ) (p q s D h : ℝ)
    (n : ℕ) (i : Site) :
    relativePsiPhase (calibrationHistory u p q s D h n) i =
      relativePhaseStep h (clockRate p q s) (rulerRate p q s D)^n *
        relativePsiPhase (calibrationHistory u p q s D h 0) i := by
  simp [relativePsiPhase, relativePhaseStep, calibrationHistory, stateOfLayer, calibrationLayer,
    clockAmplitude, star_mul, mul_pow, star_pow]
  ring

theorem harmonicPhaseStep_norm (h K : ℝ) (hk : 0 ≤ centeredPhaseRateSq h K) :
    ‖harmonicPhaseStep h K‖ = 1 := by
  have hs := (harmonicPhaseStep_laws h K hk).1
  rw [normSq_eq_norm_sq] at hs
  nlinarith [norm_nonneg (harmonicPhaseStep h K)]

theorem relative_step_chord (h A B : ℝ) (hA : 0 ≤ centeredPhaseRateSq h A) :
    ‖relativePhaseStep h A B - 1‖ = ‖harmonicPhaseStep h B - harmonicPhaseStep h A‖ := by
  have hc : harmonicPhaseStep h A * star (harmonicPhaseStep h A) = 1 := by
    simpa [(harmonicPhaseStep_laws h A hA).1] using Complex.mul_conj (harmonicPhaseStep h A)
  unfold relativePhaseStep
  rw [← hc, ← sub_mul, norm_mul, norm_star, harmonicPhaseStep_norm h A hA, mul_one]

private theorem radial_rate_difference (h A B : ℝ) (ha : 0 ≤ A) (hab : A ≤ B)
    (hB : h^2*B ≤ 1) :
    0 ≤ centeredPhaseRateSq h A ∧
    centeredPhaseRateSq h A ≤ centeredPhaseRateSq h B ∧
    centeredPhaseRateSq h B - centeredPhaseRateSq h A ≤ B-A := by
  have hz : 0 ≤ (h^2) := sq_nonneg h
  have haB := (mul_le_mul_of_nonneg_left hab hz).trans hB
  have hfact : 0 ≤ 1-h^2*(A+B)/4 := by nlinarith only [haB,hB]
  have hfact₁ : 1-h^2*(A+B)/4 ≤ 1 := by
    have h : 0 ≤ h^2*(A+B) := mul_nonneg hz (add_nonneg ha (ha.trans hab))
    linarith
  have hd : centeredPhaseRateSq h B - centeredPhaseRateSq h A =
      (B-A)*(1-h^2*(A+B)/4) := by unfold centeredPhaseRateSq; ring
  refine ⟨mul_nonneg ha (by linarith), ?_, ?_⟩
  · apply sub_nonneg.mp
    rw [hd]
    exact mul_nonneg (sub_nonneg.mpr hab) hfact
  · rw [hd]
    exact mul_le_of_le_one_right (sub_nonneg.mpr hab) hfact₁

/-- A nonzero carrier gap converts a squared-rate change to a phase change.
The constant does not involve the size of the periodic array. -/
theorem relative_step_bound (h A B μ : ℝ) (hh : 0 ≤ h) (hh₁ : h ≤ 1)
    (ha : 0 ≤ A) (hab : A ≤ B) (hB : h^2*B ≤ 1) (hμ : 0 < μ)
    (hgap : μ ≤ Real.sqrt (centeredPhaseRateSq h A)) :
    ‖relativePhaseStep h A B - 1‖ ≤ h*(B-A)*(1/2+1/μ) := by
  obtain ⟨hA, hAB, hD⟩ := radial_rate_difference h A B ha hab hB
  let a := Real.sqrt (centeredPhaseRateSq h A)
  let b := Real.sqrt (centeredPhaseRateSq h B)
  have hab' : a ≤ b := Real.sqrt_le_sqrt hAB
  have hdas : (b-a)*μ ≤ B-A := by
    have hsum : μ ≤ b+a := by linarith [Real.sqrt_nonneg (centeredPhaseRateSq h B)]
    calc
      _ ≤ (b-a)*(b+a) := mul_le_mul_of_nonneg_left hsum (sub_nonneg.mpr hab')
      _ = centeredPhaseRateSq h B - centeredPhaseRateSq h A := by
        have ha2 := Real.sq_sqrt hA
        have hb2 := Real.sq_sqrt (hA.trans hAB)
        change a^2 = _ at ha2
        change b^2 = _ at hb2
        nlinarith only [ha2,hb2]
      _ ≤ _ := hD
  have hdv := (le_div_iff₀ hμ).mpr hdas
  rw [relative_step_chord h A B hA]
  refine (norm_le_abs_re_add_abs_im _).trans ?_
  change |(1-h^2*B/2)-(1-h^2*A/2)| + |h*b-h*a| ≤ _
  rw [show 1-h^2*B/2-(1-h^2*A/2) = -(h^2*(B-A)/2) by ring,
    abs_neg, abs_of_nonneg (by positivity : 0 ≤ h^2*(B-A)/2),
    ← mul_sub, abs_of_nonneg (mul_nonneg hh (sub_nonneg.mpr hab'))]
  have hh₂ : h*h ≤ h := by nlinarith
  have hreal := mul_le_mul_of_nonneg_right hh₂
    (show 0 ≤ (B-A)/2 by positivity)
  have him := mul_le_mul_of_nonneg_left hdv hh
  rw [show h^2*(B-A)/2 = h*h*((B-A)/2) by ring]
  exact (add_le_add hreal him).trans_eq (by ring)

private theorem norm_pow_sub_one (z : ℂ) (hz : ‖z‖ = 1) (n : ℕ) :
    ‖z^n-1‖ ≤ (n:ℝ)*‖z-1‖ := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, show z^n*z-1 = (z^n-1)*z+(z-1) by ring]
    calc
      _ ≤ ‖(z^n-1)*z‖+‖z-1‖ := norm_add_le _ _
      _ ≤ _ := by
        rw [norm_mul, hz, mul_one, Nat.cast_succ, add_mul, one_mul]
        exact add_le_add_left ih _

/-- The chord travelled by the native χ reference per step is exactly h θ. -/
theorem slow_chi_clock_chord (h θ : ℝ) (hh : 0 ≤ h) (hθ : 0 ≤ θ)
    (hk : 0 ≤ centeredPhaseRateSq h (θ^2)) :
    ‖harmonicPhaseStep h (θ^2) - 1‖ = h*θ := by
  have hu := (harmonicPhaseStep_laws h (θ^2) hk).1
  have hc : normSq (harmonicPhaseStep h (θ^2) - 1) = (h*θ)^2 := by
    simp only [normSq_apply, Complex.sub_re, Complex.sub_im, one_re, one_im, sub_zero,
      harmonicPhaseStep] at hu ⊢
    nlinarith only [hu]
  rw [normSq_eq_norm_sq] at hc
  nlinarith only [hc, norm_nonneg (harmonicPhaseStep h (θ^2)-1), mul_nonneg hh hθ]

/-- On a fixed interval measured by the slow χ phase, the accumulated
area-driven relative Ψ phase change goes to zero with the spatial pitch. -/
theorem envelope_on_chi_clock (h θ p q s μ T : ℝ) (n : ℕ)
    (hh : 0 ≤ h) (hh₁ : h ≤ 1) (hθ : 0 < θ) (hp : 0 ≤ p) (hq : 0 ≤ q) (hs : 0 ≤ s)
    (hμ : 0 < μ) (hgap : μ ≤ Real.sqrt (centeredPhaseRateSq h (clockRate p q s)))
    (hband : h^2*rulerRate p q s (axisStencilRate θ) ≤ 1)
    (ht : (n:ℝ)*h*θ ≤ T) :
    ‖relativePhaseStep h (clockRate p q s) (rulerRate p q s (axisStencilRate θ))^n-1‖ ≤
      T*θ*(12*s/19^2)*(1/2+1/μ) := by
  let A := clockRate p q s
  let B := rulerRate p q s (axisStencilRate θ)
  let z := relativePhaseStep h A B
  have ha : 0 ≤ A := by unfold A clockRate; positivity
  have hD := axisStencilRate_bounds θ
  have hab : A ≤ B :=
    le_add_of_nonneg_right (div_nonneg (mul_nonneg hs hD.1) (by norm_num))
  obtain ⟨hk, hAB, _⟩ := radial_rate_difference h A B ha hab hband
  have hz : ‖z‖ = 1 := by
    unfold z relativePhaseStep
    rw [norm_mul, norm_star, harmonicPhaseStep_norm h A hk,
      harmonicPhaseStep_norm h B (hk.trans hAB), mul_one]
  have hd : B-A ≤ 12*s/19^2*θ^2 := by
    have hm := div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hD.2 hs)
      (by norm_num : (0:ℝ) ≤ 19^2)
    unfold B rulerRate A
    linarith only [hm, show s*(12*θ^2)/19^2 = (12*s/19^2)*θ^2 by ring]
  have hc : 0 ≤ 1/2+1/μ := by positivity
  have hn : 0 ≤ (n:ℝ) := Nat.cast_nonneg _
  calc
    _ ≤ (n:ℝ)*‖z-1‖ := norm_pow_sub_one z hz n
    _ ≤ (n:ℝ)*(h*(B-A)*(1/2+1/μ)) :=
      mul_le_mul_of_nonneg_left (relative_step_bound h A B μ hh hh₁ ha hab hband hμ hgap) hn
    _ ≤ (n:ℝ)*(h*(12*s/19^2*θ^2)*(1/2+1/μ)) := by gcongr
    _ = ((n:ℝ)*h*θ)*θ*(12*s/19^2)*(1/2+1/μ) := by ring
    _ ≤ _ := by gcongr

/-- The χ density sets the drag on area dispersion as well as a lower bound
on the Ψ carrier. Softening χ within this family cannot rescue the beat. -/
theorem envelope_uniform_on_chi_clock (h θ p q s T : ℝ) (n : ℕ)
    (hh : 0 ≤ h) (hh₁ : h ≤ 1) (hθ : 0 < θ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hs : 0 < s) (hs₁ : s ≤ 19^2)
    (hband : h^2*rulerRate p q s (axisStencilRate θ) ≤ 1)
    (ht : (n:ℝ)*h*θ ≤ T) :
    ‖relativePhaseStep h (clockRate p q s) (rulerRate p q s (axisStencilRate θ))^n-1‖ ≤
      T*θ*(12/19^2)*(19^2/2+38) := by
  let A := clockRate p q s
  let μ := Real.sqrt s/2
  have hμ : 0 < μ := by unfold μ; positivity
  have hsa : s ≤ A := by unfold A clockRate; linarith
  have hA : 0 ≤ A := hs.le.trans hsa
  have hD := (axisStencilRate_bounds θ).1
  have hab : A ≤ rulerRate p q s (axisStencilRate θ) :=
    le_add_of_nonneg_right (div_nonneg (mul_nonneg hs.le hD) (by norm_num))
  have hbandA := (mul_le_mul_of_nonneg_left hab (sq_nonneg h)).trans hband
  have hgap2 : s/4 ≤ centeredPhaseRateSq h A := by
    unfold centeredPhaseRateSq
    calc
      _ ≤ A/4 := div_le_div_of_nonneg_right hsa (by norm_num)
      _ ≤ _ :=
        (show A*(1/4) ≤ A*(1-h^2*A/4) from
          mul_le_mul_of_nonneg_left (by linarith) hA).trans_eq' (by ring)
  have hgap : μ ≤ Real.sqrt (centeredPhaseRateSq h A) := by
    have he : μ = Real.sqrt (s/4) := by rw [Real.sqrt_div hs.le]; norm_num [μ]
    rw [he]
    exact Real.sqrt_le_sqrt hgap2
  have hT : 0 ≤ T := (by positivity : 0 ≤ (n:ℝ)*h*θ).trans ht
  have hsqrt := Real.sq_sqrt hs.le
  have hroot : Real.sqrt s ≤ 19 := by
    nlinarith [Real.sqrt_nonneg s, hsqrt]
  have halg : (12*s/19^2)*(1/2+1/μ) = (12/19^2)*(s/2+2*Real.sqrt s) := by
    unfold μ
    field_simp [Real.sqrt_ne_zero'.mpr hs]
    nlinarith only [hsqrt]
  refine (envelope_on_chi_clock h θ p q s μ T n hh hh₁ hθ hp hq hs.le hμ hgap hband ht).trans ?_
  rw [mul_assoc (T*θ), halg, ← mul_assoc]
  gcongr
  linarith

/-- The exact sine part of the demodulated step factors through the difference
of squared rates. This is a genuine Ψ phase observable on the longer clock. -/
theorem relative_step_im_formula (h A B : ℝ) (hh : h ≠ 0) (ha : 0 ≤ A)
    (hab : A ≤ B) (hband : h^2*B ≤ 1)
    (hcarrier : 0 < centeredPhaseRateSq h A) :
    let a := Real.sqrt (centeredPhaseRateSq h A)
    let b := Real.sqrt (centeredPhaseRateSq h B)
    (relativePhaseStep h A B).im/h =
      (B-A)*((1-h^2*A/2)*(1-h^2*(A+B)/4)/(b+a)+h^2*a/2) := by
  obtain ⟨hA,hAB,_⟩ := radial_rate_difference h A B ha hab hband
  let a := Real.sqrt (centeredPhaseRateSq h A)
  let b := Real.sqrt (centeredPhaseRateSq h B)
  have hs : 0 < b+a := add_pos_of_nonneg_of_pos (Real.sqrt_nonneg _) (Real.sqrt_pos.mpr hcarrier)
  have hf : (b-a)*(b+a) = (B-A)*(1-h^2*(A+B)/4) := by
    have ha2 := Real.sq_sqrt hA
    have hb2 := Real.sq_sqrt (hA.trans hAB)
    change a^2 = centeredPhaseRateSq h A at ha2
    change b^2 = centeredPhaseRateSq h B at hb2
    unfold centeredPhaseRateSq at ha2 hb2
    nlinarith only [ha2,hb2]
  have hd : b-a = (B-A)*(1-h^2*(A+B)/4)/(b+a) := (eq_div_iff hs.ne').mpr hf
  change (relativePhaseStep h A B).im/h =
    (B-A)*((1-h^2*A/2)*(1-h^2*(A+B)/4)/(b+a)+h^2*a/2)
  have hi : (relativePhaseStep h A B).im =
      h*((b-a)*(1-h^2*A/2)+(B-A)*h^2*a/2) := by
    simp [relativePhaseStep, harmonicPhaseStep, Complex.mul_im, a, b]
    ring
  rw [hi, mul_div_cancel_left₀ _ hh, hd]
  ring

theorem chi_on_area_time (h θ : ℝ) (hh : 0 < h) (hθ : 0 < θ)
    (hk : 0 ≤ centeredPhaseRateSq h (θ^2)) :
    ‖harmonicPhaseStep h (θ^2)-1‖/(h*θ^2) = 1/θ := by
  rw [slow_chi_clock_chord h θ hh.le hθ.le hk]
  field_simp

end
end C19Core.CoarseGraining
