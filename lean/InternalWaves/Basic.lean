import Mathlib

/-!
# Non-Boussinesq Internal Gravity Waves in an Exponential-tanh Pycnocline

Formal proofs of the algebraic flux-derivative cancellation (`localFlux`),
exact weighted energy slope bounds (`modeSlope`), differential-inequality
integration (`modeSandwich`), normalized frequency comparison (`frequencySandwich`),
mode-count inclusion sandwich (`modeCountSandwich`), and strict unique level
crossing (`uniqueLevelCrossing`).
-/

theorem localFlux (r b p x u v a l q : ℝ)
    (h : a = b * p * v + (q - l * p) * u) :
    (-b * p * r) * ((q - l * p) * u ^ 2 - v ^ 2) +
      r * (2 * l * x * p * u ^ 2 + 2 * (q - l * p) * u * v - 2 * v * a) =
    -(b * r * p * (v ^ 2 + q * u ^ 2) - b * l * r * p ^ 2 * u ^ 2 - 2 * l * x * r * p * u ^ 2) := by
  rw [h]
  ring

theorem modeSlope (b l q E X P D : ℝ)
    (hb : 0 < b) (hl : 0 < l) (hq : q < E) (he : E < l)
    (hf : D = X + b * P / 2) (hv : b * E - b * l * P - 2 * l * X = 0) :
    2 * l * D = b * E ∧ b * q < 2 * l * D ∧ D < b / 2 := by
  have h1 : 2 * l * D = b * E := by
    rw [hf]
    linarith
  have h2 : b * q < 2 * l * D := by
    rw [h1]
    exact mul_lt_mul_of_pos_left hq hb
  have h3 : 2 * l * D < 2 * l * (b / 2) := by
    rw [h1]
    have hbl : b * E < b * l := mul_lt_mul_of_pos_left he hb
    linarith
  have h4 : D < b / 2 := by
    have h2l : 0 < 2 * l := by linarith
    exact lt_of_mul_lt_mul_left h3 (le_of_lt h2l)
  exact ⟨h1, h2, h4⟩

theorem modeSandwich (f g : ℝ → ℝ) (q b : ℝ)
    (hb : 0 < b) (hd : ∀ t, HasDerivAt f (g t) t)
    (hs : ∀ t ∈ Set.Ioo 0 b, t * q < 2 * f t * g t ∧ g t < t / 2) :
    f 0 ^ 2 + q * b ^ 2 / 2 < f b ^ 2 ∧ f b < f 0 + b ^ 2 / 4 := by
  have h_cont_f : Continuous f := continuous_iff_continuousAt.mpr fun t => (hd t).continuousAt
  let φ : ℝ → ℝ := fun t => f t ^ 2 - q * t ^ 2 / 2
  have hφ_deriv : ∀ t, HasDerivAt φ (2 * f t * g t - q * t) t := by
    intro t
    have hsq : HasDerivAt (fun t => f t ^ 2) (2 * f t * g t) t := by
      have hmul := (hd t).mul (hd t)
      convert hmul using 1
      · ext x; simp [sq]
      · ring
    have ht2 : HasDerivAt (fun t => q * t ^ 2 / 2) (q * t) t := by
      have ht := (hasDerivAt_pow 2 t).const_mul q
      have hdiv := ht.div_const 2
      convert hdiv using 1
      norm_num
      ring
    exact hsq.sub ht2
  have hφ_cont : ContinuousOn φ (Set.Icc 0 b) :=
    ((h_cont_f.pow 2).sub ((continuous_const.mul (continuous_pow 2)).div_const 2)).continuousOn
  have hφ_mono : StrictMonoOn φ (Set.Icc 0 b) := by
    apply strictMonoOn_of_deriv_pos (convex_Icc 0 b) hφ_cont
    intro t ht
    rw [interior_Icc] at ht
    rw [(hφ_deriv t).deriv]
    exact sub_pos.mpr (by linarith [(hs t ht).1])
  have hlo : φ 0 < φ b := hφ_mono (Set.left_mem_Icc.mpr hb.le) (Set.right_mem_Icc.mpr hb.le) hb
  have hlo' : f 0 ^ 2 + q * b ^ 2 / 2 < f b ^ 2 := by
    dsimp [φ] at hlo
    linarith
  let ψ : ℝ → ℝ := fun t => t ^ 2 / 4 - f t
  have hψ_deriv : ∀ t, HasDerivAt ψ (t / 2 - g t) t := by
    intro t
    have ht2 : HasDerivAt (fun t : ℝ => t ^ 2 / 4) (t / 2) t := by
      have := (hasDerivAt_pow 2 t).div_const 4
      convert this using 1
      ring
    exact ht2.sub (hd t)
  have hψ_cont : ContinuousOn ψ (Set.Icc 0 b) :=
    (((continuous_pow 2).div_const 4).sub h_cont_f).continuousOn
  have hψ_mono : StrictMonoOn ψ (Set.Icc 0 b) := by
    apply strictMonoOn_of_deriv_pos (convex_Icc 0 b) hψ_cont
    intro t ht
    rw [interior_Icc] at ht
    rw [(hψ_deriv t).deriv]
    exact sub_pos.mpr (hs t ht).2
  have hhi : ψ 0 < ψ b := hψ_mono (Set.left_mem_Icc.mpr hb.le) (Set.right_mem_Icc.mpr hb.le) hb
  have hhi' : f b < f 0 + b ^ 2 / 4 := by
    dsimp [ψ] at hhi
    linarith
  exact ⟨hlo', hhi'⟩

theorem frequencySandwich (d k b l : ℝ)
    (hd : 0 < d) (hk : 0 < k) (hb : 0 < b) (hl : 0 < l)
    (hlo : d ^ 2 + k ^ 2 * b ^ 2 / 2 < l ^ 2) (hhi : l < d + b ^ 2 / 4) :
    Real.sqrt (d ^ 2 + k ^ 2 * b ^ 2 / 2) < l ∧
      l < d + b ^ 2 / 4 ∧
      k / Real.sqrt (d + b ^ 2 / 4) < k / Real.sqrt l ∧
      k / Real.sqrt l < k / Real.sqrt (Real.sqrt (d ^ 2 + k ^ 2 * b ^ 2 / 2)) ∧
      k / Real.sqrt (Real.sqrt (d ^ 2 + k ^ 2 * b ^ 2 / 2)) < k / Real.sqrt d := by
  have hs_pos : 0 < d ^ 2 + k ^ 2 * b ^ 2 / 2 := by positivity
  have h_sqrt_lt : Real.sqrt (d ^ 2 + k ^ 2 * b ^ 2 / 2) < l := by
    rw [Real.sqrt_lt' hl]
    exact hlo
  have hd2_lt : d ^ 2 < d ^ 2 + k ^ 2 * b ^ 2 / 2 := by
    have : 0 < k ^ 2 * b ^ 2 / 2 := by positivity
    linarith
  have hd_lt_s : d < Real.sqrt (d ^ 2 + k ^ 2 * b ^ 2 / 2) := by
    calc d = Real.sqrt (d ^ 2) := (Real.sqrt_sq hd.le).symm
      _ < Real.sqrt (d ^ 2 + k ^ 2 * b ^ 2 / 2) := Real.sqrt_lt_sqrt (sq_nonneg d) hd2_lt
  have h_sr_hi : Real.sqrt l < Real.sqrt (d + b ^ 2 / 4) := Real.sqrt_lt_sqrt hl.le hhi
  have h_sr_lo : Real.sqrt (Real.sqrt (d ^ 2 + k ^ 2 * b ^ 2 / 2)) < Real.sqrt l :=
    Real.sqrt_lt_sqrt (Real.sqrt_nonneg _) h_sqrt_lt
  have h_sr_d : Real.sqrt d < Real.sqrt (Real.sqrt (d ^ 2 + k ^ 2 * b ^ 2 / 2)) :=
    Real.sqrt_lt_sqrt hd.le hd_lt_s
  refine ⟨h_sqrt_lt, hhi, ?_, ?_, ?_⟩
  · exact div_lt_div_of_pos_left hk (Real.sqrt_pos.mpr hl) h_sr_hi
  · exact div_lt_div_of_pos_left hk (Real.sqrt_pos.mpr (Real.sqrt_pos.mpr hs_pos)) h_sr_lo
  · exact div_lt_div_of_pos_left hk (Real.sqrt_pos.mpr hd) h_sr_d

theorem modeCountSandwich (d lam : ℕ → ℝ) (k b T : ℝ) (M : ℕ)
    (hk : 0 < k) (hb : 0 < b) (hT : 0 < T)
    (hd_nonneg : ∀ n, 0 ≤ d n)
    (hsand : ∀ n, Real.sqrt (d n ^ 2 + k ^ 2 * b ^ 2 / 2) < lam n ∧ lam n < d n + b ^ 2 / 4) :
    ((Finset.range M).filter (fun n => d n < T - b ^ 2 / 4)).card ≤
      ((Finset.range M).filter (fun n => lam n < T)).card ∧
    ((Finset.range M).filter (fun n => lam n < T)).card ≤
      ((Finset.range M).filter (fun n => d n < Real.sqrt (max 0 (T ^ 2 - k ^ 2 * b ^ 2 / 2)))).card := by
  constructor
  · apply Finset.card_le_card
    intro n hn
    simp only [Finset.mem_filter, Finset.mem_range] at hn ⊢
    refine ⟨hn.1, ?_⟩
    have h1 := (hsand n).2
    linarith [hn.2]
  · apply Finset.card_le_card
    intro n hn
    simp only [Finset.mem_filter, Finset.mem_range] at hn ⊢
    refine ⟨hn.1, ?_⟩
    have h1 : Real.sqrt (d n ^ 2 + k ^ 2 * b ^ 2 / 2) < T := lt_trans (hsand n).1 hn.2
    have h2 : d n ^ 2 + k ^ 2 * b ^ 2 / 2 < T ^ 2 := by
      have hsq : Real.sqrt (d n ^ 2 + k ^ 2 * b ^ 2 / 2) ^ 2 < T ^ 2 := by
        nlinarith [Real.sqrt_nonneg (d n ^ 2 + k ^ 2 * b ^ 2 / 2), h1, hT]
      rwa [Real.sq_sqrt (by positivity)] at hsq
    have h3 : d n ^ 2 < T ^ 2 - k ^ 2 * b ^ 2 / 2 := by linarith
    have h4 : d n ^ 2 < max 0 (T ^ 2 - k ^ 2 * b ^ 2 / 2) := lt_of_lt_of_le h3 (le_max_right _ _)
    calc d n = Real.sqrt (d n ^ 2) := (Real.sqrt_sq (hd_nonneg n)).symm
      _ < Real.sqrt (max 0 (T ^ 2 - k ^ 2 * b ^ 2 / 2)) :=
        Real.sqrt_lt_sqrt (sq_nonneg _) h4

theorem uniqueLevelCrossing (f g : ℝ → ℝ) (q T : ℝ)
    (hf0 : 0 < f 0) (hq : 0 < q) (hT : f 0 < T)
    (hd : ∀ t, HasDerivAt f (g t) t)
    (hs : ∀ t, 0 < t → t * q < 2 * f t * g t) :
    ∃! b : ℝ, 0 < b ∧ f b = T := by
  have h_cont : Continuous f := continuous_iff_continuousAt.mpr fun t => (hd t).continuousAt
  let φ : ℝ → ℝ := fun t => f t ^ 2 - q * t ^ 2 / 2
  have hφ_deriv : ∀ t, HasDerivAt φ (2 * f t * g t - q * t) t := by
    intro t
    have hsq : HasDerivAt (fun t => f t ^ 2) (2 * f t * g t) t := by
      have hmul := (hd t).mul (hd t)
      convert hmul using 1
      · ext x; simp [sq]
      · ring
    have ht2 : HasDerivAt (fun t => q * t ^ 2 / 2) (q * t) t := by
      have ht := (hasDerivAt_pow 2 t).const_mul q
      have hdiv := ht.div_const 2
      convert hdiv using 1
      norm_num
      ring
    exact hsq.sub ht2
  have hφ_mono : StrictMonoOn φ (Set.Ici 0) := by
    apply strictMonoOn_of_deriv_pos (convex_Ici 0)
    · exact ((h_cont.pow 2).sub ((continuous_const.mul (continuous_pow 2)).div_const 2)).continuousOn
    · intro t ht
      rw [interior_Ici] at ht
      rw [(hφ_deriv t).deriv]
      exact sub_pos.mpr (by linarith [hs t ht])
  have h_sq_lb : ∀ t, 0 < t → f 0 ^ 2 + q * t ^ 2 / 2 < f t ^ 2 := by
    intro t ht
    have hlt := hφ_mono (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr ht.le) ht
    dsimp [φ] at hlt
    linarith
  have h_f_pos : ∀ t, 0 ≤ t → 0 < f t := by
    intro t ht
    by_contra hle
    push Not at hle
    have hne : ∀ s ∈ Set.Icc 0 t, f s ≠ 0 := by
      intro s hs_mem
      rcases eq_or_lt_of_le hs_mem.1 with rfl | hs_pos
      · exact hf0.ne'
      · have hsq := h_sq_lb s hs_pos
        have hpos : 0 < f s ^ 2 := by
          have : 0 < f 0 ^ 2 + q * s ^ 2 / 2 := by positivity
          linarith
        exact sq_pos_iff.mp hpos
    have hivt := intermediate_value_Icc' ht h_cont.continuousOn
    have h0mem : (0 : ℝ) ∈ Set.Icc (f t) (f 0) := ⟨hle, hf0.le⟩
    rcases hivt h0mem with ⟨s, hs_mem, hs_eq⟩
    exact hne s hs_mem hs_eq
  have hg_pos : ∀ t, 0 < t → 0 < g t := by
    intro t ht
    have hft := h_f_pos t ht.le
    have hprod : 0 < 2 * f t * g t := by
      have hqt : 0 < t * q := mul_pos ht hq
      linarith [hs t ht]
    by_contra hgle
    push Not at hgle
    have : 2 * f t * g t ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (by linarith) hgle
    linarith
  have hf_mono : StrictMonoOn f (Set.Ici 0) := by
    apply strictMonoOn_of_deriv_pos (convex_Ici 0) h_cont.continuousOn
    intro t ht
    rw [interior_Ici] at ht
    rw [(hd t).deriv]
    exact hg_pos t ht
  let b_hi : ℝ := Real.sqrt (2 * (T ^ 2 - f 0 ^ 2) / q) + 1
  have hb_hi_pos : 0 < b_hi := by
    have : 0 ≤ Real.sqrt (2 * (T ^ 2 - f 0 ^ 2) / q) := Real.sqrt_nonneg _
    linarith
  have hT_pos : 0 < T := lt_trans hf0 hT
  have hb_hi_sq : T ^ 2 < f b_hi ^ 2 := by
    have hdiff : 0 < T ^ 2 - f 0 ^ 2 := by nlinarith
    have h1 : 2 * (T ^ 2 - f 0 ^ 2) / q ≤ Real.sqrt (2 * (T ^ 2 - f 0 ^ 2) / q) ^ 2 := by
      rw [Real.sq_sqrt (by positivity)]
    have h2 : Real.sqrt (2 * (T ^ 2 - f 0 ^ 2) / q) ^ 2 < b_hi ^ 2 := by
      dsimp [b_hi]
      nlinarith [Real.sqrt_nonneg (2 * (T ^ 2 - f 0 ^ 2) / q)]
    have h3 : 2 * (T ^ 2 - f 0 ^ 2) / q < b_hi ^ 2 := lt_of_le_of_lt h1 h2
    have h4 : T ^ 2 - f 0 ^ 2 < q * b_hi ^ 2 / 2 := by
      have := mul_lt_mul_of_pos_left h3 hq
      have hq_ne : q ≠ 0 := hq.ne'
      field_simp at this ⊢
      linarith
    have h5 := h_sq_lb b_hi hb_hi_pos
    linarith
  have hb_hi_gt : T < f b_hi := by
    have hfb := h_f_pos b_hi hb_hi_pos.le
    nlinarith
  have hivt := intermediate_value_Icc hb_hi_pos.le h_cont.continuousOn
  rcases hivt ⟨hT.le, hb_hi_gt.le⟩ with ⟨b, hb_mem, hb_eq⟩
  have hb_pos : 0 < b := by
    rcases eq_or_lt_of_le hb_mem.1 with rfl | hpos
    · linarith
    · exact hpos
  refine ⟨b, ⟨hb_pos, hb_eq⟩, ?_⟩
  rintro b' ⟨hb'_pos, hb'_eq⟩
  rcases lt_trichotomy b' b with hlt | rfl | hgt
  · have := hf_mono (Set.mem_Ici.mpr hb'_pos.le) (Set.mem_Ici.mpr hb_pos.le) hlt
    linarith
  · rfl
  · have := hf_mono (Set.mem_Ici.mpr hb_pos.le) (Set.mem_Ici.mpr hb'_pos.le) hgt
    linarith
