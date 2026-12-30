import Mathlib

/-!
# Challenge: compact statement audit for non-Boussinesq internal waves in an exponential-tanh pycnocline

This standalone file states the proved algebraic, differential-inequality, frequency-sandwich,
mode-count comparison, and unique-crossing theorems using `sorry` placeholders and imports
Mathlib only. `lean-challenge-check` verifies that `InternalWaves` matches every statement
below identically and depends only on standard Lean axioms (`propext`, `Classical.choice`, `Quot.sound`).
-/

section InternalWavesChallenge

/-- Local flux-derivative identity canceling the odd `tanh y * sech^2 y` term in
`d/dy [rho * ((k^2 - lam * p) * psi^2 - (psi')^2)]`.
Here `r = rho`, `p = sech^2 y`, `x = tanh y`, `u = psi`, `v = psi'`, `a = psi''`,
`l = lam`, `q = k^2`. -/
theorem localFlux (r b p x u v a l q : ℝ)
    (h : a = b * p * v + (q - l * p) * u) :
    (-b * p * r) * ((q - l * p) * u ^ 2 - v ^ 2) +
      r * (2 * l * x * p * u ^ 2 + 2 * (q - l * p) * u * v - 2 * v * a) =
    -(b * r * p * (v ^ 2 + q * u ^ 2) - b * l * r * p ^ 2 * u ^ 2 - 2 * l * x * r * p * u ^ 2) := by
  sorry

/-- Exact weighted energy derivative `2 * l * D = b * E` and two-sided slope sandwich
`b * q < 2 * l * D` and `D < b / 2`, where `D = lam'(b)`, `q = k^2`, `l = lam(b)`,
`X = int x rho p psi^2`, `P = int rho p^2 psi^2`, and `E = int rho p ((psi')^2 + k^2 psi^2)`. -/
theorem modeSlope (b l q E X P D : ℝ)
    (hb : 0 < b) (hl : 0 < l) (hq : q < E) (he : E < l)
    (hf : D = X + b * P / 2) (hv : b * E - b * l * P - 2 * l * X = 0) :
    2 * l * D = b * E ∧ b * q < 2 * l * D ∧ D < b / 2 := by
  sorry

/-- Integration of the differential inequalities from `0` to `b` giving
`f(0)^2 + q * b^2 / 2 < f(b)^2` and `f(b) < f(0) + b^2 / 4`. -/
theorem modeSandwich (f g : ℝ → ℝ) (q b : ℝ)
    (hb : 0 < b) (hd : ∀ t, HasDerivAt f (g t) t)
    (hs : ∀ t ∈ Set.Ioo 0 b, t * q < 2 * f t * g t ∧ g t < t / 2) :
    f 0 ^ 2 + q * b ^ 2 / 2 < f b ^ 2 ∧ f b < f 0 + b ^ 2 / 4 := by
  sorry

/-- Conversion from the squared eigenvalue lower bound and linear upper bound to the
explicit two-sided sandwich for `lam` and the reversed four-term normalized frequency
sandwich `k / sqrt(d + b^2/4) < k / sqrt(l) < k / (d^2 + k^2*b^2/2)^(1/4) < k / sqrt(d)`. -/
theorem frequencySandwich (d k b l : ℝ)
    (hd : 0 < d) (hk : 0 < k) (hb : 0 < b) (hl : 0 < l)
    (hlo : d ^ 2 + k ^ 2 * b ^ 2 / 2 < l ^ 2) (hhi : l < d + b ^ 2 / 4) :
    Real.sqrt (d ^ 2 + k ^ 2 * b ^ 2 / 2) < l ∧
      l < d + b ^ 2 / 4 ∧
      k / Real.sqrt (d + b ^ 2 / 4) < k / Real.sqrt l ∧
      k / Real.sqrt l < k / Real.sqrt (Real.sqrt (d ^ 2 + k ^ 2 * b ^ 2 / 2)) ∧
      k / Real.sqrt (Real.sqrt (d ^ 2 + k ^ 2 * b ^ 2 / 2)) < k / Real.sqrt d := by
  sorry

/-- Mode-count inclusion sandwich for any finite truncation `Finset.range M` and any
cutoff `T > 0`: `#{n < M : d n < T - b^2/4} <= #{n < M : lam n < T} <= #{n < M : d n < sqrt(max 0 (T^2 - k^2*b^2/2))}`. -/
theorem modeCountSandwich (d lam : ℕ → ℝ) (k b T : ℝ) (M : ℕ)
    (hk : 0 < k) (hb : 0 < b) (hT : 0 < T)
    (hd_nonneg : ∀ n, 0 ≤ d n)
    (hsand : ∀ n, Real.sqrt (d n ^ 2 + k ^ 2 * b ^ 2 / 2) < lam n ∧ lam n < d n + b ^ 2 / 4) :
    ((Finset.range M).filter (fun n => d n < T - b ^ 2 / 4)).card ≤
      ((Finset.range M).filter (fun n => lam n < T)).card ∧
    ((Finset.range M).filter (fun n => lam n < T)).card ≤
      ((Finset.range M).filter (fun n => d n < Real.sqrt (max 0 (T ^ 2 - k ^ 2 * b ^ 2 / 2)))).card := by
  sorry

/-- Strict monotone unique crossing of every level `T > f(0)` when `0 < f(0)`, `0 < q`,
and `t * q < 2 * f(t) * f'(t)` for all `t > 0`. -/
theorem uniqueLevelCrossing (f g : ℝ → ℝ) (q T : ℝ)
    (hf0 : 0 < f 0) (hq : 0 < q) (hT : f 0 < T)
    (hd : ∀ t, HasDerivAt f (g t) t)
    (hs : ∀ t, 0 < t → t * q < 2 * f t * g t) :
    ∃! b : ℝ, 0 < b ∧ f b = T := by
  sorry

end InternalWavesChallenge
