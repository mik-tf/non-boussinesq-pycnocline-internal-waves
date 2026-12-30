# Provenance

Author model family: Gemini (Google)
Independent referee model family: ChatGPT (OpenAI), Grok (xAI)
Cross-family priority auditor model family: ChatGPT (OpenAI)

This file records how the paper was made. The Lean 4 formalization can be checked from `lean/` (including the compact statement-audit file `lean/Challenge.lean`), and the C99 interval certifier and Python spectral/ODE checks can be repeated from `code/`.

## Timeline

| Date | Step |
|:--|:--|
| December 2026 | Derivation of the Liouville operator on `(-1, 1)`, exact weighted flux identity `2 lambda lambda' = b E`, uniform two-sided dispersion sandwich, and resolution of finite-difference discretization artifacts via Gegenbauer spectral and `RK5(4)` shooting cross-checks. |
| 30 December 2026 | Lean 4 development (`lean/InternalWaves/` and `lean/Challenge.lean`), transcendental-free C99 interval certifier (`code/pycnocline_cert.c`), Python SymPy/Gegenbauer/`RK5(4)` suite (`code/verify_pycnocline.py`), publication figures (`figures/`), manuscript (`paper.md`), and companion introduction (`intro/intro.md`), version 1.0. |
| 30 December 2026 | Independent cross-family adversarial priority audit (ChatGPT (OpenAI)), independent cross-family referee reviews (ChatGPT (OpenAI) and Grok (xAI)), and independent writing review (Qwen (Alibaba)). |

## Cross-Family Adversarial Priority Audit

Priority auditor model family: ChatGPT (OpenAI)

Verified `CLEAR` on 30 December 2026 (independently of the authoring family) after inspecting proof bodies and intermediate estimates of Groen (1948), Long (1965), Yih (1965), Sutherland (2010), Vallis (2017), and Schmid (2022, 2024), not merely titles/abstracts or keyword searches. No prior proof of the exact weighted flux identity, uniform two-sided dispersion sandwich with constants `1/2` and `1/4`, mode-count sandwich, or unique level crossings was found.

## Unformalized-Prose Lemma Inventory

| Lemma / Result | Status | Independent Referee Family | Scope Checked |
|:--|:--|:--|:--|
| Lemma 1: compact embedding `D_0 -> L^2(-1, 1)`, Frobenius exponent `+k/2`, weighted Wronskian simplicity, and Kato type-(A) analyticity | new | ChatGPT (OpenAI), Grok (xAI) | Full proof body checked line-by-line against `k > 0, b >= 0` hypotheses |
| Lemma 2: exponential tail decay `F(y) = O(e^{-2k|y|}) -> 0` and justification of integrating `F'(y)` over `(-infinity, infinity)` | new | ChatGPT (OpenAI), Grok (xAI) | Full proof body checked; local flux integrand verified in Lean 4 (`localFlux`) and SymPy |
| Groen Boussinesq spectrum `d_n = (k+n)(k+n+1)` at `b = 0` and Kato type-(A) perturbation theorem | cited | ChatGPT (OpenAI), Grok (xAI) | Checked against [Gro48] and [Kat95] |

## Not done

- No external human referee has examined the proof.
- The Lean 4 project verifies the algebraic cancellation (`localFlux`), slope bounds (`modeSlope`), differential-inequality integration (`modeSandwich`), frequency sandwich (`frequencySandwich`), finite-truncation mode-count sandwich (`modeCountSandwich`), and unique level crossing (`uniqueLevelCrossing`), taking the spectral-theoretic differentiability and energy hypotheses of Lemmas 1 and 2 from the manuscript.
- The C99 and Python numerical suites check finite parameter grids and are cross-checks rather than proofs of the continuum theorems.

## Authorship

The author is Michaël Perreault. The use of AI is stated in the paper.
