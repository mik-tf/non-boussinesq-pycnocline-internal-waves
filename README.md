# Exact Weighted Flux Identity, All-Mode Two-Sided Dispersion Sandwich, and Ordered Crossings for Non-Boussinesq Internal Gravity Waves in a Smooth Exponential-tanh Pycnocline

Michaël Perreault, ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-31.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25822521.svg)](https://doi.org/10.5281/zenodo.25822521)

Archived at [doi:10.5281/zenodo.25822521](https://doi.org/10.5281/zenodo.25822521).

The research paper proves an exact weighted flux-derivative identity and uniform two-sided dispersion bounds for every internal gravity-wave mode in an unbounded smooth exponential-tanh pycnocline without background shear flow.

## Main results

- **Weighted flux identity and exact slope bounds.** On `y in R` with density `rho(y) = rho_0 exp(-b tanh y)` (`b >= 0`), `p(y) = sech^2 y`, and `k > 0`, every eigenvalue branch `lambda_n(b) = k^2 / (omega_n/N_0)^2` emerging from Groen's Boussinesq spectrum `d_n = (k+n)(k+n+1)` is simple, real-analytic, and satisfies `2 lambda_n(b) lambda_n'(b) = b E_n(b)` with `E_n(b)` in `(k^2, lambda_n(b))`.
- **Uniform two-sided dispersion sandwich.** For every `n >= 0`, `k > 0`, and `b > 0`, `sqrt(d_n^2 + k^2 b^2 / 2) < lambda_n(b) < d_n + b^2 / 4`, placing the normalized frequency `omega_n(k, b) / N_0` strictly below Groen's Boussinesq frequency between `k / sqrt(d_n + b^2 / 4)` and `k / (d_n^2 + k^2 b^2 / 2)^(1/4)`. Both quadratic constants `1/2` and `1/4` are uniformly sharp as `k -> infinity`.
- **Mode-count sandwich and ordered crossings.** For any normalized cutoff `s > 0` (`T = k^2 / s^2`), the trapped-mode count `N(> s)` is enclosed between explicit Boussinesq counting formulas `C(T - b^2/4)` and `C(sqrt(max(0, T^2 - k^2 b^2 / 2)))`, and every level `T > d_n` is crossed monotonically and exactly once as `b` increases.

These results apply to normalized frequencies on the full line `y in R` for `k > 0`; finite-depth rigid-lid domains, `k = 0`, and varying `N_0(b)` lie outside the scope of this work.

## Contents

| Path | What it is |
|:--|:--|
| `paper.md`, `non-boussinesq-pycnocline-internal-waves.pdf` | the research paper |
| `intro/intro.md`, `intro/intro.pdf` | an introduction for non-specialists |
| `lean/` | Lean 4 project on Mathlib v4.36.0 with compact `lean/Challenge.lean` |
| `code/` | transcendental-free C99 interval certifier, Python SymPy/spectral/ODE verification, and figure script |
| `figures/` | the three figures, as PDF and PNG |
| `results/` | outputs of the C99 certifier, Python checks, Lean build, boundary scan, and SHA-256 checksums |
| `PROVENANCE.md` | how the paper was made and what has not been done |

## Verification

```
pip install -r code/requirements.txt
make c99        # transcendental-free C99 interval certifier (-O0 == -O2 == UBSan, FMA=0)
make check      # SymPy + Gegenbauer (M=140, 160) + RK5(4) shooting checks
make figures    # redraws the figures
make pdf        # needs pandoc, xelatex, and mdtexpdf
make lean       # needs elan; downloads the Mathlib cache and builds InternalWaves
```

The Lean proofs in `lean/InternalWaves/Basic.lean` build without `sorry` and without custom axioms (`propext`, `Classical.choice`, `Quot.sound` only across all six theorems), while `lean/Challenge.lean` isolates the theorem signatures cleanly with statement-only `sorry` stubs verified against `InternalWaves.Basic`. It verifies the local flux cancellation, slope bounds, differential-inequality sandwich, frequency comparison, finite-truncation mode-count sandwich, and unique level crossing. The analytical theorems proved in Section 2 of the research paper supply the explicit differentiability, energy-inequality, and integrated flux-balance hypotheses to those conditional Lean statements; spectral realization, simplicity, and endpoint decay remain outside the Lean formalization.

## Cite as

Michaël Perreault, *Exact Weighted Flux Identity, All-Mode Two-Sided Dispersion Sandwich, and Ordered Crossings for Non-Boussinesq Internal Gravity Waves in a Smooth Exponential-tanh Pycnocline*, research paper, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The text and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The code and the Lean project are licensed under the MIT License (`LICENSE`).
