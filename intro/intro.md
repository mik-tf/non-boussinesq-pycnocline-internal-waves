---
title: "Do heavier layers slow internal ocean waves? An exact answer for smooth pycnoclines"
description: "A plain-language introduction to the paper: why keeping full density inertia in a smooth exponential-tanh pycnocline always lowers every normalized wave-mode frequency relative to Groen's Boussinesq prediction, trapped inside sharp upper and lower formulas."
author: "Michaël Perreault"
date: "2026-12-31"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
header_title: "Do heavier layers slow internal ocean waves?"
---

**Abstract.** Deep inside the ocean or atmosphere, waves travel along the boundary layer where fluid density changes smoothly from lighter water above to denser water below. In 1948, Pier Groen found an exact formula for the frequencies of these internal waves under a standard simplification that ignores density differences except in buoyancy. When full density inertia is kept, the equation becomes asymmetric and standard comparisons break down. This note explains a sharp result for the smooth exponential-tanh pycnocline: keeping full density inertia always lowers every normalized modal frequency $\omega_n(k, b)/N_0$ relative to Groen's prediction at the same wavenumber $k$ and peak buoyancy frequency $N_0$, trapped inside a tight, exact two-sided band.

**Keywords.** internal gravity waves; ocean pycnocline; non-Boussinesq effect; dispersion relation; wave modes.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25822521](https://doi.org/10.5281/zenodo.25822521). This text is licensed under CC BY 4.0.*

# Waves inside a layered ocean {#sec.waves}

Stand on a beach and you see waves rolling along the boundary between air and water. Deep below the surface, a second kind of wave travels along the *pycnocline*, the transition layer where warm, lighter water rests over cold, denser water. Because the density jump between upper and lower water is much smaller than the jump between water and air, these *internal gravity waves* move far more slowly and can grow tens of meters tall without disturbing the ocean surface.

Every internal wave has a horizontal wavelength (captured by a dimensionless wavenumber $k > 0$) and a frequency $\omega$. Just as a guitar string vibrates in a fundamental tone and a sequence of overtones, a pycnocline traps an infinite ladder of vertical wave modes $n = 0, 1, 2, \dots$. Mode $0$ oscillates smoothly across the transition layer with no interior zeros; mode $1$ crosses zero once; mode $n$ crosses zero $n$ times and vibrates more slowly at fixed $k$.

# Groen's 1948 simplification {#sec.groen}

In 1948, Pier Groen [Gro48] studied a smooth pycnocline whose squared buoyancy frequency peaks in the middle with profile $N^2(y) = N_0^2\,\mathrm{sech}^2 y$. To solve the wave equation explicitly, he used the *Boussinesq approximation*: density differences are kept where gravity pulls heavier fluid downward, but ignored in the inertia of the moving fluid itself.

Under this simplification, Groen obtained a clean closed-form formula for every mode $n$:
$$\frac{\omega_n^{\mathrm{Groen}}(k)}{N_0} = \frac{k}{\sqrt{(k+n)(k+n+1)}},$$
where $N_0$ is the peak buoyancy frequency at the center of the layer. Writing $d_n = (k+n)(k+n+1)$ for Groen's eigenvalue parameter $\lambda_n(0) = k^2/(\omega_n/N_0)^2$, the Boussinesq approximation gives the baseline ladder $d_0 < d_1 < d_2 < \dots$ against which real stratification effects are measured.

# What happens when full density inertia is kept {#sec.nonboussinesq}

In a real fluid with density $\rho(y) = \rho_0 e^{-b\tanh y}$, the strength of the density variation is measured by $b \ge 0$ (small in the deep ocean, larger in sharp laboratory tanks or planetary atmospheres). Keeping full density inertia replaces the symmetric $b=0$ wave equation by a weighted equation $-(\rho\psi')' + k^2\rho\psi = \lambda\rho p\psi$.

When we rewrite this equation in symmetric form on $(-1, 1)$ via $x = \tanh y$, the asymmetry appears as a tilted potential $b x + \frac{1}{4}b^2(1-x^2)$. Because $b x$ is negative on one side of the layer and positive on the other, naive comparisons cannot even tell whether the normalized frequency goes up or down! Indeed, coarse finite-difference grids can accidentally give the wrong sign at small $b$ by underestimating oscillatory kinetic energy.

![Left: Gegenbauer spectral ($M=140$) eigenvalue shifts $\lambda_n(b) - d_n$ for modes $n=0,1,2$ at $k=1$, meeting at $0$ when $b=0$ and staying strictly between the dotted lower bounds and the dashed upper curve $b^2/4$ for $b>0$. Right: normalized frequency $\omega_0(1, b)/N_0$ decreases strictly below Groen's $b=0$ value inside the two-sided sandwich band.](../figures/fig1_dispersion_sandwich.png){width=96%}

<!-- audio-description
Figure 1 shows two panels over b from 0 to 5 at k=1. Left: Gegenbauer spectral shifts lambda_n(b) - d_n for n=0,1,2 meet both bounds at 0 when b=0 and stay strictly between their dotted lower curves and the black dashed upper curve b^2/4 for b>0. Right: the fundamental normalized frequency omega_0/N_0 begins at 1/sqrt(2) when b=0 and decreases smoothly below the dash-dotted Groen line strictly inside the shaded two-sided sandwich band for b>0.
-->

As Figure 1 shows, once stratification turns on ($b > 0$), the spectral dispersion curves stay well inside the shaded admissible band; the next section explains the identity behind these bounds.

# A hidden flux cancellation traps every mode {#sec.flux}

The companion research paper resolves this sign mystery across all modes $n \ge 0$, all wavenumbers $k > 0$, and all stratifications $b > 0$ using a classical physics trick: multiply the original weighted wave equation by $2\psi'$ and integrate across the whole vertical line. Because the wave dies out exponentially in both directions, the boundary flux vanishes, and the troublesome odd term cancels out completely!

What remains is a single positive identity:
$$2\lambda_n(b)\frac{d\lambda_n}{db} = b E_n(b),$$
where $E_n(b)$ is a weighted energy trapped strictly between $k^2$ and $\lambda_n(b)$. Integrating this inequality from $b = 0$ puts every mode into a two-sided sandwich:
$$\frac{k}{\sqrt{d_n + b^2/4}} < \frac{\omega_n(k, b)}{N_0} < \frac{k}{\left(d_n^2 + \frac{1}{2}k^2 b^2\right)^{1/4}} < \frac{\omega_n^{\mathrm{Groen}}(k)}{N_0}.$$
Both constants $1/2$ and $1/4$ are optimal: for each fixed mode number $n \ge 0$ and fixed stratification $b > 0$, both dispersion ratios approach their respective limiting constants as the horizontal wavenumber $k$ grows large.

# Counting modes and ordered crossings {#sec.counting}

Because every $\lambda_n(b)$ grows strictly and smoothly with $b$, the number of trapped modes above any normalized frequency threshold $s = \omega/N_0$ can only drop one mode at a time, in clean order, without ever bouncing back up. Moreover, comparing $\lambda_n(b)$ against Groen's explicit formula brackets the exact mode count between two simple integer formulas built from $d_n$.

# Scope {#sec.scope}

These bounds describe normalized frequencies $\omega_n/N_0$ on an unbounded vertical line without background shear flow at positive wavenumber $k > 0$. Varying the dimensional buoyancy scale $N_0(b)$ alters the dimensional frequency conversion $\omega_n = N_0(b) k / \sqrt{\lambda_n(b)}$, while rigid top and bottom walls introduce nonvanishing endpoint boundary flux; both cases lie outside the scope of this result.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to P. Groen, whose exact Boussinesq formula in *Internal waves in certain types of density distribution*, Nature **161** (1948), led us to the non-Boussinesq comparison on which the paper is built.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

*Exact Weighted Flux Identity, All-Mode Two-Sided Dispersion Sandwich, and Ordered Crossings for Non-Boussinesq Internal Gravity Waves in a Smooth Exponential-tanh Pycnocline*, Michaël Perreault. Research paper, version 1.0, 2026-12-30 (in the same archive as this text). It contains the full proofs, Lean 4 formalization, C99 interval certifier, and numerical verification scripts.

# References {#sec.refs .unnumbered}

- **[Gro48]** P. Groen, *Internal waves in certain types of density distribution*, Nature **161** (1948), 92, doi:10.1038/161092a0.
- **[Lon65]** R. R. Long, *On the Boussinesq approximation and its role in the theory of internal waves*, Tellus **17** (1965), no. 1, 46-52, doi:10.3402/tellusa.v17i1.9016.
- **[Sch24]** H. Schmid, *On the eigenvalues of the spheroidal wave equation*, arXiv:2402.07133 (2024).
- **[Sut10]** B. R. Sutherland, *Internal Gravity Waves*, Cambridge University Press, Cambridge, 2010.
- **[Val17]** G. K. Vallis, *Atmospheric and Oceanic Fluid Dynamics: Fundamentals and Large-Scale Circulation*, 2nd ed., Cambridge University Press, Cambridge, 2017, doi:10.1017/9781107588417.
