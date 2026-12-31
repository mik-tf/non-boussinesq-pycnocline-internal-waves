---
title: "Exact Weighted Flux Identity, All-Mode Two-Sided Dispersion Sandwich, and Ordered Crossings for Non-Boussinesq Internal Gravity Waves in a Smooth Exponential-tanh Pycnocline"
description: "An exact weighted flux identity cancels the odd drift term in the non-Boussinesq internal gravity-wave problem for an exponential-tanh pycnocline, proving a uniform two-sided dispersion sandwich, sharp quadratic constants 1/2 and 1/4, mode-count bounds, and unique level crossings for every mode."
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
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \newtheorem{proposition}[theorem]{Proposition}
    \theoremstyle{remark}
    \newtheorem{remark}[theorem]{Remark}
    ```
header_title: "Non-Boussinesq pycnocline internal waves"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We study linear internal gravity waves without background shear in an unbounded smooth pycnocline with exponential-tanh density $\rho(y) = \rho_0 e^{-b\tanh y}$ ($b \ge 0$, $y \in \mathbb{R}$) and buoyancy profile $p(y) = \mathrm{sech}^2 y$. For every horizontal wavenumber $k > 0$, the non-Boussinesq vertical structure problem $-(\rho\psi')' + k^2\rho\psi = \lambda\rho p\psi$ has simple real-analytic eigenvalue branches $\lambda_n(b) = k^2/(\omega_n/N_0)^2$ ($n \ge 0$) emerging from Groen's Boussinesq spectrum $d_n = (k+n)(k+n+1)$ at $b = 0$. Using a Liouville reduction on $(-1, 1)$ together with an exact weighted flux-derivative identity that cancels the odd $\tanh y\,\mathrm{sech}^2 y$ density-gradient term, we prove $2\lambda_n(b)\lambda_n'(b) = b E_n(b)$ with $E_n(b) \in (k^2, \lambda_n(b))$ for every $n \ge 0$, $k > 0$, and $b > 0$. Integrating this differential sandwich yields the uniform two-sided bounds $(d_n^2 + k^2 b^2/2)^{1/2} < \lambda_n(b) < d_n + b^2/4$ and the reversed frequency comparison $k/(d_n + b^2/4)^{1/2} < \omega_n(k, b)/N_0 < k/(d_n^2 + k^2 b^2/2)^{1/4} < \omega_n^{\mathrm{Groen}}(k)/N_0$, where both quadratic coefficients $1/2$ and $1/4$ are uniformly sharp as $k \to \infty$. We deduce exact integer mode-count enclosures at any normalized cutoff and prove that every level $T > d_n$ is crossed strictly monotonically and exactly once as $b$ increases. Algebraic and differential-comparison cores are verified in Lean 4, alongside a transcendental-free C99 interval certifier and independent spectral and ODE shooting checks.

**Keywords.** internal gravity waves, non-Boussinesq approximation, exponential-tanh pycnocline, Groen dispersion relation, Sturm-Liouville eigenvalues, weighted flux identity.

**MSC 2020.** 76B55 (primary); 34L15, 34B24, 35Q35 (secondary).

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25822521](https://doi.org/10.5281/zenodo.25822521). Research paper. The text is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

## Physical setting and Groen's Boussinesq limit {#sec.setting}

In a stably stratified incompressible fluid at rest with background density $\rho(y)$ depending on the dimensionless vertical coordinate $y = z / L \in \mathbb{R}$ (where $L > 0$ is the pycnocline half-width), two-dimensional linear internal gravity waves of horizontal wavenumber $k = k_{\mathrm{phys}} L > 0$ and angular frequency $\omega > 0$ obey the vertical structure equation without background flow [Lon65; Yih65; Sut10; Val17]:
$$-\frac{d}{dy}\!\left(\rho(y)\frac{d\psi}{dy}\right) + k^2\rho(y)\psi(y) = \frac{k^2}{\omega^2} \left(-\frac{g}{L}\frac{d\rho}{dy}\right)\psi(y), \qquad y \in \mathbb{R}, \tag{1}$$
where $\psi$ is the vertical displacement amplitude and $g > 0$ is gravitational acceleration.

We consider the classical smooth hyperbolic-tangent pycnocline in exponential form,
$$\rho(y) = \rho_0 e^{-b\tanh y}, \qquad \rho_0 > 0,\quad b \ge 0, \qquad p(y) := \mathrm{sech}^2 y = 1 - \tanh^2 y. \tag{2}$$
Its logarithmic density gradient is $- \rho'(y)/\rho(y) = b\,\mathrm{sech}^2 y = b p(y)$, so the buoyancy frequency squared is $N^2(y) = N_0^2 p(y)$ with peak squared buoyancy frequency $N_0^2 := g b / L$ fixed as the reference frequency scale. Setting the dimensionless spectral parameter
$$\lambda := \frac{k^2}{(\omega / N_0)^2} > 0, \tag{3}$$
equation (1) takes the weighted Sturm-Liouville form
$$-(\rho \psi')' + k^2 \rho \psi = \lambda \rho p \psi, \qquad y \in \mathbb{R}, \tag{4}$$
for decaying modes $\psi \in L^2(\mathbb{R}, \rho p\,dy)$ with finite kinetic-potential energy $\int_{\mathbb{R}} \rho((\psi')^2 + k^2\psi^2)\,dy < \infty$.

In the normalized Boussinesq extension ($b \to 0^+$ with peak buoyancy frequency $N_0$ held fixed, i.e., $g/L = N_0^2/b$ so the inertia factor $\rho/\rho_0 \to 1$ while the restoring profile $N_0^2 p(y)$ remains fixed), (4) reduces to
$$-\psi'' + k^2\psi = \lambda p \psi, \qquad y \in \mathbb{R}. \tag{5}$$
Groen [Gro48] solved (5) in closed form, obtaining the discrete eigenvalues
$$d_n := \lambda_n(0) = (k + n)(k + n + 1), \qquad n = 0, 1, 2, \dots, \tag{6}$$
and the Boussinesq dispersion relation $\omega_n^{\mathrm{Groen}}(k) / N_0 = k / \sqrt{d_n}$.

At positive stratification $b > 0$, non-Boussinesq inertia introduces the asymmetric weight $\rho(y) = \rho_0 e^{-b\tanh y}$ into (4). Under the unitary Liouville substitution $\phi = \sqrt{\rho}\,\psi$ and $x = \tanh y \in (-1, 1)$, the equation acquires the odd potential $b x$ alongside $\frac{1}{4}b^2(1 - x^2)$. Because $b x$ changes sign across the pycnocline center $x = 0$, standard pointwise potential comparisons and first-order symmetric perturbation bounds fail to determine even the global sign of $\lambda_n(b) - d_n$ across all modes $(n, k, b)$.

## Main results {#sec.results}

We resolve the non-Boussinesq shift completely across every mode $n \ge 0$, every $k > 0$, and every $b > 0$ by deriving an exact flux-derivative identity directly from the original weighted equation (4) that cancels the odd $b x$ expectation identically.

```{=latex}
\begin{theorem}[Weighted flux identity and exact slope bounds]\label{thm:flux}
```
Fix $k > 0$ and $\rho(y) = \rho_0 e^{-b\tanh y}$ with $b \ge 0$. For each $n \ge 0$, the $n$-th eigenvalue $\lambda_n(b)$ of (4) in the finite-energy space is simple, strictly increasing, and real-analytic on $b \in [0, \infty)$, with $\lambda_n(0) = d_n = (k+n)(k+n+1)$. Normalized by $\int_{\mathbb{R}} \rho p \psi_n^2\,dy = 1$ with $\psi_n$ real, every mode satisfies for all $b > 0$ the exact identity
$$2\lambda_n(b)\frac{d\lambda_n}{db} = b E_n(b), \qquad E_n(b) := \int_{\mathbb{R}} \rho(y) p(y)\!\left((\psi_n'(y))^2 + k^2 \psi_n(y)^2\right) dy, \tag{7}$$
together with the strict energy bounds $k^2 < E_n(b) < \lambda_n(b)$, and hence
$$k^2 < \frac{2\lambda_n(b)}{b}\frac{d\lambda_n}{db} < \lambda_n(b), \qquad \text{so} \qquad 0 < \frac{d\lambda_n}{db} < \frac{b}{2}. \tag{8}$$
```{=latex}
\end{theorem}
```

<!-- statement
id: thm.flux
label: PROVED
-->

Integrating the upper and lower differential inequalities in (8) from $0$ to $b$ yields a uniform two-sided dispersion comparison valid for every mode and every wavenumber.

```{=latex}
\begin{theorem}[Uniform two-sided dispersion sandwich and sharp constants]\label{thm:sandwich}
```
For every mode $n \ge 0$, every $k > 0$, and every $b > 0$,
$$\sqrt{d_n^2 + \frac{1}{2}k^2 b^2} < \lambda_n(b) < d_n + \frac{b^2}{4}. \tag{9}$$
Equivalently, in normalized frequency $\omega_n(k, b)/N_0 = k / \sqrt{\lambda_n(b)}$, every non-Boussinesq internal wave mode lies strictly below Groen's Boussinesq frequency and satisfies
$$\frac{k}{\sqrt{d_n + b^2/4}} < \frac{\omega_n(k, b)}{N_0} < \frac{k}{\left(d_n^2 + \frac{1}{2}k^2 b^2\right)^{1/4}} < \frac{k}{\sqrt{d_n}} = \frac{\omega_n^{\mathrm{Groen}}(k)}{N_0}. \tag{10}$$
Moreover, neither quadratic coefficient $1/2$ nor $1/4$ in (9) can be improved uniformly over $(k, n, b)$: for any fixed $n \ge 0$ and $b > 0$,
$$\lim_{k \to \infty} \frac{\lambda_n(b) - d_n}{b^2} = \frac{1}{4}, \qquad \lim_{k \to \infty} \frac{\lambda_n(b)^2 - d_n^2}{k^2 b^2} = \frac{1}{2}. \tag{11}$$
```{=latex}
\end{theorem}
```

<!-- statement
id: thm.sandwich
label: PROVED
-->

Figure \ref{fig:sandwich} illustrates the two-sided shift $\lambda_n(b) - d_n$ and the four-term frequency comparison (10) at $k = 1$.

![Left: Gegenbauer spectral ($M=140$) eigenvalue shifts $\lambda_n(b) - d_n$ ($n=0,1,2$, solid) for $k=1$ compared with the upper bound $b^2/4$ (dashed) and lower bounds $\sqrt{d_n^2 + \frac{1}{2}k^2 b^2} - d_n$ (dotted), matching at $b=0$ with shaded admissible bands for $b>0$. Right: normalized frequency $\omega_0(1, b)/N_0$ sandwiched between the lower and upper bounds of Theorem \ref{thm:sandwich} strictly below Groen's $b=0$ limit for $b>0$.\label{fig:sandwich}](figures/fig1_dispersion_sandwich.png){width=96%}

<!-- audio-description
Figure 1 has two side-by-side panels over b from 0 to 5 at k=1. The left panel plots Gegenbauer spectral shifts lambda_n(b) - d_n starting together at 0 when b=0 and rising monotonically, with all three modes n=0,1,2 staying strictly between their respective dotted lower bounds and the common black dashed upper bound b^2/4 for b>0. The right panel plots normalized fundamental frequency omega_0/N_0 equal to 1/sqrt(2) at b=0 and falling smoothly strictly inside the shaded sandwich band and below the horizontal dash-dotted Groen limit for b>0.
-->

Theorem \ref{thm:sandwich} immediately controls the number of propagating modes above any normalized frequency cutoff $s = \omega/N_0 > 0$ and forces every eigenvalue level above $d_n$ to be crossed in strict order.

```{=latex}
\begin{theorem}[Mode-count sandwich and ordered level crossings]\label{thm:counting}
```
For any normalized frequency cutoff $s > 0$ at wavenumber $k > 0$, set $T := k^2 / s^2$ and define the Boussinesq counting function $C(z) := \#\{n \ge 0 : d_n < z\}$, which equals $0$ for $z \le k(k+1)$ and
$$C(z) = \max\!\left(0,\, \left\lceil \sqrt{z + \frac{1}{4}} - \frac{1}{2} - k \right\rceil\right) \qquad (z > 0). \tag{12}$$
Then for every $b > 0$, the trapped-mode count $N(> s) := \#\{n \ge 0 : \omega_n(k, b)/N_0 > s\}$ obeys
$$C\!\left(T - \frac{b^2}{4}\right) \le N(> s) \le C\!\left(\sqrt{\max\!\left(0,\, T^2 - \frac{1}{2}k^2 b^2\right)}\right). \tag{13}$$
Furthermore, for every $n \ge 0$ and every level $T > d_n$, there exists a unique stratification parameter $b_n(T) > 0$ such that $\lambda_n(b_n(T)) = T$, with $\lambda_n(b) < T$ for $b < b_n(T)$ and $\lambda_n(b) > T$ for $b > b_n(T)$; crossing thresholds are strictly ordered across modes, with $b_n(T) < b_m(T)$ whenever $m < n$ and $T > d_n$.
```{=latex}
\end{theorem}
```

<!-- statement
id: thm.counting
label: PROVED
-->

## Related work and scope {#sec.related}

Groen [Gro48] introduced the $\tanh$ density profile and derived the Boussinesq eigenvalues (6). Long [Lon65] and Yih [Yih65] analyzed non-Boussinesq inertia effects in stratified flows, and the textbooks by Sutherland [Sut10] and Vallis [Val17] survey non-Boussinesq internal-wave scalings and WKB approximations without deriving the global identity (7) or uniform bounds (9). In the special-functions literature, Schmid [Sch22; Sch24] develops analytic dependence and eigenvalue algorithms for the confluent Heun / Coulomb spheroidal equation, which matches our Liouville operator under the parameter identification $\beta = -b$, $\gamma^2 = -b^2/4$, $\mu = k$, without deriving the all-mode energy-derivative identity $2\lambda\lambda' = bE$, the two-sided dispersion sandwich (9)-(10), or the mode-count bounds (13).

Two scope boundaries follow from our hypotheses. First, Theorems \ref{thm:flux}-\ref{thm:counting} hold for the normalized frequency $\omega_n/N_0$ on the full line $y \in \mathbb{R}$ with $k > 0$; if the dimensional buoyancy scale $N_0^2 = g b / L$ varies with $b$, then $\omega_n = N_0 k / \sqrt{\lambda_n(b)}$ acquires a $\sqrt{b}$ prefactor and need not decrease with $b$. Second, finite-depth rigid-lid domains $y \in [-H, H]$ introduce nonvanishing endpoint boundary flux in (7) and are outside the scope of this work, as is the singular limit $k = 0$.

# Spectral formulation and the weighted flux identity {#sec.proofs}

## Liouville reduction and analytic simple branches {#sec.liouville}

To establish spectral discreteness, simplicity, and real-analyticity in $b$, we map (4) to a fixed self-adjoint operator on $L^2((-1, 1), dx)$ independent of $b$.

```{=latex}
\begin{lemma}[Liouville formulation and analytic simplicity]\label{lem:liouville}
```
Under the change of variables $x = \tanh y \in (-1, 1)$ with $p(x) = 1 - x^2$ and $\phi(x) := \sqrt{\rho(y)}\,\psi(y) = \sqrt{\rho_0}\,e^{-bx/2}\psi(y)$, the weighted eigenvalue problem (4) is unitarily equivalent to $H(b)\phi = \lambda\phi$ on $L^2((-1, 1), dx)$, where $H(b)$ is the Friedrichs self-adjoint realization of
$$H(b) = -\frac{d}{dx}\!\left(p(x)\frac{d}{dx}\right) + \frac{k^2}{p(x)} + b x + \frac{b^2}{4}p(x) \tag{14}$$
with form domain $\mathcal{D}_0 := \{\phi \in L^2(-1, 1) : \int_{-1}^1 (p|\phi_x|^2 + p^{-1}|\phi|^2)\,dx < \infty\}$. For every $k > 0$ and $b \ge 0$, $H(b)$ has purely discrete simple spectrum $\lambda_0(b) < \lambda_1(b) < \dots$ tending to $+\infty$. Each branch $\lambda_n(b)$ is real-analytic on $[0, \infty)$ (extending evenly to $b \in \mathbb{R}$ by reflection $y \mapsto -y$), satisfies $\lambda_n(0) = d_n$, and has a normalized real eigenfunction $\phi_n(\cdot; b)$ ($\int_{-1}^1 \phi_n^2\,dx = \int_{\mathbb{R}} \rho p \psi_n^2\,dy = 1$) obeying Hellmann-Feynman:
$$\frac{d\lambda_n}{db} = \int_{-1}^1 \left(x + \frac{b}{2}p(x)\right)\phi_n(x)^2\,dx = X_n(b) + \frac{b}{2}P_n(b), \tag{15}$$
where $X_n(b) := \int_{\mathbb{R}} x \rho p \psi_n^2\,dy$ and $P_n(b) := \int_{\mathbb{R}} \rho p^2 \psi_n^2\,dy$.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem.liouville
label: PROVED
-->

*Proof.* Since $\tanh'(y) = p(y)$, we have $dy = dx / p(x)$ and $\frac{d}{dy} = p(x)\frac{d}{dx}$. Substituting $\psi = \rho_0^{-1/2}e^{bx/2}\phi$ gives $\sqrt{\rho(y)}\,\psi'(y) = p(x)(\phi_x + \frac{b}{2}\phi)$ and $\int_{\mathbb{R}} \rho p \psi^2\,dy = \int_{-1}^1 \phi^2\,dx$. The numerator quadratic form becomes
$$Q_b(\phi) := \int_{\mathbb{R}} \rho\!\left((\psi')^2 + k^2\psi^2\right) dy = \int_{-1}^1 \left[p\left(\phi_x + \frac{b}{2}\phi\right)^2 + \frac{k^2}{p}\phi^2\right] dx.$$
Under $x = \tanh y$, pulling back $\tilde{\phi}(y) := \phi(\tanh y)$ yields $\int_{-1}^1 (p\phi_x^2 + k^2 p^{-1}\phi^2)\,dx = \int_{\mathbb{R}} ((\partial_y \tilde{\phi})^2 + k^2 \tilde{\phi}^2)\,dy$ (since $dx = p\,dy$ and $\phi_x = p^{-1}\partial_y\tilde{\phi}$). Hence $\mathcal{D}_0$ pulls back to the standard Sobolev space $H^1(\mathbb{R})$ with $k$-weighted equivalent norm, contains $C_c^\infty(-1, 1)$ densely via the diffeomorphism $\tanh$, and renders $Q_b$ closed and semibounded below. For $\phi \in \mathcal{D}_0$ and $\delta \in (0, 1)$, integrating by parts on $[-1+\delta, 1-\delta]$ gives $\int_{-1+\delta}^{1-\delta} b p \phi \phi_x\,dx = \frac{b}{2}[p\phi^2]_{-1+\delta}^{1-\delta} + b\int_{-1+\delta}^{1-\delta} x\phi^2\,dx$. Because $\int_{-1}^1 p^{-1}\phi^2\,dx < \infty$ and $p\phi\phi_x$ is integrable on $(-1, 1)$, the limits of $p\phi^2$ as $x \to \pm 1$ exist and must vanish (otherwise $p\phi^2 \ge c > 0$ near an endpoint would make $\int p^{-1}\phi^2\,dx = \int (p\phi^2) p^{-2}\,dx$ diverge like $1/\delta$). Taking $\delta \to 0^+$ yields
$$Q_b(\phi) = \int_{-1}^1 \left[p\,\phi_x^2 + \left(\frac{k^2}{p} + b x + \frac{b^2}{4}p\right)\phi^2\right] dx,$$
which is the quadratic form of (14) on the $b$-independent domain $\mathcal{D}_0$.

To prove compact embedding $\mathcal{D}_0 \hookrightarrow L^2(-1, 1)$, fix $\delta \in (0, 1)$. On $[-1+\delta, 1-\delta]$ we have $p(x) \ge \delta(2-\delta) > 0$, so $\mathcal{D}_0$ embeds into $H^1(-1+\delta, 1-\delta)$ and hence compactly into $L^2(-1+\delta, 1-\delta)$ by Rellich-Kondrachov. On the endpoint intervals $|x| > 1 - \delta$, $p(x) < 2\delta$ gives
$$\int_{|x| > 1-\delta} \phi^2\,dx \le \frac{2\delta}{k^2} \int_{-1}^1 \frac{k^2}{p}\phi^2\,dx \le \frac{2\delta}{k^2} Q_0(\phi),$$
which vanishes uniformly on $Q_0$-bounded sets as $\delta \to 0^+$. Hence $\mathcal{D}_0 \hookrightarrow L^2(-1, 1)$ is compact, and $H(b)$ has purely discrete spectrum accumulating only at $+\infty$. At $b = 0$, substituting $\phi(x) = p(x)^{k/2} C_n^{(k+1/2)}(x)$ into (14) reproduces the Gegenbauer differential equation with eigenvalues $d_n = (k+n)(k+n+1)$, and polynomial completeness in $L^2((-1, 1), p^k\,dx)$ exhausts the spectrum.

Near each regular singular endpoint $t = 1 \mp x \to 0^+$, the indicial equation of $H(b)\phi = \lambda\phi$ is $-2\alpha^2 + k^2/2 = 0$, giving Frobenius exponents $\alpha = \pm k/2$. Only $\alpha = +k/2$ belongs to $\mathcal{D}_0$ (for $k \ge 1$, $t^{-k/2} \notin L^2$; for $0 < k < 1$, $\int_0^1 t^{-1} |t^{-k/2}|^2\,dt = \infty$). Thus any two eigenfunctions $\psi_1, \psi_2$ of (4) at the same eigenvalue $\lambda$ satisfy $\psi_j(y) = O(e^{-k|y|})$ and $\psi_j'(y) = O(e^{-k|y|})$ as $|y| \to \infty$ (since $t = 1 - |\tanh y| \sim 2e^{-2|y|}$). Their weighted Wronskian $W := \rho(y)(\psi_1\psi_2' - \psi_1'\psi_2)$ is constant on $\mathbb{R}$ by (4) and tends to $0$ as $y \to +\infty$, so $W \equiv 0$ and every eigenvalue $\lambda_n(b)$ is simple.

Finally, $V(b) := b x + \frac{b^2}{4}p$ is a bounded operator on $L^2(-1, 1)$ that is self-adjoint for every real $b \in \mathbb{R}$ and entire holomorphic in $b \in \mathbb{C}$, so $\{H(b)\}$ is a holomorphic family of type (A) [Kat95]. Simplicity across $b \in \mathbb{R}$ (since $y \mapsto -y$ makes $H(-b)$ unitarily equivalent to $H(b)$) prevents branch crossings and ensures that each $\lambda_n(b)$ and normalized real eigenfunction $\phi_n(\cdot; b)$ depends real-analytically on $b$, with (15) following by differentiating $\lambda_n(b) = Q_b(\phi_n(\cdot; b))$. $\square$

Notice in Figure \ref{fig:counting} (right) why direct comparison in (14) fails: the odd linear term $bx$ lowers the effective potential $V_{\mathrm{eff}}(x) = k^2/p + bx + b^2 p/4$ on $x < 0$ while raising it on $x > 0$.

## Boundary decay and proof of Theorems \ref{thm:flux}, \ref{thm:sandwich}, and \ref{thm:counting} {#sec.flux_proof}

We now cancel the odd term $X_n(b)$ using an exact flux identity on the original weighted equation (4).

```{=latex}
\begin{lemma}[Exact weighted flux identity]\label{lem:flux}
```
Let $\psi$ be a real finite-energy eigenfunction of (4) normalized by $\int_{\mathbb{R}} \rho p \psi^2\,dy = 1$ at $b \ge 0$, $k > 0$, $\lambda > 0$, and define
$$F(y) := \rho(y)\!\left[\left(k^2 - \lambda p(y)\right)\psi(y)^2 - (\psi'(y))^2\right]. \tag{16}$$
Then $F \in C^1(\mathbb{R})$ satisfies $\lim_{|y|\to\infty} F(y) = 0$ and
$$F'(y) = -\left[b\rho p\left((\psi')^2 + k^2\psi^2\right) - b\lambda\rho p^2 \psi^2 - 2\lambda x \rho p \psi^2\right], \tag{17}$$
where $x = \tanh y$. Integrating (17) over $\mathbb{R}$ gives $0 = b E - b\lambda P - 2\lambda X$, where $E := \int_{\mathbb{R}} \rho p((\psi')^2 + k^2\psi^2)\,dy$, $P := \int_{\mathbb{R}} \rho p^2\psi^2\,dy$, and $X := \int_{\mathbb{R}} x \rho p \psi^2\,dy$.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem.flux
label: PROVED
-->

*Proof.* By Lemma \ref{lem:liouville}, $\psi(y) = O(e^{-k|y|})$ and $\psi'(y) = O(e^{-k|y|})$ as $|y| \to \infty$, while $\rho_0 e^{-b} \le \rho(y) \le \rho_0 e^b$ and $0 < p(y) \le 1$. Hence $|F(y)| = O(e^{-2k|y|}) \to 0$ as $|y| \to \infty$ since $k > 0$. Using $\rho' = -b p \rho$, $p' = -2 x p$, and (4) written as $\psi'' = b p \psi' + (k^2 - \lambda p)\psi$, differentiating (16) gives
$$F'(y) = -b p \rho \left[(k^2 - \lambda p)\psi^2 - (\psi')^2\right] + \rho \left[2\lambda x p \psi^2 + 2(k^2 - \lambda p)\psi\psi' - 2\psi'\psi''\right].$$
Substituting $\psi'' = b p \psi' + (k^2 - \lambda p)\psi$, the cross-terms $2(k^2 - \lambda p)\psi\psi'$ cancel and $-2 b p (\psi')^2$ combines with $+b p (\psi')^2$ to yield (17) (formally verified as `localFlux` in Lean 4). Because every term in (17) decays like $O(e^{-2k|y|})$, integrating over $(-R, R)$ and sending $R \to \infty$ gives $0 = b E - b\lambda P - 2\lambda X$. $\square$

*Proof of Theorem \ref{thm:flux}.* Combining (15) with $b E_n - b\lambda_n P_n - 2\lambda_n X_n = 0$ from Lemma \ref{lem:flux} gives
$$2\lambda_n(b)\frac{d\lambda_n}{db} = 2\lambda_n X_n + b\lambda_n P_n = b E_n(b)$$
(formally verified as `modeSlope` in Lean 4). Since $\psi_n \in C^2(\mathbb{R})$ obeys $\int_{\mathbb{R}} \rho p \psi_n^2\,dy = 1$ and $\psi_n(y) \to 0$ as $|y| \to \infty$, $\psi_n$ is nonconstant and vanishes nowhere identically on any interval, while $\rho(y) p(y) > 0$ on $\mathbb{R}$ and $1 - p(y) = \tanh^2 y > 0$ for all $y \neq 0$. Thus $\int_{\mathbb{R}} \rho p (\psi_n')^2\,dy > 0$ and $\int_{\mathbb{R}} \rho(1-p)((\psi_n')^2 + k^2\psi_n^2)\,dy > 0$, whence
$$k^2 = k^2\int_{\mathbb{R}} \rho p \psi_n^2\,dy < E_n(b) = \int_{\mathbb{R}} \rho p\!\left((\psi_n')^2 + k^2\psi_n^2\right) dy < \int_{\mathbb{R}} \rho\!\left((\psi_n')^2 + k^2\psi_n^2\right) dy = \lambda_n(b),$$
where the last equality tests (4) against $\psi_n$ and integrates by parts. Multiplying $k^2 < E_n(b) < \lambda_n(b)$ by $b > 0$ yields (8). $\square$

*Proof of Theorem \ref{thm:sandwich}.* By Theorem \ref{thm:flux}, for every $t \in (0, b)$ we have $t k^2 < 2\lambda_n(t)\lambda_n'(t)$ and $0 < \lambda_n'(t) < t/2$. Integrating $(\lambda_n^2)' > t k^2$ and $\lambda_n' < t/2$ on $[0, b]$ (`modeSandwich` in Lean 4) yields $\lambda_n(0)^2 + \frac{1}{2}k^2 b^2 < \lambda_n(b)^2$ and $\lambda_n(b) < \lambda_n(0) + \frac{b^2}{4}$, which is (9) since $\lambda_n(0) = d_n > 0$. Taking positive square roots and inverting via $\omega_n(k, b)/N_0 = k/\sqrt{\lambda_n(b)}$ (`frequencySandwich` in Lean 4) yields (10).

For uniform sharpness as $k \to \infty$ with fixed $n \ge 0$ and $b > 0$, rationalizing the lower bound in (9) gives
$$\frac{k^2 / 2}{d_n + \sqrt{d_n^2 + \frac{1}{2}k^2 b^2}} < \frac{\lambda_n(b) - d_n}{b^2} < \frac{1}{4}.$$
Since $d_n = k^2 + (2n+1)k + n(n+1) \sim k^2$ as $k \to \infty$, the left-hand side converges to $1/4$, forcing $(\lambda_n(b) - d_n)/b^2 \to 1/4$. Squaring (9) similarly yields
$$\frac{1}{2} < \frac{\lambda_n(b)^2 - d_n^2}{k^2 b^2} < \frac{2 d_n b^2 / 4 + b^4 / 16}{k^2 b^2} = \frac{d_n}{2 k^2} + \frac{b^2}{16 k^2} \xrightarrow{k \to \infty} \frac{1}{2},$$
proving (11). $\square$

Figure \ref{fig:sharpness} illustrates the numerical $k \to \infty$ approach toward both $1/4$ and $1/2$ across $n = 0, 1, 2$ at $b = 2$.

![Large-wavenumber numerical approach at $b=2$ for $n=0,1,2$: $(\lambda_n(b) - d_n)/b^2$ approaches $1/4$ from below (left) while $(\lambda_n(b)^2 - d_n^2)/(k^2 b^2)$ approaches $1/2$ from above (right).\label{fig:sharpness}](figures/fig2_large_k_sharpness.png){width=96%}

<!-- audio-description
Figure 2 has two log-x panels over wavenumber k from 1 to 250 at b=2 for Gegenbauer spectral modes n=0,1,2. On the left, the plotted values of (lambda_n - d_n)/b^2 numerically increase from below 0.16 toward the dashed horizontal line at 1/4. On the right, the plotted values of (lambda_n^2 - d_n^2)/(k^2 b^2) numerically decrease from above (starting near 0.66, 1.99, and 3.49 at k=1) toward the dashed horizontal line at 1/2.
-->

At $k = 20$ and $b = 2$ for the fundamental mode, $(\lambda_0 - d_0)/b^2 \approx 0.2436$ and $(\lambda_0^2 - d_0^2)/(k^2 b^2) \approx 0.5122$, already close to $1/4$ and $1/2$. We next deduce the mode-count and level-crossing consequences of Theorem \ref{thm:sandwich}.

*Proof of Theorem \ref{thm:counting}.* By (3), $\omega_n(k, b)/N_0 > s$ is equivalent to $\lambda_n(b) < T = k^2/s^2$. Since $d_n = (k+n)(k+n+1) = (k+n+1/2)^2 - 1/4$, the condition $d_n < z$ for $n \ge 0$ holds if and only if $z > 0$ and $n < (z+1/4)^{1/2} - 1/2 - k$, giving (12). Because $(d_n^2 + k^2 b^2/2)^{1/2} < \lambda_n(b) < d_n + b^2/4$ for every $n \ge 0$, we have the inclusions $\{n \ge 0 : d_n < T - b^2/4\} \subseteq \{n \ge 0 : \lambda_n(b) < T\} \subseteq \{n \ge 0 : d_n < (\max(0, T^2 - k^2 b^2/2))^{1/2}\}$ (`modeCountSandwich` in Lean 4), yielding (13). Finally, for any $T > d_n = \lambda_n(0)$, since $\lambda_n'(t) > 0$ for all $t > 0$ and $\lambda_n(t)^2 > d_n^2 + \frac{1}{2}k^2 t^2 \to \infty$ as $t \to \infty$, there is a unique $b_n(T) > 0$ with $\lambda_n(b_n(T)) = T$ (`uniqueLevelCrossing` in Lean 4). Moreover, if $m < n$ and $T > d_n$, then simplicity gives $\lambda_m(b_n(T)) < \lambda_n(b_n(T)) = T$, so monotonicity forces $b_n(T) < b_m(T)$. $\square$

Figure \ref{fig:counting} displays the Gegenbauer spectral ($M=140$) trapped-mode count step function with root-located jump sandwiched by (13) together with the asymmetric Liouville potential (14).

![Left: Gegenbauer spectral trapped-mode count $N(>0.36)$ at $k=1$ ($T \approx 7.716$, solid blue) dropping from $2$ to $1$ at the crossing $\lambda_1(b) = T$ ($b \approx 3.251$) inside the mode-count sandwich (13). Right: the Liouville effective potential $V_{\mathrm{eff}}(x) = k^2/p + b x + \frac{1}{4}b^2 p$ at $k=1$, illustrating the sign-indefinite odd tilt $b x$ removed by Lemma \ref{lem:flux}.\label{fig:counting}](figures/fig3_mode_count_and_potential.png){width=96%}

<!-- audio-description
Figure 3 shows two panels. The left panel plots the spectral step function N(>0.36) at k=1 against b from 0 to 5.2, remaining between the green dotted lower bound and orange dashed upper bound and dropping from 2 to 1 at the root-located crossing b near 3.251 where lambda_1(b) = T. The right panel plots the Liouville effective potential V_eff(x) on (-0.9, 0.9) for b=0, 1.5, and 3.5, showing the asymmetric dip for x<0 and rise for x>0.
-->

The staircase in Figure 3 confirms that trapped-mode drops occur only at isolated, strictly ordered thresholds $b_n(T)$. We verify both the formal core and quantitative checks in Section \ref{sec.checks}.

# Formal verification and numerical checks {#sec.checks}

## Lean 4 formalization {#sec.lean}

The directory `lean/` contains a standalone Lean 4 project on Mathlib v4.36.0 (`InternalWaves`) together with the compact 76-line statement file `lean/Challenge.lean`. All proofs in `lean/InternalWaves/Basic.lean` compile with zero `sorry` and pass `leanchecker` with only standard Lean axioms (`propext`, `Classical.choice`, `Quot.sound`) across all six theorems, while `lean/Challenge.lean` isolates the theorem signatures cleanly with statement-only `sorry` stubs verified against `InternalWaves.Basic`:

- `localFlux`: exact ring cancellation in the weighted flux derivative (17).
- `modeSlope`: deduction of $2\lambda\lambda' = bE$ and the two-sided slope bounds (8) from Hellmann-Feynman (15) and integrated flux balance.
- `modeSandwich`: global differential-inequality integration from $0$ to $b$ yielding $\lambda_n(0)^2 + \frac{1}{2}k^2 b^2 < \lambda_n(b)^2$ and $\lambda_n(b) < \lambda_n(0) + \frac{b^2}{4}$.
- `frequencySandwich`: algebraic conversion from (9) to the four-term normalized frequency chain (10).
- `modeCountSandwich`: finite-truncation cardinality inclusion bounds behind (13).
- `uniqueLevelCrossing`: existence and uniqueness of the crossing $b_n(T) > 0$ for every level $T > \lambda_n(0)$.

The spectral properties proved in Section \ref{sec.proofs} (simplicity, real-analyticity, energy inequalities, and asymptotic flux vanishing) supply the differentiability and energy hypotheses used when applying these conditional Lean theorems to the Sturm-Liouville eigenbranches (where the even-reflection domain $b \in \mathbb{R}$ agrees with $b > 0$).

## Transcendental-free C99 and independent spectral checks {#sec.numerics}

Two independent computational suites in `code/` cross-check finite parameter instances and archive outputs in `results/`:

1. **Transcendental-free IEEE-754 interval certifier (`code/pycnocline_cert.c`, `code/run_cert.sh`):** Uses pure C99 directed-rounding arithmetic (`fesetround` from `-lm`, `strtod`, `%a` binary64 hex printing, bisection `iv_sqrt`, zero `libm` transcendental or hardware `sqrt` calls, `-ffp-contract=off -mno-fma`, `FMA=0`) compiled identically under GCC 13.3 and GCC 15.2 across `-O0`, `-O2`, and `UBSan`. It verifies interval containment (`0 in diff`) of the `localFlux` identity across 2,400 grid points, checks conditional slope-bound consistency (`modeSlope`) across 1,500 points given integrated flux balance, certifies 64 `M=32` exact Gegenbauer Galerkin $LDL^T$ inertia enclosures of finite-matrix eigenvalues, checks large-$k$ analytic envelope sharpness up to $k=10^4$, checks mutual consistency of the 288 outer mode-count formulas including ties $T = d_n$, and runs paired sabotage controls (`1` baseline pass, `4` falsified mutants rejected). Without a truncation-error bound, the finite $M=32$ enclosures corroborate the truncated Galerkin matrices rather than replacing the continuum proof of Theorem \ref{thm:sandwich}.
2. **Symbolic, Gegenbauer spectral, and `RK5(4)` ODE verification (`code/verify_pycnocline.py`):** Confirms zero symbolic residuals in SymPy (including direct $y$-differentiation of (16)), checks spectral convergence ($M=140$ vs $M=160$ max diff $1.42 \times 10^{-14}$ at $(k,b)=(1,2)$ and $6.82 \times 10^{-13}$ globally across all 49 $(k,b)$ pairs) across 294 $(k, b, n)$ combinations, verifies Hellmann-Feynman slopes against finite differences (max mixed diff $7.22 \times 10^{-8}$, max relative diff $7.68 \times 10^{-6}$), checks 33 computed mode-count thresholds against Theorem \ref{thm:counting}, and cross-checks 18 Gegenbauer eigenvalues across 6 $(k, b)$ pairs against independent adaptive Dormand-Prince `RK5(4)` ODE shooting (`rtol=1e-12, atol=1e-14`) with maximum discrepancy $5.01 \times 10^{-13}$.

Table \ref{tab:checks} summarizes the parameter grids, certified margins, and ODE cross-check discrepancies across both suites.

```{=latex}
\needspace{12\baselineskip}
```

| Check suite | Scope verified | Quantitative summary |
|:---|:---|:---|
| C99 `localFlux` / `modeSlope` | 2,400 flux + 1,500 slope cases | max res. $1.67\times 10^{-10}$; margins $>3.41\times 10^{-5}$ |
| C99 $M=32$ $LDL^T$ / envelopes | 64 matrix boxes; $k \le 10^4$ | $-O0 = -O2$, UBSan, `FMA=0` |
| C99 paired sabotage (`--selftest`) | 1 baseline + 4 mutant perturbations | baseline pass; all 4 mutants rejected (`exit 1`) |
| Gegenbauer spectral ($M=140$) | 294 points ($k \in [0.02, 30]$, $b \in [0.01, 15]$) | sandwich margins $+1.61\times 10^{-7}$, $+4.22\times 10^{-7}$ |
| `RK5(4)` ODE shooting | 18 modes across 6 $(k, b)$ pairs | max discrepancy vs Gegenbauer $5.01 \times 10^{-13}$ |

: Summary of C99 directed-rounding interval certifications and independent spectral/ODE cross-checks archived in `results/`.\label{tab:checks}

Notice also a numerical caution uncovered during verification: coarse uniform central-difference grids (e.g., $\Delta y \approx 0.056$) underestimate kinetic energy on higher oscillations and produce spurious positive shifts $\Delta\omega_n > 0$ at small $b$ ($b = 0.05$, $k = 2$). Exact Gegenbauer matrix shifts at $b = 0.05$, $k = 2$ are strictly negative ($-3.24 \times 10^{-5}$, $-1.00 \times 10^{-5}$, and $-4.25 \times 10^{-6}$ for $n = 0, 1, 2$), in full agreement with Theorem \ref{thm:sandwich} and `RK5(4)` shooting.

# Concluding remarks {#sec.concluding}

The exponential-tanh pycnocline admits an exact weighted flux identity that cancels the asymmetric $b \tanh y$ drift term from the non-Boussinesq Sturm-Liouville operator, proving strict positivity of $2\lambda_n(b)\lambda_n'(b) = b E_n(b) \in (b k^2, b \lambda_n(b))$ for every mode $n \ge 0$, horizontal wavenumber $k > 0$, and stratification $b > 0$. This differential sandwich forces every normalized frequency $\omega_n(k, b)/N_0$ strictly below Groen's Boussinesq limit inside sharp two-sided bounds with optimal large-$k$ coefficients $1/2$ and $1/4$, encloses trapped-mode counts between explicit Boussinesq integer thresholds, and guarantees a unique monotone crossing of every level $T > d_n$.

# Code and data {#sec.code}

This archive contains the Lean 4 formalization in `lean/` (including `lean/Challenge.lean`), the C99 interval certifier and Python spectral/ODE verification scripts in `code/`, archived logs and checksums in `results/`, publication figures in `figures/`, and a companion non-specialist introduction in `intro/`. The code and data are archived at https://github.com/mik-tf/non-boussinesq-pycnocline-internal-waves (DOI: 10.5281/zenodo.25822521).

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to P. Groen, whose exact Boussinesq dispersion solution in *Internal waves in certain types of density distribution*, Nature **161** (1948), 92 [Gro48], is the starting point of the non-Boussinesq comparison established here.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

- **[Gro48]** P. Groen, *Internal waves in certain types of density distribution*, Nature **161** (1948), 92, doi:10.1038/161092a0.
- **[Kat95]** T. Kato, *Perturbation Theory for Linear Operators*, Classics in Mathematics, Springer, Berlin, 1995, doi:10.1007/978-3-642-66282-9.
- **[Lon65]** R. R. Long, *On the Boussinesq approximation and its role in the theory of internal waves*, Tellus **17** (1965), no. 1, pp. 46-52, doi:10.3402/tellusa.v17i1.9016.
- **[Sch22]** H. Schmid, *Computation of the eigenvalues for the angular and Coulomb spheroidal wave equation*, arXiv:2201.09506 (2022).
- **[Sch24]** H. Schmid, *On the eigenvalues of the spheroidal wave equation*, arXiv:2402.07133 (2024).
- **[Sut10]** B. R. Sutherland, *Internal Gravity Waves*, Cambridge University Press, Cambridge, 2010.
- **[Val17]** G. K. Vallis, *Atmospheric and Oceanic Fluid Dynamics: Fundamentals and Large-Scale Circulation*, 2nd ed., Cambridge University Press, Cambridge, 2017, doi:10.1017/9781107588417.
- **[Yih65]** C.-S. Yih, *Dynamics of Nonhomogeneous Fluids*, Macmillan, New York, 1965.
