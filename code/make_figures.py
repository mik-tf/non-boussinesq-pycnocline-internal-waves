"""Generate publication-quality PDF and PNG figures for the paper into ../figures."""
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def _bisect_root(fn, a, b, tol=1e-12):
    fa, fb = fn(a), fn(b)
    if fa * fb > 0:
        raise ValueError(f"Root not bracketed on [{a}, {b}]")
    for _ in range(80):
        m = 0.5 * (a + b)
        if b - a <= tol:
            return m
        fm = fn(m)
        if fa * fm <= 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return 0.5 * (a + b)

OUT = Path(__file__).resolve().parent.parent / "figures"
BLUE, ORANGE, GREEN, PURPLE, GREY = "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#555555"

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "font.size": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "pdf.fonttype": 42,
})


def gegenbauer_eigs(k, b_val, M=140, n_modes=8):
    j = np.arange(1, M, dtype=float)
    off = np.sqrt(j * (j + 2.0 * k) / (4.0 * (j + k) ** 2 - 1.0))
    X = np.diag(off, 1) + np.diag(off, -1)
    PX2P = X @ X
    a_M_sq = M * (M + 2.0 * k) / (4.0 * (M + k) ** 2 - 1.0)
    PX2P[-1, -1] += a_M_sq
    d_n = np.array([(k + n) * (k + n + 1.0) for n in range(M)])
    H = np.diag(d_n) + b_val * X + 0.25 * (b_val ** 2) * (np.eye(M) - PX2P)
    vals = np.linalg.eigvalsh(H)
    return vals[:n_modes], d_n[:n_modes]


def C_count(k, z):
    if z <= 0.0:
        return 0
    return max(0, int(math.ceil(math.sqrt(z + 0.25) - 0.5 - k)))


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        meta = {"CreationDate": None} if ext == "pdf" else None
        fig.savefig(OUT / f"{name}.{ext}", dpi=220, bbox_inches="tight", metadata=meta)
    plt.close(fig)


def fig_dispersion_sandwich():
    """Two-sided eigenvalue shift and normalized frequency sandwich for k=1."""
    k = 1.0
    b_grid = np.linspace(0.0, 5.0, 81)
    lam_mat = np.array([gegenbauer_eigs(k, b, M=140, n_modes=3)[0] for b in b_grid])
    d0 = np.array([(k + n) * (k + n + 1.0) for n in range(3)])

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.9, 2.95))

    # Left: shifted eigenvalues lam_n(b) - d_n vs upper bound b^2/4 and lower bounds
    ub = 0.25 * b_grid ** 2
    ax.plot(b_grid, ub, color="black", lw=1.4, ls="--", label=r"upper $b^2/4$")
    for n, col in ((0, BLUE), (1, ORANGE), (2, GREEN)):
        lb = np.sqrt(d0[n] ** 2 + 0.5 * k ** 2 * b_grid ** 2) - d0[n]
        ax.fill_between(b_grid, lb, ub, color=col, alpha=0.08, lw=0)
        ax.plot(b_grid, lam_mat[:, n] - d0[n], color=col, lw=1.4, label=rf"$n={n}$ spectral")
        ax.plot(b_grid, lb, color=col, lw=1.0, ls=":")
    ax.set(xlim=(0, 5), ylim=(0, 6.6), xlabel=r"stratification parameter $b$",
           ylabel=r"eigenvalue shift $\lambda_n(b) - d_n$")
    ax.legend(loc="upper left", fontsize=8.2)
    ax.text(0.18, 3.75, r"$d_0=2,\ d_1=6,\ d_2=12$", ha="left", va="center", fontsize=8.2, color=GREY)

    # Right: normalized frequency sandwich for fundamental mode n=0, k=1
    om_exact = k / np.sqrt(lam_mat[:, 0])
    om_lo = k / np.sqrt(d0[0] + 0.25 * b_grid ** 2)
    om_hi = k / (d0[0] ** 2 + 0.5 * k ** 2 * b_grid ** 2) ** 0.25
    om_groen = np.full_like(b_grid, k / np.sqrt(d0[0]))

    bx.fill_between(b_grid, om_lo, om_hi, color=BLUE, alpha=0.14, lw=0, label="sandwich band")
    bx.plot(b_grid, om_groen, color=GREY, lw=1.1, ls="-.", label=r"Groen $b=0$")
    bx.plot(b_grid, om_hi, color=ORANGE, lw=1.2, ls="--", label=r"upper $(d_0^2 + \frac{1}{2}k^2 b^2)^{-1/4}$")
    bx.plot(b_grid, om_exact, color=BLUE, lw=1.6, label=r"spectral $\omega_0/N_0$")
    bx.plot(b_grid, om_lo, color=GREEN, lw=1.2, ls=":", label=r"lower $(d_0 + b^2/4)^{-1/2}$")
    bx.set(xlim=(0, 5), ylim=(0.30, 0.76), xlabel=r"stratification parameter $b$",
           ylabel=r"normalized frequency $\omega_0(1, b)/N_0$")
    bx.legend(loc="lower left", fontsize=7.8)

    fig.tight_layout(w_pad=2.2)
    save(fig, "fig1_dispersion_sandwich")


def fig_large_k_sharpness():
    """Uniform sharpness of both coefficients 1/4 and 1/2 as k -> infinity (b=2)."""
    b_val = 2.0
    ks = np.logspace(0.0, 2.4, 36)
    vals = np.array([gegenbauer_eigs(k, b_val, M=140, n_modes=3)[0] for k in ks])
    d0 = np.array([[(k + n) * (k + n + 1.0) for n in range(3)] for k in ks])

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.9, 2.85))
    ax.axhline(0.25, color="black", lw=1.2, ls="--", label=r"upper limit $1/4$")
    bx.axhline(0.50, color="black", lw=1.2, ls="--", label=r"lower limit $1/2$")

    for n, col in ((0, BLUE), (1, ORANGE), (2, GREEN)):
        inc = (vals[:, n] - d0[:, n]) / (b_val ** 2)
        inc2 = (vals[:, n] ** 2 - d0[:, n] ** 2) / (ks ** 2 * b_val ** 2)
        ax.plot(ks, inc, color=col, lw=1.4, label=rf"$n={n}$")
        bx.plot(ks, inc2, color=col, lw=1.4, label=rf"$n={n}$")

    ax.set(xscale="log", xlim=(1, 250), ylim=(0.12, 0.27),
           xlabel=r"wavenumber $k$", ylabel=r"$(\lambda_n(b) - d_n)/b^2$")
    ax.legend(loc="lower right", fontsize=8.2)
    ax.text(2.0, 0.254, r"$1/4$", va="bottom", fontsize=8.5)

    bx.set(xscale="log", xlim=(1, 250), ylim=(0.45, 3.85),
           xlabel=r"wavenumber $k$", ylabel=r"$(\lambda_n(b)^2 - d_n^2)/(k^2 b^2)$")
    bx.legend(loc="upper right", fontsize=8.2)

    fig.tight_layout(w_pad=2.2)
    save(fig, "fig2_large_k_sharpness")


def fig_mode_count_and_potential():
    """Left: trapped-mode count sandwich N(>s) vs b. Right: Liouville potential V_eff(x)."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.9, 2.9))

    # Left: k=1, s=0.36 => T = 1 / 0.36^2 = 7.71605
    k = 1.0
    s = 0.36
    T = (k / s) ** 2
    b_cross = float(_bisect_root(lambda b: gegenbauer_eigs(k, b, M=140, n_modes=2)[0][1] - T, 3.0, 3.5))
    b_lo_jump1 = 2.0 * math.sqrt(T - 6.0)
    b_lo_jump0 = 2.0 * math.sqrt(T - 2.0)
    b_grid = np.array([0.0, b_lo_jump1, b_cross, b_lo_jump0, 5.2])
    # Exact right-continuous step counts verified at interior sample points (upper bound remains 2 on [0, 5.2])
    lo_cnt = np.array([2, 1, 1, 0, 0])
    exact_cnt = np.array([2, 2, 1, 1, 1])
    hi_cnt = np.array([2, 2, 2, 2, 2])
    for idx in range(len(b_grid) - 1):
        b_mid = 0.5 * (b_grid[idx] + b_grid[idx + 1])
        vals, _ = gegenbauer_eigs(k, b_mid, M=140, n_modes=8)
        assert int(np.sum(vals < T)) == exact_cnt[idx]
        assert C_count(k, T - 0.25 * b_mid ** 2) == lo_cnt[idx]
        assert C_count(k, math.sqrt(max(0.0, T ** 2 - 0.5 * k ** 2 * b_mid ** 2))) == hi_cnt[idx]

    ax.fill_between(b_grid, lo_cnt, hi_cnt, step="post", color=BLUE, alpha=0.14, lw=0, label="sandwich band")
    ax.step(b_grid, hi_cnt, where="post", color=ORANGE, lw=1.2, ls="--", label="upper bound")
    ax.step(b_grid, exact_cnt, where="post", color=BLUE, lw=1.6, label=r"spectral $N(>0.36)$")
    ax.step(b_grid, lo_cnt, where="post", color=GREEN, lw=1.2, ls=":", label="lower bound")
    ax.set(xlim=(0, 5.2), ylim=(-0.15, 2.35), yticks=[0, 1, 2],
           xlabel=r"stratification parameter $b$", ylabel=r"mode count $N(>0.36)$")
    ax.legend(loc="lower left", fontsize=8.0)
    ax.annotate(rf"$\lambda_1(b)=T$ ($b \approx {b_cross:.3f}$)", (b_cross, 1.5), (b_cross + 0.30, 1.82), fontsize=8.0,
                arrowprops={"arrowstyle": "->", "color": GREY, "lw": 0.8})

    # Right: Liouville potential V(x) = k^2/p + b*x + b^2*p/4 for k=1
    x = np.linspace(-0.88, 0.88, 400)
    p = 1.0 - x ** 2
    for b_val, col, ls in ((0.0, GREY, "-."), (1.5, BLUE, "-"), (3.5, ORANGE, "--")):
        V = 1.0 / p + b_val * x + 0.25 * b_val ** 2 * p
        bx.plot(x, V, color=col, lw=1.4, ls=ls, label=rf"$b={b_val:g}$")
    bx.set(xlim=(-0.9, 0.9), ylim=(0, 7.2), xlabel=r"$x = \tanh y$",
           ylabel=r"Liouville potential $V_{\mathrm{eff}}(x)$")
    bx.legend(loc="upper center", fontsize=8.2)
    bx.text(-0.82, 5.9, r"$b x < 0$ for $x < 0$", fontsize=8.0, color=GREY)

    fig.tight_layout(w_pad=2.2)
    save(fig, "fig3_mode_count_and_potential")


if __name__ == "__main__":
    fig_dispersion_sandwich()
    fig_large_k_sharpness()
    fig_mode_count_and_potential()
    print("wrote", ", ".join(sorted(p.name for p in OUT.glob("fig*"))))
