"""
Independent symbolic, Gegenbauer spectral (M=140, 160), and Dormand-Prince RK5(4) ODE shooting
verification for non-Boussinesq internal gravity waves in an exponential-tanh
pycnocline rho(y) = rho_0 exp(-b tanh y).
"""
import math
import numpy as np
import sympy as sp


def verify_sympy():
    print("=== 1. SymPy Symbolic Verification ===")
    r, b, p, x, u, v, a, l, q = sp.symbols("r b p x u v a l q", real=True)
    lhs = (
        (-b * p * r) * ((q - l * p) * u**2 - v**2)
        + r * (2 * l * x * p * u**2 + 2 * (q - l * p) * u * v - 2 * v * (b * p * v + (q - l * p) * u))
    )
    rhs = -(b * r * p * (v**2 + q * u**2) - b * l * r * p**2 * u**2 - 2 * l * x * r * p * u**2)
    diff_flux = sp.simplify(lhs - rhs)
    assert diff_flux == 0, f"localFlux mismatch: {diff_flux}"
    print("localFlux symbolic residual:", diff_flux)

    # Also verify directly in y via differential calculus:
    # Let psi(y), rho(y) = exp(-b*tanh(y)), p(y) = sech(y)^2, x(y) = tanh(y).
    y_sym = sp.Symbol("y", real=True)
    b_sym, k_sym, l_sym = sp.symbols("b k l", positive=True)
    psi = sp.Function("psi")(y_sym)
    rho = sp.exp(-b_sym * sp.tanh(y_sym))
    p_y = sp.sech(y_sym) ** 2
    x_y = sp.tanh(y_sym)
    flux = rho * ((k_sym**2 - l_sym * p_y) * psi**2 - sp.diff(psi, y_sym) ** 2)
    d_flux = sp.diff(flux, y_sym)
    # Substitute ODE: -(rho*psi')' + k^2*rho*psi = l*rho*p*psi
    # => psi'' = b*p*psi' + (k^2 - l*p)*psi
    psi_2 = sp.diff(psi, y_sym, 2)
    sub_expr = d_flux.subs(psi_2, b_sym * p_y * sp.diff(psi, y_sym) + (k_sym**2 - l_sym * p_y) * psi)
    expected_rhs = -(
        b_sym * rho * p_y * (sp.diff(psi, y_sym) ** 2 + k_sym**2 * psi**2)
        - b_sym * l_sym * rho * p_y**2 * psi**2
        - 2 * l_sym * x_y * rho * p_y * psi**2
    )
    diff_ode = sp.simplify(sp.trigsimp(sub_expr - expected_rhs))
    assert diff_ode == 0, f"ODE calculus residual: {diff_ode}"
    print("ODE flux calculus residual:", diff_ode)

    # Liouville transformation: phi = sqrt(rho)*psi, x = tanh(y)
    E_s, X_s, P_s = sp.symbols("E X P", real=True)
    D_s = X_s + b_sym * P_s / 2
    slope_res = sp.simplify(2 * l_sym * D_s - b_sym * E_s - (-(b_sym * E_s - b_sym * l_sym * P_s - 2 * l_sym * X_s)))
    assert slope_res == 0, f"modeSlope mismatch: {slope_res}"
    print("modeSlope symbolic residual:", slope_res)


def gegenbauer_eigs(k, b_val, M=140, n_modes=8):
    j = np.arange(1, M, dtype=float)
    off = np.sqrt(j * (j + 2.0 * k) / (4.0 * (j + k) ** 2 - 1.0))
    X = np.diag(off, 1) + np.diag(off, -1)
    PX2P = X @ X
    a_M_sq = M * (M + 2.0 * k) / (4.0 * (M + k) ** 2 - 1.0)
    PX2P[-1, -1] += a_M_sq
    I_minus_PX2P = np.eye(M) - PX2P
    d_n = np.array([(k + n) * (k + n + 1.0) for n in range(M)])
    H = np.diag(d_n) + b_val * X + 0.25 * (b_val**2) * I_minus_PX2P
    vals, vecs = np.linalg.eigh(H)
    return vals[:n_modes], vecs[:, :n_modes], X, I_minus_PX2P, d_n[:n_modes]


def verify_spectral_matrix():
    print("\n=== 2. Gegenbauer Spectral Matrix Verification (M=140 vs M=160) ===")
    v120, _, _, _, _ = gegenbauer_eigs(1.0, 2.0, M=120, n_modes=6)
    v140, _, _, _, _ = gegenbauer_eigs(1.0, 2.0, M=140, n_modes=6)
    v160, _, _, _, _ = gegenbauer_eigs(1.0, 2.0, M=160, n_modes=6)
    conv_140_160 = float(np.max(np.abs(v140 - v160)))
    print(f"Convergence M=120 vs 160 (k=1, b=2, n=0..5): {np.max(np.abs(v120 - v160)):.3e}")
    print(f"Convergence M=140 vs 160 (k=1, b=2, n=0..5): {conv_140_160:.3e}")
    assert conv_140_160 < 1e-12

    worst_lower = 1e9
    worst_upper = 1e9
    worst_slope_lo = 1e9
    worst_slope_hi = 1e9
    worst_hf_mixed = 0.0
    worst_hf_rel = 0.0
    worst_grid_conv = 0.0
    total_points = 0

    ks = [0.02, 0.1, 0.5, 1.0, 2.0, 10.0, 30.0]
    bs = [0.01, 0.05, 0.5, 1.0, 2.0, 5.0, 15.0]
    for k in ks:
        v0, _, _, _, d0 = gegenbauer_eigs(k, 0.0, M=140, n_modes=6)
        assert np.max(np.abs(v0 - d0)) < 1e-12
        for b_val in bs:
            vals, vecs, X, I_minus_PX2P, d0 = gegenbauer_eigs(k, b_val, M=140, n_modes=6)
            vals_160, _, _, _, _ = gegenbauer_eigs(k, b_val, M=160, n_modes=6)
            worst_grid_conv = max(worst_grid_conv, float(np.max(np.abs(vals - vals_160))))
            # Direct Hellmann-Feynman derivative: lam'(b) = v^T (X + (b/2) P_M(I - X^2)P_M) v
            dH = X + 0.5 * b_val * I_minus_PX2P
            dlam_hf = np.array([float(vecs[:, i].T @ dH @ vecs[:, i]) for i in range(6)])
            eps = 1e-5
            vp, _, _, _, _ = gegenbauer_eigs(k, b_val + eps, M=140, n_modes=6)
            vm, _, _, _, _ = gegenbauer_eigs(k, b_val - eps, M=140, n_modes=6)
            dlam_fd = (vp - vm) / (2.0 * eps)
            worst_hf_mixed = max(worst_hf_mixed, float(np.max(np.abs(dlam_hf - dlam_fd) / np.maximum(1.0, np.abs(dlam_hf)))))
            worst_hf_rel = max(worst_hf_rel, float(np.max(np.abs(dlam_hf - dlam_fd) / np.abs(dlam_hf))))

            lo_b = np.sqrt(d0**2 + 0.5 * k**2 * b_val**2)
            hi_b = d0 + 0.25 * b_val**2
            worst_lower = min(worst_lower, float(np.min(vals - lo_b)))
            worst_upper = min(worst_upper, float(np.min(hi_b - vals)))

            E_est = (2.0 * vals / b_val) * dlam_hf
            worst_slope_lo = min(worst_slope_lo, float(np.min(E_est - k**2)))
            worst_slope_hi = min(worst_slope_hi, float(np.min(vals - E_est)))

            # Verify frequency ordering
            om = k / np.sqrt(vals)
            om_lo = k / np.sqrt(hi_b)
            om_hi = k / (d0**2 + 0.5 * k**2 * b_val**2) ** 0.25
            om_groen = k / np.sqrt(d0)
            assert np.all(om_lo < om) and np.all(om < om_hi) and np.all(om_hi < om_groen)
            total_points += 6

    print(f"Total (k, b, n) modes verified: {total_points}")
    print(f"Global grid max|lam_140 - lam_160| across 49 pairs   : {worst_grid_conv:.3e}")
    print(f"Sandwich lower margin min(lam - sqrt(d^2+k^2*b^2/2)): {worst_lower:+.6e}")
    print(f"Sandwich upper margin min(d + b^2/4 - lam)         : {worst_upper:+.6e}")
    print(f"Slope lower margin min(2*lam*lam'/b - k^2)         : {worst_slope_lo:+.6e}")
    print(f"Slope upper margin min(lam - 2*lam*lam'/b)         : {worst_slope_hi:+.6e}")
    print(f"Hellmann-Feynman vs FD max(|d| / max(1,|lam'|))    : {worst_hf_mixed:.3e}")
    print(f"Hellmann-Feynman vs FD max(|d| / |lam'|)           : {worst_hf_rel:.3e}")
    assert worst_lower > 0 and worst_upper > 0
    assert worst_slope_lo > 0 and worst_slope_hi > 0
    assert worst_hf_mixed < 1e-6
    assert worst_hf_rel < 1e-5

    print("\nFrequency shifts omega_n/N0 - omega_n^Groen/N0 at b=0.05:")
    for k in [0.5, 1.0, 2.0]:
        vals, _, _, _, d0 = gegenbauer_eigs(k, 0.05, M=140, n_modes=3)
        shifts = k / np.sqrt(vals) - k / np.sqrt(d0)
        assert np.all(shifts < 0.0)
        print(f"  k={k:3.1f}: {np.array2string(shifts, precision=6, separator=', ')}")

    print("\nLarge-k sharpness check (b=2.0, n=0,1):")
    for k in [5.0, 20.0, 50.0, 100.0, 200.0]:
        vals, _, _, _, d0 = gegenbauer_eigs(k, 2.0, M=140, n_modes=2)
        inc = (vals - d0) / (2.0**2)
        inc2 = (vals**2 - d0**2) / (k**2 * 2.0**2)
        print(f"  k={k:5.1f}: (lam-d)/b^2={np.round(inc, 7)}, (lam^2-d^2)/(k^2*b^2)={np.round(inc2, 7)}")
        assert np.all(inc < 0.25) and np.all(inc2 > 0.5)


def C_count(k, z):
    if z <= 0.0:
        return 0
    return max(0, int(math.ceil(math.sqrt(z + 0.25) - 0.5 - k)))


def verify_mode_count_and_crossings():
    print("\n=== 3. Mode-Count Sandwich & Ordered Crossings ===")
    for k, b_val in [(1.0, 1.0), (0.5, 2.0), (2.0, 1.5)]:
        vals, _, _, _, _ = gegenbauer_eigs(k, b_val, M=140, n_modes=12)
        d0 = np.array([(k + n) * (k + n + 1.0) for n in range(10)])
        Ts = sorted(set(list(d0[:5]) + [d0[i] + 0.2 * b_val**2 for i in range(5)] + [d0[0] - 0.1]))
        for T in Ts:
            if T <= 0:
                continue
            exact_cnt = int(np.sum(vals < T))
            lo_c = C_count(k, T - 0.25 * b_val**2)
            hi_c = C_count(k, math.sqrt(max(0.0, T**2 - 0.5 * k**2 * b_val**2)))
            assert lo_c <= exact_cnt <= hi_c, f"Mode-count mismatch at k={k}, b={b_val}, T={T}"
        print(f"  k={k}, b={b_val}: {len(Ts)} cutoffs (including exact ties T=d_n) PASS")

    # Verify strict monotone unique crossings for k=1.0, n=0,1,2
    b_grid = np.linspace(0.0, 6.0, 61)
    lams = np.array([gegenbauer_eigs(1.0, b_v, M=140, n_modes=3)[0] for b_v in b_grid])
    diffs = np.diff(lams, axis=0)
    assert np.all(diffs > 0.0)
    print(f"  Strict monotonicity verified on b in [0, 6] (min step diff = {np.min(diffs):.6e})")


def _dp5_shoot(k, b_val, lam, y0, y1, u_init, v_init, rtol=1e-12, atol=1e-14):
    """Adaptive Dormand-Prince RK5(4) integrator for u'' = b*p*u' + (k^2 - lam*p)*u."""
    c2, c3, c4, c5 = 0.2, 0.3, 0.8, 8.0 / 9.0
    a21 = 0.2
    a31, a32 = 3.0 / 40.0, 9.0 / 40.0
    a41, a42, a43 = 44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0
    a51, a52, a53, a54 = 19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0
    a61, a62, a63, a64, a65 = 9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0
    b1, b3, b4, b5, b6 = 35.0 / 384.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0
    e1, e3, e4, e5, e6, e7 = (
        71.0 / 57600.0, -71.0 / 16695.0, 71.0 / 1920.0, -17253.0 / 339200.0, 22.0 / 525.0, -1.0 / 40.0
    )

    def rhs(y, u, v):
        ch = math.cosh(y)
        p_val = 1.0 / (ch * ch)
        return v, b_val * p_val * v + (k * k - lam * p_val) * u

    y = y0
    u, v = u_init, v_init
    sign = 1.0 if y1 >= y0 else -1.0
    h = sign * 0.05
    while (y1 - y) * sign > 1e-15:
        if (y + h - y1) * sign > 0.0:
            h = y1 - y
        k1u, k1v = rhs(y, u, v)
        k2u, k2v = rhs(y + c2 * h, u + h * a21 * k1u, v + h * a21 * k1v)
        k3u, k3v = rhs(y + c3 * h, u + h * (a31 * k1u + a32 * k2u), v + h * (a31 * k1v + a32 * k2v))
        k4u, k4v = rhs(y + c4 * h, u + h * (a41 * k1u + a42 * k2u + a43 * k3u),
                       v + h * (a41 * k1v + a42 * k2v + a43 * k3v))
        k5u, k5v = rhs(y + c5 * h, u + h * (a51 * k1u + a52 * k2u + a53 * k3u + a54 * k4u),
                       v + h * (a51 * k1v + a52 * k2v + a53 * k3v + a54 * k4v))
        k6u, k6v = rhs(y + h, u + h * (a61 * k1u + a62 * k2u + a63 * k3u + a64 * k4u + a65 * k5u),
                       v + h * (a61 * k1v + a62 * k2v + a63 * k3v + a64 * k4v + a65 * k5v))
        un = u + h * (b1 * k1u + b3 * k3u + b4 * k4u + b5 * k5u + b6 * k6u)
        vn = v + h * (b1 * k1v + b3 * k3v + b4 * k4v + b5 * k5v + b6 * k6v)
        k7u, k7v = rhs(y + h, un, vn)
        eu = h * (e1 * k1u + e3 * k3u + e4 * k4u + e5 * k5u + e6 * k6u + e7 * k7u)
        ev = h * (e1 * k1v + e3 * k3v + e4 * k4v + e5 * k5v + e6 * k6v + e7 * k7v)
        sc_u = atol + rtol * max(abs(u), abs(un))
        sc_v = atol + rtol * max(abs(v), abs(vn))
        err = math.sqrt(0.5 * ((eu / sc_u) ** 2 + (ev / sc_v) ** 2))
        if err <= 1.0:
            y = y + h
            u, v = un, vn
        fac = 5.0 if err == 0.0 else min(5.0, max(0.2, 0.9 * (err ** -0.2)))
        h = sign * min(0.5, abs(h) * fac)
    return u, v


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


def shoot_w16_b3(k, b_val, lam, y_inf=14.0):
    uL, vL = _dp5_shoot(k, b_val, lam, -y_inf, 0.0, 1.0, k)
    uR, vR = _dp5_shoot(k, b_val, lam, y_inf, 0.0, 1.0, -k)
    return uL * vR - vL * uR


def verify_ode_shooting():
    print("\n=== 4. Independent RK5(4) ODE Shooting Cross-Check ===")
    max_all_diff = 0.0
    for k, b_val in [(1.0, 0.05), (2.0, 0.05), (1.0, 1.0), (1.0, 5.0), (0.5, 2.0), (2.0, 3.0)]:
        vals_g, _, _, _, _ = gegenbauer_eigs(k, b_val, M=140, n_modes=3)
        diffs = []
        for n in range(3):
            l_g = vals_g[n]
            l_s = _bisect_root(lambda l: shoot_w16_b3(k, b_val, l), l_g - 0.1, l_g + 0.1, tol=1e-13)
            diffs.append(abs(l_g - l_s))
        md = max(diffs)
        max_all_diff = max(max_all_diff, md)
        assert md < 1e-11, f"Shooting discrepancy {md} at k={k}, b={b_val}"
        print(f"  k={k}, b={b_val}: lam={np.round(vals_g, 8)}, max|Gegenbauer-RK5(4)|={md:.2e}")
    print(f"Max shooting vs spectral discrepancy: {max_all_diff:.2e}")


if __name__ == "__main__":
    verify_sympy()
    verify_spectral_matrix()
    verify_mode_count_and_crossings()
    verify_ode_shooting()
    print("\nALL_PYTHON_VERIFICATION_PASS")
