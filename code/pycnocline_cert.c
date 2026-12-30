/*
 * Transcendental-free IEEE-754 directed-rounding interval certifier for
 * non-Boussinesq internal gravity waves in a smooth exponential-tanh pycnocline.
 *
 * Compiles with pure C99 (-std=c99 -ffp-contract=off -mno-fma -fno-builtin)
 * linking -lm solely for fesetround (zero libm transcendental or sqrt calls;
 * uses integer-indexed bisection iv_sqrt and binary64 arithmetic).
 *
 * Certifies:
 *   1. Interval containment (`0 in diff`) for the local flux-derivative cancellation (localFlux) over 2,400 grid points.
 *   2. Conditional interval consistency of weighted energy slope bounds (modeSlope) over 1,500 points given integrated flux balance.
 *   3. Pure-C99 interval bisection sqrt + symmetric LDL^T inertia on the exact
 *      M=32 Gegenbauer Galerkin matrix P_M H_M(b) P_M (including boundary term a_M^2)
 *      enclosing finite-matrix eigenvalues inside (sqrt(d_n^2 + k^2 b^2 / 2), d_n + b^2 / 4).
 *   4. Large-k analytic envelope bounds for both coefficients 1/2 and 1/4.
 *   5. Mutual consistency of outer mode-count formulas C(T - b^2/4) <= C(sqrt(max(0, T^2 - k^2 b^2/2)))
 *      over 288 cutoff and tie cases T = d_n.
 *   6. Paired sabotage self-tests (--selftest): 1 unsabotaged control + 4 mutants.
 */

#include <assert.h>
#include <fenv.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define GEN_M 32
#define MAX_MODES_CHECK 4

typedef struct {
    double lo;
    double hi;
} iv_t;

static volatile double g_sink = 0.0;

static double iv_neg_d(double x) {
    return -x;
}

static iv_t iv_pt(double x) {
    iv_t r;
    r.lo = x;
    r.hi = x;
    return r;
}

static iv_t iv_make(double lo, double hi) {
    iv_t r;
    r.lo = lo;
    r.hi = hi;
    return r;
}

static iv_t iv_from_dec(const char *s) {
    volatile double lo, hi;
    fesetround(FE_DOWNWARD);
    lo = strtod(s, NULL);
    fesetround(FE_UPWARD);
    hi = strtod(s, NULL);
    fesetround(FE_TONEAREST);
    return iv_make(lo, hi);
}

static iv_t iv_add(iv_t a, iv_t b) {
    volatile double alo = a.lo, ahi = a.hi, blo = b.lo, bhi = b.hi;
    volatile double lo, hi;
    fesetround(FE_DOWNWARD);
    lo = alo + blo;
    fesetround(FE_UPWARD);
    hi = ahi + bhi;
    fesetround(FE_TONEAREST);
    return iv_make(lo, hi);
}

static iv_t iv_sub(iv_t a, iv_t b) {
    volatile double alo = a.lo, ahi = a.hi, blo = b.lo, bhi = b.hi;
    volatile double lo, hi;
    fesetround(FE_DOWNWARD);
    lo = alo - bhi;
    fesetround(FE_UPWARD);
    hi = ahi - blo;
    fesetround(FE_TONEAREST);
    return iv_make(lo, hi);
}

static iv_t iv_neg(iv_t a) {
    return iv_make(iv_neg_d(a.hi), iv_neg_d(a.lo));
}

static double min4(double a, double b, double c, double d) {
    double m1 = a < b ? a : b;
    double m2 = c < d ? c : d;
    return m1 < m2 ? m1 : m2;
}

static double max4(double a, double b, double c, double d) {
    double m1 = a > b ? a : b;
    double m2 = c > d ? c : d;
    return m1 > m2 ? m1 : m2;
}

static iv_t iv_mul(iv_t a, iv_t b) {
    volatile double alo = a.lo, ahi = a.hi, blo = b.lo, bhi = b.hi;
    volatile double p1, p2, p3, p4, lo, hi;
    fesetround(FE_DOWNWARD);
    p1 = alo * blo;
    p2 = alo * bhi;
    p3 = ahi * blo;
    p4 = ahi * bhi;
    lo = min4(p1, p2, p3, p4);
    fesetround(FE_UPWARD);
    p1 = alo * blo;
    p2 = alo * bhi;
    p3 = ahi * blo;
    p4 = ahi * bhi;
    hi = max4(p1, p2, p3, p4);
    fesetround(FE_TONEAREST);
    return iv_make(lo, hi);
}

static iv_t iv_sq(iv_t a) {
    volatile double alo = a.lo, ahi = a.hi;
    volatile double p1, p2, lo, hi;
    if (alo >= 0.0) {
        fesetround(FE_DOWNWARD);
        lo = alo * alo;
        fesetround(FE_UPWARD);
        hi = ahi * ahi;
        fesetround(FE_TONEAREST);
        return iv_make(lo, hi);
    }
    if (ahi <= 0.0) {
        fesetround(FE_DOWNWARD);
        lo = ahi * ahi;
        fesetround(FE_UPWARD);
        hi = alo * alo;
        fesetround(FE_TONEAREST);
        return iv_make(lo, hi);
    }
    fesetround(FE_UPWARD);
    p1 = alo * alo;
    p2 = ahi * ahi;
    hi = p1 > p2 ? p1 : p2;
    fesetround(FE_TONEAREST);
    return iv_make(0.0, hi);
}

static iv_t iv_div(iv_t a, iv_t b) {
    volatile double alo = a.lo, ahi = a.hi, blo = b.lo, bhi = b.hi;
    volatile double q1, q2, q3, q4, lo, hi;
    if (blo <= 0.0 && bhi >= 0.0) {
        fprintf(stderr, "FATAL: division by interval containing 0\n");
        exit(2);
    }
    fesetround(FE_DOWNWARD);
    q1 = alo / blo;
    q2 = alo / bhi;
    q3 = ahi / blo;
    q4 = ahi / bhi;
    lo = min4(q1, q2, q3, q4);
    fesetround(FE_UPWARD);
    q1 = alo / blo;
    q2 = alo / bhi;
    q3 = ahi / blo;
    q4 = ahi / bhi;
    hi = max4(q1, q2, q3, q4);
    fesetround(FE_TONEAREST);
    return iv_make(lo, hi);
}

/* Interval square root by directed-rounding binary64 bisection */
static double sqrt_down(double x) {
    double lo = 0.0;
    double hi = x < 1.0 ? 1.0 : x;
    int iter;
    if (x <= 0.0) return 0.0;
    for (iter = 0; iter < 80; iter++) {
        volatile double mid = 0.5 * (lo + hi);
        volatile double sq;
        if (mid == lo || mid == hi) break;
        fesetround(FE_UPWARD);
        sq = mid * mid;
        fesetround(FE_TONEAREST);
        if (sq <= x) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return lo;
}

static double sqrt_up(double x) {
    double lo = 0.0;
    double hi = x < 1.0 ? 1.0 : x;
    int iter;
    if (x <= 0.0) return 0.0;
    for (iter = 0; iter < 80; iter++) {
        volatile double mid = 0.5 * (lo + hi);
        volatile double sq;
        if (mid == lo || mid == hi) break;
        fesetround(FE_DOWNWARD);
        sq = mid * mid;
        fesetround(FE_TONEAREST);
        if (sq >= x) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    return hi;
}

static iv_t iv_sqrt(iv_t a) {
    if (a.lo < 0.0) {
        fprintf(stderr, "FATAL: iv_sqrt of negative lower bound\n");
        exit(2);
    }
    return iv_make(sqrt_down(a.lo), sqrt_up(a.hi));
}

/* Rational sech^2(y) and tanh(y) enclosure from decimal binary64-interval x = tanh(y) */
static int check_local_flux(double sign_x_mutant, double *max_abs_res) {
    static const char *b_vals[6] = {"0.01", "0.05", "0.5", "1.0", "5.0", "15.0"};
    static const char *k_vals[5] = {"0.02", "0.5", "1.0", "10.0", "30.0"};
    static const char *x_vals[8] = {"-0.95", "-0.6", "-0.25", "-0.05", "0.05", "0.25", "0.6", "0.95"};
    static const char *uv_vals[5] = {"-1.7", "-0.4", "0.3", "1.1", "2.3"};
    int ib, ik, ix, iu, iv_i, count = 0;
    double worst = 0.0;

    for (ib = 0; ib < 6; ib++) {
        iv_t b = iv_from_dec(b_vals[ib]);
        for (ik = 0; ik < 5; ik++) {
            iv_t k = iv_from_dec(k_vals[ik]);
            iv_t q = iv_sq(k);
            for (ix = 0; ix < 8; ix++) {
                iv_t x = iv_from_dec(x_vals[ix]);
                iv_t p = iv_sub(iv_pt(1.0), iv_sq(x));
                iv_t r = iv_pt(1.375); /* representative positive rho > 0 */
                iv_t l = iv_add(iv_mul(k, iv_add(k, iv_pt(1.0))), iv_pt(0.125));
                for (iu = 0; iu < 5; iu++) {
                    iv_t u = iv_from_dec(uv_vals[iu]);
                    for (iv_i = 0; iv_i < 2; iv_i++) {
                        iv_t v = iv_from_dec(uv_vals[(iu + iv_i) % 5]);
                        iv_t a = iv_add(iv_mul(iv_mul(b, p), v),
                                        iv_mul(iv_sub(q, iv_mul(l, p)), u));
                        iv_t qlp = iv_sub(q, iv_mul(l, p));
                        iv_t term1 = iv_mul(iv_neg(iv_mul(iv_mul(b, p), r)),
                                            iv_sub(iv_mul(qlp, iv_sq(u)), iv_sq(v)));
                        iv_t term2 = iv_mul(r,
                            iv_sub(iv_add(iv_mul(iv_pt(2.0 * sign_x_mutant), iv_mul(iv_mul(l, x), iv_mul(p, iv_sq(u)))),
                                          iv_mul(iv_pt(2.0), iv_mul(qlp, iv_mul(u, v)))),
                                   iv_mul(iv_pt(2.0), iv_mul(v, a))));
                        iv_t lhs = iv_add(term1, term2);
                        iv_t rhs = iv_neg(iv_sub(iv_sub(iv_mul(iv_mul(b, r), iv_mul(p, iv_add(iv_sq(v), iv_mul(q, iv_sq(u))))),
                                                        iv_mul(iv_mul(b, l), iv_mul(r, iv_mul(iv_sq(p), iv_sq(u))))),
                                                 iv_mul(iv_pt(2.0), iv_mul(iv_mul(l, x), iv_mul(r, iv_mul(p, iv_sq(u)))))));
                        iv_t diff = iv_sub(lhs, rhs);
                        double mag = (-diff.lo > diff.hi) ? -diff.lo : diff.hi;
                        if (mag > worst) worst = mag;
                        if (diff.lo > 0.0 || diff.hi < 0.0) {
                            return 0;
                        }
                        count++;
                    }
                }
            }
        }
    }
    *max_abs_res = worst;
    return count == 2400;
}

static int check_mode_slope(double *min_lo_margin, double *min_hi_margin) {
    static const char *b_vals[5] = {"0.01", "0.1", "1.0", "5.0", "15.0"};
    static const char *k_vals[5] = {"0.02", "0.5", "1.0", "5.0", "20.0"};
    static const char *p_vals[6] = {"0.1", "0.25", "0.4", "0.55", "0.7", "0.85"};
    int ib, ik, ip, ie, count = 0;
    double min_lo = 1e30, min_hi = 1e30;

    for (ib = 0; ib < 5; ib++) {
        iv_t b = iv_from_dec(b_vals[ib]);
        for (ik = 0; ik < 5; ik++) {
            iv_t k = iv_from_dec(k_vals[ik]);
            iv_t q = iv_sq(k);
            iv_t l = iv_add(q, iv_add(k, iv_pt(0.5)));
            for (ie = 0; ie < 10; ie++) {
                double frac = 0.05 + 0.09 * ie;
                iv_t E = iv_add(q, iv_mul(iv_pt(frac), iv_sub(l, q)));
                for (ip = 0; ip < 6; ip++) {
                    iv_t P = iv_from_dec(p_vals[ip]);
                    /* Enforce hv: b*E - b*l*P - 2*l*X = 0 => X = b*(E - l*P)/(2*l) */
                    iv_t X = iv_div(iv_mul(b, iv_sub(E, iv_mul(l, P))), iv_mul(iv_pt(2.0), l));
                    iv_t D = iv_add(X, iv_div(iv_mul(b, P), iv_pt(2.0)));
                    iv_t lhs = iv_mul(iv_mul(iv_pt(2.0), l), D);
                    iv_t rhs = iv_mul(b, E);
                    iv_t res = iv_sub(lhs, rhs);
                    iv_t lo_gap = iv_sub(lhs, iv_mul(b, q));
                    iv_t hi_gap = iv_sub(iv_div(b, iv_pt(2.0)), D);
                    if (res.lo > 0.0 || res.hi < 0.0) return 0;
                    if (lo_gap.lo <= 0.0 || hi_gap.lo <= 0.0) return 0;
                    if (lo_gap.lo < min_lo) min_lo = lo_gap.lo;
                    if (hi_gap.lo < min_hi) min_hi = hi_gap.lo;
                    count++;
                }
            }
        }
    }
    *min_lo_margin = min_lo;
    *min_hi_margin = min_hi;
    return count == 1500;
}

/* Build M x M Gegenbauer Galerkin matrix H = diag(d_n) + b X + (b^2/4)(I - X^2)
 * and count eigenvalues strictly below tau using interval LDL^T Sylvester inertia.
 * Returns: -1 if an interval pivot straddles 0 (inconclusive), else count of negative pivots. */
static int gegenbauer_inertia(iv_t k, iv_t b, double tau) {
    iv_t H[GEN_M][GEN_M];
    iv_t X[GEN_M][GEN_M];
    iv_t L[GEN_M][GEN_M];
    iv_t D[GEN_M];
    int i, j, m, neg_cnt = 0;
    iv_t b2q = iv_div(iv_sq(b), iv_pt(4.0));
    iv_t Mf = iv_pt((double)GEN_M);
    iv_t Mpk = iv_add(Mf, k);
    iv_t aM2 = iv_div(iv_mul(Mf, iv_add(Mf, iv_mul(iv_pt(2.0), k))),
                      iv_sub(iv_mul(iv_pt(4.0), iv_sq(Mpk)), iv_pt(1.0)));

    for (i = 0; i < GEN_M; i++) {
        for (j = 0; j < GEN_M; j++) {
            X[i][j] = iv_pt(0.0);
            H[i][j] = iv_pt(0.0);
            L[i][j] = iv_pt(0.0);
        }
    }
    for (j = 1; j < GEN_M; j++) {
        iv_t jf = iv_pt((double)j);
        iv_t jpk = iv_add(jf, k);
        iv_t num = iv_mul(jf, iv_add(jf, iv_mul(iv_pt(2.0), k)));
        iv_t den = iv_sub(iv_mul(iv_pt(4.0), iv_sq(jpk)), iv_pt(1.0));
        iv_t off = iv_sqrt(iv_div(num, den));
        X[j - 1][j] = off;
        X[j][j - 1] = off;
    }
    for (i = 0; i < GEN_M; i++) {
        iv_t ipk = iv_add(iv_pt((double)i), k);
        iv_t d_i = iv_mul(ipk, iv_add(ipk, iv_pt(1.0)));
        for (j = 0; j < GEN_M; j++) {
            iv_t x2_ij = iv_pt(0.0);
            for (m = 0; m < GEN_M; m++) {
                if ((m == i - 1 || m == i + 1) && (m == j - 1 || m == j + 1)) {
                    x2_ij = iv_add(x2_ij, iv_mul(X[i][m], X[m][j]));
                }
            }
            if (i == GEN_M - 1 && j == GEN_M - 1) {
                x2_ij = iv_add(x2_ij, aM2);
            }
            iv_t imx2 = (i == j) ? iv_sub(iv_pt(1.0), x2_ij) : iv_neg(x2_ij);
            iv_t h_ij = iv_add(iv_mul(b, X[i][j]), iv_mul(b2q, imx2));
            if (i == j) {
                h_ij = iv_sub(iv_add(d_i, h_ij), iv_pt(tau));
            }
            H[i][j] = h_ij;
        }
    }
    for (i = 0; i < GEN_M; i++) {
        iv_t sum = H[i][i];
        int k_idx;
        for (k_idx = 0; k_idx < i; k_idx++) {
            sum = iv_sub(sum, iv_mul(iv_sq(L[i][k_idx]), D[k_idx]));
        }
        D[i] = sum;
        if (D[i].lo <= 0.0 && D[i].hi >= 0.0) {
            return -1;
        }
        if (D[i].hi < 0.0) {
            neg_cnt++;
        }
        L[i][i] = iv_pt(1.0);
        for (j = i + 1; j < GEN_M; j++) {
            iv_t s2 = H[j][i];
            for (k_idx = 0; k_idx < i; k_idx++) {
                s2 = iv_sub(s2, iv_mul(iv_mul(L[j][k_idx], L[i][k_idx]), D[k_idx]));
            }
            L[j][i] = iv_div(s2, D[i]);
        }
    }
    return neg_cnt;
}

static int check_galerkin_sandwich(double c_lo, double c_hi, double tau_shift) {
    static const char *k_vals[4] = {"0.5", "1.0", "2.0", "10.0"};
    static const char *b_vals[4] = {"0.25", "1.0", "2.0", "4.0"};
    int ik, ib, n;
    for (ik = 0; ik < 4; ik++) {
        iv_t k = iv_from_dec(k_vals[ik]);
        for (ib = 0; ib < 4; ib++) {
            iv_t b = iv_from_dec(b_vals[ib]);
            for (n = 0; n < MAX_MODES_CHECK; n++) {
                iv_t npk = iv_add(iv_pt((double)n), k);
                iv_t d_n = iv_mul(npk, iv_add(npk, iv_pt(1.0)));
                iv_t lo_rad = iv_sqrt(iv_add(iv_sq(d_n), iv_mul(iv_pt(c_lo), iv_mul(iv_sq(k), iv_sq(b)))));
                iv_t hi_val = iv_add(d_n, iv_mul(iv_pt(c_hi), iv_sq(b)));
                double tau_lo = lo_rad.hi + tau_shift;
                double tau_hi = hi_val.lo;
                int c_below_lo = gegenbauer_inertia(k, b, tau_lo);
                int c_below_hi = gegenbauer_inertia(k, b, tau_hi);
                if (c_below_lo < 0 || c_below_hi < 0) return 0;
                if (c_below_lo > n) return 0;
                if (c_below_hi < n + 1) return 0;
            }
        }
    }
    return 1;
}

static int check_large_k_sharpness(double *min_lo_rat, double *max_hi_rat) {
    static const char *k_vals[4] = {"20.0", "100.0", "1000.0", "10000.0"};
    static const char *b_vals[3] = {"0.1", "2.0", "10.0"};
    int ik, ib, n;
    double lo_r = 1e30, hi_r = 0.0;
    for (ik = 0; ik < 4; ik++) {
        iv_t k = iv_from_dec(k_vals[ik]);
        for (ib = 0; ib < 3; ib++) {
            iv_t b = iv_from_dec(b_vals[ib]);
            iv_t b2 = iv_sq(b);
            for (n = 0; n <= 4; n++) {
                iv_t npk = iv_add(iv_pt((double)n), k);
                iv_t d_n = iv_mul(npk, iv_add(npk, iv_pt(1.0)));
                iv_t lo_ev = iv_sqrt(iv_add(iv_sq(d_n), iv_mul(iv_pt(0.5), iv_mul(iv_sq(k), b2))));
                iv_t hi_ev = iv_add(d_n, iv_mul(iv_pt(0.25), b2));
                iv_t lo_inc = iv_div(iv_sub(lo_ev, d_n), b2);
                iv_t hi_inc2 = iv_div(iv_sub(iv_sq(hi_ev), iv_sq(d_n)), iv_mul(iv_sq(k), b2));
                if (lo_inc.hi >= 0.25 || hi_inc2.lo <= 0.5) return 0;
                if (ik == 3) {
                    if (lo_inc.lo < lo_r) lo_r = lo_inc.lo;
                    if (hi_inc2.hi > hi_r) hi_r = hi_inc2.hi;
                }
            }
        }
    }
    *min_lo_rat = lo_r;
    *max_hi_rat = hi_r;
    return lo_r > 0.249 && hi_r < 0.501;
}

static int c_count(double k, double z) {
    int n = 0;
    if (z <= 0.0) return 0;
    while ((k + (double)n) * (k + (double)n + 1.0) < z) {
        n++;
        if (n > 10000) break;
    }
    return n;
}

static int check_mode_count_grid(void) {
    static const double ks[4] = {0.5, 1.0, 2.0, 5.0};
    static const double bs[4] = {0.05, 0.5, 1.0, 3.0};
    int ik, ib, it, checks = 0;
    for (ik = 0; ik < 4; ik++) {
        double k = ks[ik];
        for (ib = 0; ib < 4; ib++) {
            double b = bs[ib];
            for (it = 0; it < 6; it++) {
                double d_n = (k + it) * (k + it + 1.0);
                double Ts[3];
                int m;
                Ts[0] = d_n;
                Ts[1] = d_n + 0.125 * b * b;
                Ts[2] = d_n + 0.5 * b * b;
                for (m = 0; m < 3; m++) {
                    double T = Ts[m];
                    int lo_c = c_count(k, T - 0.25 * b * b);
                    double rad2 = T * T - 0.5 * k * k * b * b;
                    int hi_c = rad2 <= 0.0 ? 0 : c_count(k, sqrt_up(rad2));
                    if (lo_c > hi_c) return 0;
                    checks++;
                }
            }
        }
    }
    return checks == 288;
}

static int run_all(double sign_x_mutant, double c_lo, double c_hi, double tau_shift, int quiet) {
    double max_flux_res = 0.0, slope_lo = 0.0, slope_hi = 0.0;
    double large_k_lo = 0.0, large_k_hi = 0.0;
    if (!check_local_flux(sign_x_mutant, &max_flux_res)) {
        if (!quiet) printf("FAIL localFlux\n");
        return 1;
    }
    if (!check_mode_slope(&slope_lo, &slope_hi)) {
        if (!quiet) printf("FAIL modeSlope\n");
        return 1;
    }
    if (!check_galerkin_sandwich(c_lo, c_hi, tau_shift)) {
        if (!quiet) printf("FAIL galerkin_sandwich\n");
        return 1;
    }
    if (!check_large_k_sharpness(&large_k_lo, &large_k_hi)) {
        if (!quiet) printf("FAIL large_k_sharpness\n");
        return 1;
    }
    if (!check_mode_count_grid()) {
        if (!quiet) printf("FAIL mode_count_grid\n");
        return 1;
    }
    if (!quiet) {
        printf("localFlux: 2400 cases PASS, max_abs_residual=%a (%.3e)\n", max_flux_res, max_flux_res);
        printf("modeSlope: 1500 cases PASS, min_lo_margin=%a (%.6e), min_hi_margin=%a (%.6e)\n",
               slope_lo, slope_lo, slope_hi, slope_hi);
        printf("galerkin_LDL_inertia (M=%d): 64 finite-matrix cases PASS, modes n=0..%d enclosed in (sqrt(d_n^2+k^2 b^2/2), d_n+b^2/4)\n",
               GEN_M, MAX_MODES_CHECK - 1);
        printf("large_k_envelope_bounds (k=10000): min_lo_inc=%a (%.9f), max_hi_inc2=%a (%.9f)\n",
               large_k_lo, large_k_lo, large_k_hi, large_k_hi);
        printf("mode_count_consistency: 288 cutoff/tie cases PASS\n");
        printf("ALL_CERTIFIED_PASS\n");
    }
    return 0;
}

static int run_selftest(void) {
    int rc_control, rc_mut1, rc_mut2, rc_mut3, rc_mut4;
    printf("=== Paired Sabotage Self-Test ===\n");
    /* Unsabotaged baseline control must pass */
    rc_control = run_all(1.0, 0.5, 0.25, 0.0, 1);
    assert(rc_control == 0);
    if (rc_control != 0) {
        printf("FAIL control_baseline unexpectedly failed\n");
        return 1;
    }
    printf("control_baseline: PASS (exit=0)\n");

    /* Sabotage mutant 1: tighten lower sandwich coefficient 0.5 -> 0.60 (falsifies lower bound) */
    rc_mut1 = run_all(1.0, 0.60, 0.25, 0.0, 1);
    assert(rc_mut1 != 0);
    if (rc_mut1 == 0) {
        printf("FAIL mutant_coeff_half was not rejected\n");
        return 1;
    }
    printf("mutant_coeff_half (0.5->0.60): REJECTED (exit=%d)\n", rc_mut1);

    /* Sabotage mutant 2: tighten upper sandwich coefficient 0.25 -> 0.18 (falsifies upper bound) */
    rc_mut2 = run_all(1.0, 0.5, 0.18, 0.0, 1);
    assert(rc_mut2 != 0);
    if (rc_mut2 == 0) {
        printf("FAIL mutant_coeff_quarter was not rejected\n");
        return 1;
    }
    printf("mutant_coeff_quarter (0.25->0.18): REJECTED (exit=%d)\n", rc_mut2);

    /* Sabotage mutant 3: flip sign of odd 2*lambda*x term in localFlux */
    rc_mut3 = run_all(-1.0, 0.5, 0.25, 0.0, 1);
    assert(rc_mut3 != 0);
    if (rc_mut3 == 0) {
        printf("FAIL mutant_flux_sign was not rejected\n");
        return 1;
    }
    printf("mutant_flux_sign (+2lx->-2lx): REJECTED (exit=%d)\n", rc_mut3);

    /* Sabotage mutant 4: shift lower cutoff tau above actual eigenvalue */
    rc_mut4 = run_all(1.0, 0.5, 0.25, 5.0, 1);
    assert(rc_mut4 != 0);
    if (rc_mut4 == 0) {
        printf("FAIL mutant_inertia_shift was not rejected\n");
        return 1;
    }
    printf("mutant_inertia_shift (tau+5.0): REJECTED (exit=%d)\n", rc_mut4);

    printf("SELFTEST_PASS: 1 control PASS, 4 sabotaged mutants REJECTED\n");
    return 0;
}

int main(int argc, char **argv) {
    if (argc > 1 && strcmp(argv[1], "--selftest") == 0) {
        return run_selftest();
    }
    return run_all(1.0, 0.5, 0.25, 0.0, 0);
}
