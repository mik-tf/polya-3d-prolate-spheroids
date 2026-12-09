/*
 * Pillar 4: Directed-Rounding C99 Compact Middle Certifier for 3D Prolate Spheroids
 *   Certifies N_D(lam; E_rho^pro) <= (2 / (9*pi)) * lam^{3/2}
 *   across ALL 27 vertical strips of [HF-1] covering rho in [0.020, 0.980]
 *   and lam in [9.86, lam_start(rho)], using:
 *     1. Exact 3D inclusion-scaling box monotonicity on [rho_2, rho_1] x [lam_a, lam_b]:
 *          E_rho^pro subset (rho_1 / rho_2)^{2/3} * E_{rho_1}^pro
 *          => N_D(lam; E_rho^pro) <= N_D((rho_1 / rho_2)^{4/3} * lam_b; E_{rho_1}^pro).
 *     2. Exact associated-Legendre symmetric tridiagonal angular operator H^{(m, p)}(c^2)
 *        with exact rank-1 Schur-complement tail lower bound D >= r_N(r_N + 1)*I
 *        and certified 2-sided IEEE-754 interval Sturm sequence (FE_UPWARD).
 *     3. Exact monotone piecewise-constant Prufer radial upper bound on mu in (0, mu_0]:
 *          - m >= 1: transformed v = sqrt(sinh mu)*R, Q_rad(mu) strictly increasing on (0, mu_0],
 *                    exact turning-point start theta(mu_*) = pi/2.
 *          - m = 0:  untransformed (sinh(mu)*R')' + sinh(mu)*(c^2 cosh^2(mu) - Lam)*R = 0,
 *                    exact J_0 Sturm-Picone comparison on [0, mu_1] + exact piecewise-constant
 *                    Sturm-Picone propagator on [mu_1, mu_0].
 *        Langer note: the oscillation-perturbation integrand used downstream (polya_3d_prolate_osc_cert.c, variable
 *        tau, integrand t1) dominates the exact Langer integrand in y = ln tanh(mu/2), so it is conservative: with
 *        w = e^{2 tau} - 1, d = g*b, the difference t1 - t1_exact equals
 *        d(w+1)(4 - 3d + d w) / (4 sqrt(w) (1 + b w)^{1/2} (1 + d w)^{3/2}) >= 0 (0 <= d <= 1).
 *     4. Compile strictly with:
 *          gcc -O2 -fopenmp -frounding-math -fno-fast-math -ffp-contract=off
 *        Verify FMA=0 via objdump, verify -O2 == -O0 bit-identical, and cross-check
 *        diff == 0 against independent 50-digit mpmath.iv!
 *     5. Delta band mode: `--delta <strip> <lam_floor> <lam_top> <out_json>` runs the same box
 *        descent on one strip but stops at lam_floor (the archived full-grid lam_max of that strip)
 *        instead of 9.86, certifying only [lam_floor, lam_top]. Used when the high-frequency
 *        certificate needs a strip to start above the archived lam_max; the combined record is
 *        results/polya_3d_prolate_compact_grid_delta.json (polya_3d_prolate_compact_grid_delta_combine.py).
 */

#pragma STDC FENV_ACCESS ON

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Certified IEEE-754 bounds on pi */
static const double PI_LO = 3.141592653589793115997963468544185161590576171875; /* <= pi */
static const double PI_UP = 3.141592653589793560087173318606801331043243408203; /* >= pi */

/* All arithmetic helpers assume FE_UPWARD is active unless switching briefly to FE_TONEAREST for libm/IO */
static inline double up_add(double a, double b) { return a + b; }
static inline double dn_add(double a, double b) { return -((-a) + (-b)); }
static inline double up_sub(double a, double b) { return a - b; }
static inline double dn_sub(double a, double b) { return -(b - a); }
static inline double up_mul(double a, double b) { return a * b; }
static inline double dn_mul(double a, double b) { return -((-a) * b); }
static inline double up_div(double a, double b) { return a / b; }           /* b > 0 */
static inline double dn_div(double a, double b) { return -((-a) / b); }     /* b > 0 */

/* Self-verifying sqrt bounds (zero trust in libm rounding mode) */
static inline double up_sqrt(double a) {
    if (a <= 0.0) return 0.0;
    double s = sqrt(a);
    while (dn_mul(s, s) < a) s = nextafter(s, INFINITY);
    return s;
}

static inline double dn_sqrt(double a) {
    if (a <= 0.0) return 0.0;
    double s = sqrt(a);
    while (s > 0.0 && up_mul(s, s) > a) s = nextafter(s, 0.0);
    return s;
}

/* Self-verifying pow(x, 4/3) upper bound: returns g >= x^{4/3} certified via g^3 >= x^4 */
static inline double up_pow_4_3(double x_hi) {
    fesetround(FE_TONEAREST);
    double g = pow(x_hi, 4.0 / 3.0);
    fesetround(FE_UPWARD);
    double x2 = up_mul(x_hi, x_hi);
    double x4 = up_mul(x2, x2);
    while (dn_mul(dn_mul(g, g), g) < x4) g = nextafter(g, INFINITY);
    return g;
}

/* Self-verifying a^2 = rho^{-4/3} interval [a2_lo, a2_hi] certified via a2^3 * rho^4 */
static inline void iv_a2_from_rho(double rho_lo, double rho_hi, double *a2_lo, double *a2_hi) {
    fesetround(FE_TONEAREST);
    double lo = pow(rho_hi, -4.0 / 3.0);
    double hi = pow(rho_lo, -4.0 / 3.0);
    fesetround(FE_UPWARD);
    double rhi4 = up_mul(up_mul(rho_hi, rho_hi), up_mul(rho_hi, rho_hi));
    double rlo4 = dn_mul(dn_mul(rho_lo, rho_lo), dn_mul(rho_lo, rho_lo));
    while (lo > 0.0 && up_mul(up_mul(up_mul(lo, lo), lo), rhi4) > 1.0) lo = nextafter(lo, 0.0);
    while (dn_mul(dn_mul(dn_mul(hi, hi), hi), rlo4) < 1.0) hi = nextafter(hi, INFINITY);
    *a2_lo = lo;
    *a2_hi = hi;
}

/* Padded libm trig/hyperbolic enclosures (64*DBL_EPSILON safety padding on top of glibc <= 0.51 ULP) */
static inline void sin_cos_iv(double x, double *s_lo, double *s_hi, double *c_lo, double *c_hi) {
    fesetround(FE_TONEAREST);
    double s = sin(x);
    double c = cos(x);
    fesetround(FE_UPWARD);
    const double pad = 64.0 * DBL_EPSILON;
    *s_lo = dn_sub(s, pad);
    *s_hi = up_add(s, pad);
    if (*s_lo < -1.0) *s_lo = -1.0;
    if (*s_hi > 1.0) *s_hi = 1.0;
    *c_lo = dn_sub(c, pad);
    *c_hi = up_add(c, pad);
    if (*c_lo < -1.0) *c_lo = -1.0;
    if (*c_hi > 1.0) *c_hi = 1.0;
}

static inline void sinh_cosh_iv(double x, double *sh_lo, double *sh_hi, double *ch_lo, double *ch_hi) {
    if (x <= 0.0) {
        *sh_lo = 0.0; *sh_hi = 0.0;
        *ch_lo = 1.0; *ch_hi = 1.0;
        return;
    }
    fesetround(FE_TONEAREST);
    double sh = sinh(x);
    double ch = cosh(x);
    fesetround(FE_UPWARD);
    double pad_sh = up_mul(64.0 * DBL_EPSILON, up_add(1.0, sh));
    double pad_ch = up_mul(64.0 * DBL_EPSILON, up_add(1.0, ch));
    *sh_lo = dn_sub(sh, pad_sh);
    if (*sh_lo < 0.0) *sh_lo = 0.0;
    *sh_hi = up_add(sh, pad_sh);
    *ch_lo = dn_sub(ch, pad_ch);
    if (*ch_lo < 1.0) *ch_lo = 1.0;
    *ch_hi = up_add(ch, pad_ch);
}

/* Certified upper bound on mu_0 = asinh(sh0_hi) verified by sinh_lo(mu0_hi) >= sh0_hi */
static inline double up_asinh(double sh0_hi) {
    fesetround(FE_TONEAREST);
    double m = asinh(sh0_hi);
    fesetround(FE_UPWARD);
    double sh_lo, sh_hi, ch_lo, ch_hi;
    sinh_cosh_iv(m, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
    while (sh_lo < sh0_hi) {
        m = up_add(m, up_mul(64.0 * DBL_EPSILON, up_add(1.0, m)));
        sinh_cosh_iv(m, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
    }
    return m;
}

/* Certified lower bound on asinh(sh_lo) verified by sinh_hi(m) <= sh_lo */
static inline double dn_asinh(double sh_lo) {
    if (sh_lo <= 0.0) return 0.0;
    fesetround(FE_TONEAREST);
    double m = asinh(sh_lo);
    fesetround(FE_UPWARD);
    double sh_l, sh_h, ch_l, ch_h;
    sinh_cosh_iv(m, &sh_l, &sh_h, &ch_l, &ch_h);
    while (m > 0.0 && sh_h > sh_lo) {
        m = dn_sub(m, up_mul(64.0 * DBL_EPSILON, up_add(1.0, m)));
        if (m < 0.0) { m = 0.0; break; }
        sinh_cosh_iv(m, &sh_l, &sh_h, &ch_l, &ch_h);
    }
    return m;
}

/* Certified upper bound on atan2(y, x) for y in [y_lo, y_hi] (y_lo >= 0), x in [x_lo, x_hi] */
static inline double atan2_iv_up(double y_lo, double y_hi, double x_lo, double x_hi) {
    (void)x_hi;
    if (y_lo < 0.0) y_lo = 0.0;
    double y_use = (x_lo < 0.0) ? y_lo : y_hi;
    double x_use = x_lo;
    if (y_use <= 0.0) {
        return (x_use >= 0.0) ? 0.0 : PI_UP;
    }
    fesetround(FE_TONEAREST);
    double a = atan2(y_use, x_use);
    fesetround(FE_UPWARD);
    double res = up_add(a, up_mul(64.0 * DBL_EPSILON, up_add(1.0, PI_UP)));
    if (res > PI_UP) res = PI_UP;
    return res;
}

/* ============================================================================
 * PART 1: CERTIFIED ANGULAR EIGENVALUE LOWER BOUNDS (ASSOCIATED LEGENDRE + SCHUR TAIL)
 * ============================================================================ */

/*
 * Computes certified interval enclosures [d_lo[j], d_hi[j]] and [e2_lo[j], e2_hi[j]]
 * for the N x N symmetric tridiagonal truncation of H^{(m, p)}(c^2) (r_j = m + p + 2*j).
 */
typedef struct {
    int N;
    int r_tail;       /* r_N = m + p + 2*N */
    double tail_lb;   /* r_N * (r_N + 1) */
    double *d_lo;
    double *d_hi;
    double *e2_lo;
    double *e2_hi;
} AngMat;

static void ang_mat_build(AngMat *M, int m, int p, double c2_lo, double c2_hi, int N) {
    M->N = N;
    M->r_tail = m + p + 2 * N;
    M->tail_lb = (double)M->r_tail * (double)(M->r_tail + 1);
    M->d_lo = (double *)malloc((size_t)N * sizeof(double));
    M->d_hi = (double *)malloc((size_t)N * sizeof(double));
    M->e2_lo = (double *)malloc((size_t)N * sizeof(double));
    M->e2_hi = (double *)malloc((size_t)N * sizeof(double));

    for (int j = 0; j < N; j++) {
        int r = m + p + 2 * j;
        double rr = (double)r * (double)(r + 1);
        /* alpha_r^2 = (r - m)(r + m) / ((2r - 1)(2r + 1)) */
        double a0_lo = 0.0, a0_hi = 0.0;
        if (r > m) {
            double num = (double)(r - m) * (double)(r + m);
            double den = (double)(2 * r - 1) * (double)(2 * r + 1);
            a0_lo = dn_div(num, den);
            a0_hi = up_div(num, den);
        }
        double num1 = (double)(r + 1 - m) * (double)(r + 1 + m);
        double den1 = (double)(2 * r + 1) * (double)(2 * r + 3);
        double a1_lo = dn_div(num1, den1);
        double a1_hi = up_div(num1, den1);

        double sum_a_lo = dn_add(a0_lo, a1_lo);
        double sum_a_hi = up_add(a0_hi, a1_hi);
        M->d_lo[j] = dn_add(rr, dn_mul(c2_lo, sum_a_lo));
        M->d_hi[j] = up_add(rr, up_mul(c2_hi, sum_a_hi));

        /* e_j^2 = c^4 * alpha_{r+1}^2 * alpha_{r+2}^2 */
        double num2 = (double)(r + 2 - m) * (double)(r + 2 + m);
        double den2 = (double)(2 * r + 3) * (double)(2 * r + 5);
        double a2_lo = dn_div(num2, den2);
        double a2_hi = up_div(num2, den2);

        double c4_lo = dn_mul(c2_lo, c2_lo);
        double c4_hi = up_mul(c2_hi, c2_hi);
        M->e2_lo[j] = dn_mul(c4_lo, dn_mul(a1_lo, a2_lo));
        M->e2_hi[j] = up_mul(c4_hi, up_mul(a1_hi, a2_hi));
    }
}

static void ang_mat_free(AngMat *M) {
    free(M->d_lo);
    free(M->d_hi);
    free(M->e2_lo);
    free(M->e2_hi);
}

/*
 * Certified UPPER BOUND on the number of eigenvalues of the INFINITE operator H^{(m, p)}(c^2)
 * that are <= lam_test, using exact rank-1 Schur tail subtraction and 2-sided interval Sturm pivots!
 * Returns -1 if ambiguous (pivot interval contains 0) or if lam_test >= tail_lb.
 */
static int ang_sturm_count_ub(const AngMat *M, double lam_test) {
    if (lam_test >= M->tail_lb) return -1;
    double tail_gap_lo = dn_sub(M->tail_lb, lam_test);
    if (tail_gap_lo <= 0.0) return -1;
    /* Exact Schur subtraction on last diagonal: e_{N-1}^2 / (tail_lb - lam_test) */
    double schur_hi = up_div(M->e2_hi[M->N - 1], tail_gap_lo);

    int neg = 0;
    double q_lo = dn_sub(M->d_lo[0], lam_test);
    double q_hi = up_sub(M->d_hi[0], lam_test);
    if (M->N == 1) {
        q_lo = dn_sub(q_lo, schur_hi);
    }
    if (q_lo <= 0.0 && q_hi >= 0.0) return -1;
    if (q_hi < 0.0) neg++;

    for (int j = 1; j < M->N; j++) {
        double d_l = M->d_lo[j];
        double d_h = M->d_hi[j];
        if (j == M->N - 1) {
            d_l = dn_sub(d_l, schur_hi);
        }
        double dl_l = dn_sub(d_l, lam_test);
        double dl_h = up_sub(d_h, lam_test);

        double e2_l = M->e2_lo[j - 1];
        double e2_h = M->e2_hi[j - 1];
        double ratio_lo, ratio_hi;
        if (q_lo > 0.0) {
            /* q > 0: e2 / q in [e2_l / q_hi, e2_h / q_lo] */
            ratio_lo = dn_div(e2_l, q_hi);
            ratio_hi = up_div(e2_h, q_lo);
        } else {
            /* q < 0: q_hi < 0, let p_lo = -q_hi > 0, p_hi = -q_lo > 0 */
            /* e2 / q = -(e2 / p) in [-(e2_h / p_lo), -(e2_l / p_hi)] */
            double p_lo = -q_hi;
            double p_hi = -q_lo;
            ratio_lo = -up_div(e2_h, p_lo);
            ratio_hi = -dn_div(e2_l, p_hi);
        }
        q_lo = dn_sub(dl_l, ratio_hi);
        q_hi = up_sub(dl_h, ratio_lo);
        if (q_lo <= 0.0 && q_hi >= 0.0) return -1;
        if (q_hi < 0.0) neg++;
    }
    return neg;
}

/*
 * Computes certified LOWER BOUNDS Lam_lb[0..k_max-1] on ALL eigenvalues of H^{(m, p)}(c^2)
 * strictly below Lam_cap (returns count of eigenvalues with Lam_lb < Lam_cap).
 */
static int compute_ang_eigs_lb(int m, int p, double c2_lo, double c2_hi, double Lam_cap,
                               double *out_lb, int max_out) {
    /* Choose matrix dimension N safely so tail_lb > Lam_cap + 2*c2_hi + 200 */
    double target = up_add(Lam_cap, up_add(up_mul(2.0, c2_hi), 200.0));
    int r_need = (int)ceil(sqrt(target)) + 20;
    int N = (r_need - (m + p)) / 2 + 12;
    if (N < 16) N = 16;

    AngMat M;
    ang_mat_build(&M, m, p, c2_lo, c2_hi, N);
    /* Verify tail_lb > Lam_cap strictly */
    if (M.tail_lb <= up_add(Lam_cap, 10.0)) {
        ang_mat_free(&M);
        fprintf(stderr, "FATAL: AngMat tail_lb too small for m=%d p=%d\n", m, p);
        exit(1);
    }

    /* Count upper bound of eigenvalues <= Lam_cap */
    double cap_probe = Lam_cap;
    int n_cap = ang_sturm_count_ub(&M, cap_probe);
    while (n_cap < 0) {
        cap_probe = up_add(cap_probe, 1e-6);
        n_cap = ang_sturm_count_ub(&M, cap_probe);
    }
    if (n_cap > max_out) {
        ang_mat_free(&M);
        fprintf(stderr, "FATAL: n_cap=%d > max_out=%d\n", n_cap, max_out);
        exit(1);
    }

    /* Bisect each eigenvalue k = 0 .. n_cap - 1 to certify a tight lower bound Lam_lb[k] */
    double prev_lb = (double)m * (double)(m + 1) - 1.0;
    if (prev_lb < 0.0) prev_lb = -1.0;
    int found = 0;
    for (int k = 0; k < n_cap; k++) {
        double lo = prev_lb;
        double hi = cap_probe;
        /* Verify lo has count <= k */
        int c_lo = ang_sturm_count_ub(&M, lo);
        while (c_lo < 0 || c_lo > k) {
            lo = dn_sub(lo, 1.0);
            c_lo = ang_sturm_count_ub(&M, lo);
        }
        /* Bisect 30 rounds -> relative accuracy ~1e-9 (final Sturm check certifies lo strictly!) */
        for (int it = 0; it < 30; it++) {
            double mid = 0.5 * up_add(lo, hi);
            if (mid <= lo || mid >= hi) break;
            int cnt = ang_sturm_count_ub(&M, mid);
            if (cnt >= 0 && cnt <= k) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        /* Final explicit certification check on returned lo */
        int chk = ang_sturm_count_ub(&M, lo);
        if (chk < 0 || chk > k) {
            ang_mat_free(&M);
            fprintf(stderr, "FATAL: Sturm final check failed m=%d p=%d k=%d\n", m, p, k);
            exit(1);
        }
        out_lb[found++] = lo;
        prev_lb = lo;
    }

    ang_mat_free(&M);
    return found;
}

/* ============================================================================
 * PART 2: CERTIFIED RADIAL ZERO COUNT UPPER BOUND (PIECEWISE-CONSTANT PRUFER)
 * ============================================================================ */

/* Exact (k_pi, rem) Prufer propagator: angle is represented as k_pi * pi + rem with rem in [0, pi) */
typedef struct {
    int k_pi;
    double rem; /* in [0, PI_UP] */
} PruferPhase;

static inline void phase_normalize(PruferPhase *ph) {
    while (ph->rem >= PI_LO) {
        /* Conservative upward shift: subtracting PI_LO keeps k_pi*pi + rem >= exact! */
        ph->rem = up_sub(ph->rem, PI_LO);
        ph->k_pi++;
    }
    if (ph->rem < 0.0) ph->rem = 0.0;
}

/*
 * Advances PruferPhase across slab of width h_hi for constant-coefficient ODE
 *   (p_const * y')' + q_const * y = 0  (p_const > 0, q_const > 0).
 * We pick ONE exact real constant kappa = up_sqrt(p_const * q_const) -> NO, wait:
 * In the ODE (p_const * y')' + q_const * y = 0, p_const = p_lo > 0 and q_const = q_hi > 0 are
 * TWO fixed positive numbers (so p_const <= p_exact and q_const >= q_exact!).
 * Let kappa = sqrt(p_const * q_const) in [k_lo, k_hi], omega = sqrt(q_const / p_const) <= w_hi.
 * To keep the step a 100% rigorous upper bound for ALL exact kappa in [k_lo, k_hi]:
 *   1. phi = atan2(kappa * sin(rem), cos(rem)) in [0, pi):
 *      Since kappa in [k_lo, k_hi] and sin(rem) >= 0:
 *      y_lo = dn_mul(k_lo, s_lo), y_hi = up_mul(k_hi, s_hi) -> phi_up = atan2_iv_up(y_lo, y_hi, c_lo, c_hi).
 *   2. Advance phi_new = phi_up + omega_hi * h_hi (wrapping by PI_LO into k_pi).
 *   3. rem_new = atan2(sin(phi_new), kappa * cos(phi_new)) in [0, pi):
 *      Notice x = kappa * cos(phi_new):
 *        if c_lo >= 0: x_lo = dn_mul(k_lo, c_lo)
 *        if c_lo < 0:  x_lo = -up_mul(k_hi, -c_lo)
 *      Then rem_new_up = atan2_iv_up(s_lo, s_hi, x_lo, x_hi)!
 * CHECK: Every single interval containment holds for the EXACT real constants (p_const, q_const)!
 */
static inline void phase_step_const_up(PruferPhase *ph, double h_hi,
                                       double k_lo, double k_hi, double w_hi) {
    phase_normalize(ph);
    double s_lo, s_hi, c_lo, c_hi;
    sin_cos_iv(ph->rem, &s_lo, &s_hi, &c_lo, &c_hi);
    if (s_lo < 0.0) s_lo = 0.0;
    double y_lo = dn_mul(k_lo, s_lo);
    double y_hi = up_mul(k_hi, s_hi);
    double phi = atan2_iv_up(y_lo, y_hi, c_lo, c_hi);

    /* Advance by omega_hi * h_hi */
    double dphi = up_mul(w_hi, h_hi);
    double phi_tot = up_add(phi, dphi);
    while (phi_tot >= PI_LO) {
        phi_tot = up_sub(phi_tot, PI_LO);
        ph->k_pi++;
    }

    sin_cos_iv(phi_tot, &s_lo, &s_hi, &c_lo, &c_hi);
    if (s_lo < 0.0) s_lo = 0.0;
    double x_lo = (c_lo >= 0.0) ? dn_mul(k_lo, c_lo) : -up_mul(k_hi, -c_lo);
    double x_hi = (c_hi >= 0.0) ? up_mul(k_hi, c_hi) : -dn_mul(k_lo, -c_hi);
    ph->rem = atan2_iv_up(s_lo, s_hi, x_lo, x_hi);
    phase_normalize(ph);
}

/*
 * Certified UPPER BOUND on radial zeros n_rad(m, Lam_lb; c^2, mu_0) in (0, mu_0].
 * (Langer variable: the code's tau-variable integrand t1 dominates the exact y = ln tanh(mu/2) integrand; the
 * excess d(w+1)(4 - 3d + d w)/(4 sqrt(w)(1+bw)^{1/2}(1+dw)^{3/2}) is >= 0, so the bound is conservative.)
 */
static int radial_zeros_ub(int m, double Lam_lb, double c2_hi, double sh0_hi, double mu0_hi) {
    /* Evaluate Q_rad upper bound at mu0_hi first to check quick exit */
    double sh_lo, sh_hi, ch_lo, ch_hi;
    sinh_cosh_iv(mu0_hi, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
    /* Also enforce sh_hi >= sh0_hi */
    if (sh_hi < sh0_hi) sh_hi = sh0_hi;
    double sh2_hi = up_mul(sh_hi, sh_hi);
    double ch2_hi = up_add(1.0, sh2_hi);

    if (m >= 1) {
        /* Q_rad(mu) = c^2 * cosh^2(mu) - Lam - 1/4 - (m^2 - 1/4) / sinh^2(mu), strictly increasing on (0, mu_0] */
        double m2_m025 = (double)m * (double)m - 0.25;
        double Q_end = up_sub(up_sub(up_mul(c2_hi, ch2_hi), Lam_lb), up_add(0.25, dn_div(m2_m025, sh2_hi)));
        if (Q_end <= 0.0) return 0;

        /* Find turning point s_* = sinh^2(mu_*) where Q_rad_ub(s_*) = 0:
         * c2_hi * s^2 + (c2_hi - Lam_lb - 0.25) * s - m2_m025 = 0 */
        double B = up_sub(c2_hi, up_add(Lam_lb, 0.25));
        /* Positive root s_* = (-B + sqrt(B^2 + 4*c2_hi*m2_m025)) / (2*c2_hi)
         * We need a LOWER bound s_star_lo so that Q_rad_ub(mu_star_lo) <= 0! */
        double B_hi = B;
        double disc_lo = dn_add(dn_mul(B_hi, B_hi), dn_mul(4.0, dn_mul(c2_hi, m2_m025)));
        double sdisc_lo = dn_sqrt(disc_lo);
        double s_star_lo;
        if (B_hi >= 0.0) {
            /* Rationalize: 2*m2_m025 / (B + sqrt(disc)) */
            double sdisc_hi = up_sqrt(up_add(up_mul(B_hi, B_hi), up_mul(4.0, up_mul(c2_hi, m2_m025))));
            s_star_lo = dn_div(dn_mul(2.0, m2_m025), up_add(B_hi, sdisc_hi));
        } else {
            s_star_lo = dn_div(dn_sub(sdisc_lo, B_hi), up_mul(2.0, c2_hi));
        }
        double mu_start = dn_asinh(dn_sqrt(s_star_lo));
        if (mu_start >= mu0_hi) return 0;

        /* Verify Q_rad_ub(mu_start) <= 0; back off slightly if needed */
        if (mu_start > 0.0) {
            sinh_cosh_iv(mu_start, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
            double s2h = up_mul(sh_hi, sh_hi);
            double q_chk = up_sub(up_sub(up_mul(c2_hi, up_add(1.0, s2h)), Lam_lb), up_add(0.25, dn_div(m2_m025, s2h)));
            while (mu_start > 0.0 && q_chk > 0.0) {
                mu_start = dn_mul(mu_start, 0.999);
                if (mu_start < 1e-12) { mu_start = 0.0; break; }
                sinh_cosh_iv(mu_start, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
                s2h = up_mul(sh_hi, sh_hi);
                q_chk = up_sub(up_sub(up_mul(c2_hi, up_add(1.0, s2h)), Lam_lb), up_add(0.25, dn_div(m2_m025, s2h)));
            }
        }

        /* Start at mu_start with theta = pi/2 (k_pi = 0, rem = PI_UP / 2) */
        PruferPhase ph = { 0, up_mul(0.5, PI_UP) };
        const int M_RAD = 120;
        double span = up_sub(mu0_hi, mu_start);
        double h_hi = up_div(span, (double)M_RAD);
        for (int k = 0; k < M_RAD; k++) {
            double mu_r = (k == M_RAD - 1) ? mu0_hi : up_add(mu_start, up_mul((double)(k + 1), h_hi));
            if (mu_r > mu0_hi) mu_r = mu0_hi;
            sinh_cosh_iv(mu_r, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
            double s2h = up_mul(sh_hi, sh_hi);
            double c2h = up_add(1.0, s2h);
            double q_hi = up_sub(up_sub(up_mul(c2_hi, c2h), Lam_lb), up_add(0.25, dn_div(m2_m025, s2h)));
            if (q_hi <= 0.0) {
                if (ph.k_pi != 0 || ph.rem > up_mul(0.5, PI_UP)) {
                    fprintf(stderr, "FATAL: Q_rad non-monotone at m=%d\n", m);
                    exit(1);
                }
                continue;
            }
            /* If q <= 0, theta' = cos^2(theta) + q*sin^2(theta) <= cos^2(theta) <= 1!
             * For safety, clamp q_hi >= 1e-12 so constant-q propagator with q_hi > 0 dominates Q <= 0 strictly! */
            double w_hi = up_sqrt(q_hi);
            double w_lo = dn_sqrt(q_hi);
            phase_step_const_up(&ph, h_hi, w_lo, w_hi, w_hi);
        }
        return ph.k_pi;
    } else {
        /* m = 0: untransformed (sinh(mu)*R')' + sinh(mu)*(c^2 cosh^2(mu) - Lam)*R = 0, R(0)=1, R'(0)=0 */
        double Q0_end = up_sub(up_mul(c2_hi, ch2_hi), Lam_lb);
        if (Q0_end <= 0.0) return 0;

        /* Determine turning point mu_start where c^2 cosh^2(mu) = Lam_lb */
        double mu_start = 0.0;
        if (Lam_lb > c2_hi) {
            double ch_star_lo = dn_sqrt(dn_div(Lam_lb, c2_hi));
            double sh_star_lo = dn_sqrt(dn_sub(dn_mul(ch_star_lo, ch_star_lo), 1.0));
            mu_start = dn_asinh(sh_star_lo);
            if (mu_start >= mu0_hi) return 0;
            /* Verify c2_hi * ch_hi^2 - Lam_lb <= 0 at mu_start */
            sinh_cosh_iv(mu_start, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
            while (mu_start > 0.0 && up_sub(up_mul(c2_hi, up_mul(ch_hi, ch_hi)), Lam_lb) > 0.0) {
                mu_start = dn_mul(mu_start, 0.999);
                if (mu_start < 1e-12) { mu_start = 0.0; break; }
                sinh_cosh_iv(mu_start, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
            }
        }

        PruferPhase ph = { 0, up_mul(0.5, PI_UP) };

        if (mu_start == 0.0) {
            /* Oscillatory right at mu = 0: use exact Bessel J_0 Sturm-Picone comparison on [0, mu_1]!
             * Pick mu_1 <= mu0_hi/200 and small enough that omega_1 * mu_1 <= 0.5! */
            double mu_1 = dn_div(mu0_hi, 200.0);
            double q_at_0 = up_sub(c2_hi, Lam_lb);
            double w_est = up_sqrt(up_add(q_at_0, 1.0));
            double cap_mu1 = dn_div(0.4, w_est);
            if (cap_mu1 < mu_1) mu_1 = cap_mu1;
            if (mu_1 > mu0_hi) mu_1 = mu0_hi;

            sinh_cosh_iv(mu_1, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
            double ch2_1 = up_mul(ch_hi, ch_hi);
            double q1_hi = up_sub(up_mul(c2_hi, ch2_1), Lam_lb);
            double ratio_sh = up_div(sh_hi, mu_1); /* >= sinh(mu_1)/mu_1 >= sinh(mu)/mu on [0, mu_1] */
            double w1_sq_hi = up_mul(ratio_sh, q1_hi);
            double z1_sq_hi = up_mul(w1_sq_hi, up_mul(mu_1, mu_1));
            /* Ensure z1_sq_hi < 1.0 (well below j_{0,1}^2 = 5.783!) */
            while (z1_sq_hi >= 0.5) {
                mu_1 = dn_mul(mu_1, 0.5);
                sinh_cosh_iv(mu_1, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
                ch2_1 = up_mul(ch_hi, ch_hi);
                q1_hi = up_sub(up_mul(c2_hi, ch2_1), Lam_lb);
                ratio_sh = up_div(sh_hi, mu_1);
                w1_sq_hi = up_mul(ratio_sh, q1_hi);
                z1_sq_hi = up_mul(w1_sq_hi, up_mul(mu_1, mu_1));
            }
            /* At mu_1: 0 <= -p(mu_1)R'(mu_1)/R(mu_1) <= (z1^2 / 2) / (1 - z1^2 / 4) =: tan(delta_theta) */
            double t_hi = up_div(up_mul(0.5, z1_sq_hi), dn_sub(1.0, up_mul(0.25, z1_sq_hi)));
            /* Theta(mu_1) = pi/2 + atan(t) <= atan2_iv_up(1, 1, -t_hi, 0) */
            ph.rem = atan2_iv_up(1.0, 1.0, -t_hi, 0.0);
            phase_normalize(&ph);
            mu_start = mu_1;
        }

        if (mu_start >= mu0_hi) return ph.k_pi;

        /* Integrate from mu_start (> 0) to mu0_hi using geometric-then-uniform slabs so sinh(mu_k) stays tight! */
        const int M_RAD = 140;
        /* Build M_RAD slabs: if mu_start is very small, first 40 slabs geometric from mu_start to min(mu0_hi, 0.2*mu0_hi) */
        double mu_cur = mu_start;
        for (int k = 0; k < M_RAD; k++) {
            double mu_next;
            if (k < 40 && mu_start < 0.05 * mu0_hi) {
                /* Geometric ramp from mu_start to 0.05*mu0_hi */
                double target = 0.05 * mu0_hi;
                fesetround(FE_TONEAREST);
                double frac = (double)(k + 1) / 40.0;
                mu_next = mu_start * pow(target / mu_start, frac);
                fesetround(FE_UPWARD);
                if (mu_next <= mu_cur) mu_next = nextafter(mu_cur, INFINITY);
            } else {
                int rem_steps = M_RAD - k;
                double step = up_div(up_sub(mu0_hi, mu_cur), (double)rem_steps);
                mu_next = (k == M_RAD - 1) ? mu0_hi : up_add(mu_cur, step);
            }
            if (mu_next > mu0_hi) mu_next = mu0_hi;
            double h_hi = up_sub(mu_next, mu_cur);
            if (h_hi <= 0.0) break;

            double shL_lo, shL_hi, chL_lo, chL_hi;
            double shR_lo, shR_hi, chR_lo, chR_hi;
            sinh_cosh_iv(mu_cur, &shL_lo, &shL_hi, &chL_lo, &chL_hi);
            sinh_cosh_iv(mu_next, &shR_lo, &shR_hi, &chR_lo, &chR_hi);

            double p_lo = shL_lo; /* <= sinh(mu) on [mu_cur, mu_next] */
            double diff_hi = up_sub(up_mul(c2_hi, up_mul(chR_hi, chR_hi)), Lam_lb);
            if (diff_hi <= 0.0) {
                if (ph.k_pi != 0 || ph.rem > up_mul(0.5, PI_UP)) {
                    fprintf(stderr, "FATAL: m=0 Q non-monotone\n");
                    exit(1);
                }
                mu_cur = mu_next;
                continue;
            }
            double q_hi = up_mul(shR_hi, diff_hi); /* >= sinh(mu)*(c^2 cosh^2(mu) - Lam) on slab */
            double k_hi = up_sqrt(up_mul(p_lo, q_hi));
            double k_lo = dn_sqrt(dn_mul(p_lo, q_hi));
            double w_hi = up_sqrt(up_div(q_hi, p_lo));
            phase_step_const_up(&ph, h_hi, k_lo, k_hi, w_hi);
            mu_cur = mu_next;
        }
        return ph.k_pi;
    }
}

/* ============================================================================
 * PART 3: TOTAL CERTIFIED EIGENVALUE UPPER BOUND N_ub(lam; E_rho^pro)
 * ============================================================================ */

static int count_prolate_ub(double rho_lo, double rho_hi, double lam_hi, int *out_m_max) {
    /* Compute c^2 interval and sh0_hi, mu0_hi */
    double e2_lo = dn_sub(1.0, up_mul(rho_hi, rho_hi));
    double e2_hi = up_sub(1.0, dn_mul(rho_lo, rho_lo));
    double a2_lo, a2_hi;
    iv_a2_from_rho(rho_lo, rho_hi, &a2_lo, &a2_hi);

    double c2_lo = dn_mul(dn_mul(e2_lo, a2_lo), lam_hi);
    double c2_hi = up_mul(up_mul(e2_hi, a2_hi), lam_hi);

    double sh0_hi = up_div(rho_hi, dn_sqrt(e2_lo));
    double mu0_hi = up_asinh(sh0_hi);

    double sh_lo, sh_hi, ch_lo, ch_hi;
    sinh_cosh_iv(mu0_hi, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
    if (sh_hi < sh0_hi) sh_hi = sh0_hi;
    double sh2_hi = up_mul(sh_hi, sh_hi);
    double ch2_hi = up_add(1.0, sh2_hi);
    double c2_ch2_hi = up_mul(c2_hi, ch2_hi);

    int total = 0;
    double eigs_buf[512];
    int m = 0;
    for (m = 0; ; m++) {
        double Lam_cap;
        if (m == 0) {
            Lam_cap = c2_ch2_hi;
        } else {
            double m2_m025 = (double)m * (double)m - 0.25;
            Lam_cap = up_sub(c2_ch2_hi, up_add(0.25, dn_div(m2_m025, sh2_hi)));
            /* Since Lam_{m, l} >= m*(m+1) for all l >= m, stop once m*(m+1) >= Lam_cap! */
            if ((double)m * (double)(m + 1) >= Lam_cap) break;
        }

        int slice_cnt = 0;
        for (int p = 0; p <= 1; p++) {
            int n_eigs = compute_ang_eigs_lb(m, p, c2_lo, c2_hi, Lam_cap, eigs_buf, 512);
            for (int k = 0; k < n_eigs; k++) {
                int nr = radial_zeros_ub(m, eigs_buf[k], c2_hi, sh0_hi, mu0_hi);
                slice_cnt += nr;
            }
        }
        total += (m == 0) ? slice_cnt : 2 * slice_cnt;
    }
    if (out_m_max) *out_m_max = m;
    return total;
}

/* Certified lower bound on Weyl(lam_lo) = (2 / (9*pi)) * lam_lo^{3/2} */
static inline double weyl_lb(double lam_lo) {
    double s = dn_sqrt(lam_lo);
    return dn_div(dn_mul(2.0, dn_mul(lam_lo, s)), up_mul(9.0, PI_UP));
}

/* ============================================================================
 * PART 4: SELF-TEST MODE (--selftest / --point) & FULL 27-STRIP GRID RUNNER
 * ============================================================================ */

typedef struct {
    int p_lo, q_lo;
    int p_hi, q_hi;
    double lam_start;
} HfStrip;

/* Exact 27 strips from Pillar 3 polya_3d_prolate_hf_iv_cert.json covering rho in [1/50, 49/50].
 * The lam_start entries are the archived lambda_max values of the compact grid (the top of the lam range
 * this binary certifies on each strip), not HF1 starting points. */
static const HfStrip HF1_STRIPS[27] = {
    {  1,  50,  1,  40, 11881.0 },
    {  1,  40,  3, 100, 9604.0 },
    {  3, 100,  1,  25, 11025.0 },
    {  1,  25,  1,  20, 8464.0 },
    {  1,  20,  3,  50, 7056.0 },
    {  3,  50,  2,  25, 8649.0 },
    {  2,  25,  1,  10, 6561.0 },
    {  1,  10,  3,  25, 5476.0 },
    {  3,  25,  3,  20, 5929.0 },
    {  3,  20,  1,   5, 6241.0 },
    {  1,   5,  1,   4, 5329.0 },
    {  1,   4,  3,  10, 5329.0 },
    {  3,  10,  7,  20, 5476.0 },
    {  7,  20,  2,   5, 5776.0 },
    {  2,   5,  9,  20, 6400.0 },
    {  9,  20,  1,   2, 7056.0 },
    {  1,   2, 11,  20, 7396.0 },
    { 11,  20,  3,   5, 8100.0 },
    {  3,   5, 13,  20, 8836.0 },
    { 13,  20,  7,  10, 9604.0 },
    {  7,  10,  3,   4, 10404.0 },
    {  3,   4,  4,   5, 11449.0 },
    {  4,   5, 17,  20, 9409.0 },
    { 17,  20,  9,  10, 7921.0 },
    {  9,  10, 47,  50, 6561.0 },
    { 47,  50, 24,  25, 5476.0 },
    { 24,  25, 49,  50, 5329.0 },
};

/* Certified upper bound on lam_lo such that weyl_lb(lam_lo) >= target_N */
static inline double lam_for_weyl_ge(int target_N) {
    if (target_N <= 0) return 0.0;
    fesetround(FE_TONEAREST);
    double x = (4.5 * PI_UP) * (double)target_N;
    double lam = pow(x, 2.0 / 3.0);
    fesetround(FE_UPWARD);
    while (weyl_lb(lam) < (double)target_N) {
        lam = nextafter(lam, INFINITY);
    }
    return lam;
}

/* Lower end of the certified lam range. 9.86 (below the first eigenvalue) for the full grid;
 * in --delta mode it is the lam_max of the archived full-grid certificate, so the run certifies only
 * the band [LAM_FLOOR, lam_top] that the high-frequency certificate newly needs. */
static double LAM_FLOOR = 9.86;

/* Certify a single vertical sub-strip [rho2, rho1] over lam in [LAM_FLOOR, lam_top]
 * using exact maximal backwards jumps: each box [lam_lo, lam_hi] takes ONE single count_prolate_ub call! */
static int certify_substrip(double rho2_lo, double rho1_lo, double rho1_hi, double lam_top,
                            int *out_boxes, double *out_min_margin) {
    /* Inclusion scaling factor gamma^2 = (rho1 / rho2)^{4/3} */
    double ratio_hi = up_div(rho1_hi, rho2_lo);
    double scale_hi = up_pow_4_3(ratio_hi);

    double lam_hi = lam_top;
    int boxes = 0;
    double min_margin = 1e30;

    while (lam_hi > LAM_FLOOR) {
        double lam_eff = up_mul(scale_hi, lam_hi);
        int N_ub = count_prolate_ub(rho1_lo, rho1_hi, lam_eff, NULL);
        double lam_lo = lam_for_weyl_ge(N_ub);
        if (lam_lo < LAM_FLOOR) lam_lo = LAM_FLOOR;
        double W = weyl_lb(lam_lo);
        double margin = dn_sub(W, (double)N_ub);
        if (margin < 0.0) return 0;
        /* Require strictly positive progress so loop terminates quickly (if lam_lo >= lam_hi - tiny, bisect rho!) */
        double min_drop = dn_mul(lam_hi, 0.0005);
        if (min_drop < 0.01) min_drop = 0.01;
        if (lam_lo > LAM_FLOOR && dn_sub(lam_hi, lam_lo) < min_drop) {
            return 0;
        }
        if (margin < min_margin) min_margin = margin;
        lam_hi = lam_lo;
        boxes++;
        if (boxes > 20000) return 0;
    }
    *out_boxes = boxes;
    *out_min_margin = min_margin;
    return 1;
}

typedef struct {
    int strip_idx;
    int sub_strips;
    int total_boxes;
    double min_margin;
    int failed;
} StripResult;

/* Recursive adaptive rho-partition of exact rational interval [a/q, b/q] (powers-of-2 subdivisions) */
static int certify_strip_recursive(double r2_lo, double r2_hi, double r1_lo, double r1_hi,
                                   double lam_top, int depth,
                                   int *sub_strips, int *total_boxes, double *min_margin) {
    (void)r2_hi;
    int boxes = 0;
    double mm = 1e30;
    if (certify_substrip(r2_lo, r1_lo, r1_hi, lam_top, &boxes, &mm)) {
        (*sub_strips)++;
        (*total_boxes) += boxes;
        if (mm < *min_margin) *min_margin = mm;
        return 1;
    }
    if (depth >= 12) return 0;
    double mid_lo = dn_mul(0.5, dn_add(r2_lo, r1_lo));
    double mid_hi = up_mul(0.5, up_add(r2_lo, r1_hi));
    /* Use the EXACT binary midpoint (r2_lo + r1_hi)/2 as exact double!
     * For exactness, r2_lo <= mid <= r1_hi; left is [r2_lo, mid], right is [mid, r1_hi]! */
    fesetround(FE_TONEAREST);
    double mid = 0.5 * (r2_lo + r1_hi);
    fesetround(FE_UPWARD);
    (void)mid_lo; (void)mid_hi;
    if (mid <= r2_hi || mid >= r1_lo) return 0;
    if (!certify_strip_recursive(r2_lo, r2_hi, mid, mid, lam_top, depth + 1, sub_strips, total_boxes, min_margin))
        return 0;
    if (!certify_strip_recursive(mid, mid, r1_lo, r1_hi, lam_top, depth + 1, sub_strips, total_boxes, min_margin))
        return 0;
    return 1;
}

int main(int argc, char **argv) {
    if (fesetround(FE_UPWARD) != 0) {
        fprintf(stderr, "FATAL: fesetround(FE_UPWARD) failed\n");
        return 1;
    }

    if (argc >= 2 && strcmp(argv[1], "--selftest") == 0) {
        const double pts[8][2] = {
            { 0.02,  100.0 },
            { 0.02, 2000.0 },
            { 0.10,  500.0 },
            { 0.30, 1000.0 },
            { 0.50, 1500.0 },
            { 0.70, 2500.0 },
            { 0.90, 1500.0 },
            { 0.98, 1849.0 },
        };
        for (int i = 0; i < 8; i++) {
            double r = pts[i][0], lam = pts[i][1];
            int mmax = 0;
            int nub = count_prolate_ub(r, r, lam, &mmax);
            double w = weyl_lb(lam);
            fesetround(FE_TONEAREST);
            printf("PT rho=%.4f lam=%7.1f | N_ub=%6d | W_lb=%9.2f | margin=%+8.2f | m_max=%2d\n",
                   r, lam, nub, w, w - (double)nub, mmax);
            fesetround(FE_UPWARD);
        }
        return 0;
    }

    /* Delta band mode: --delta <strip index> <lam_floor> <lam_top> <out_json>.
     * Certifies strip i for lam in [lam_floor, lam_top] only (same boxes, same rho bisection). */
    if (argc >= 6 && strcmp(argv[1], "--delta") == 0) {
        int i = atoi(argv[2]);
        fesetround(FE_TONEAREST);
        double lam_floor = atof(argv[3]);
        double lam_top = atof(argv[4]);
        fesetround(FE_UPWARD);
        if (i < 0 || i > 26 || !(lam_floor >= 9.86) || !(lam_top > lam_floor)) {
            fprintf(stderr, "FATAL: bad --delta arguments\n");
            return 1;
        }
        if (lam_floor > HF1_STRIPS[i].lam_start) {
            fprintf(stderr, "FATAL: lam_floor above the archived lam_max of strip %d (gap)\n", i);
            return 1;
        }
        LAM_FLOOR = lam_floor;
        const HfStrip *S = &HF1_STRIPS[i];
        double r2_lo = dn_div((double)S->p_lo, (double)S->q_lo);
        double r2_hi = up_div((double)S->p_lo, (double)S->q_lo);
        double r1_lo = dn_div((double)S->p_hi, (double)S->q_hi);
        double r1_hi = up_div((double)S->p_hi, (double)S->q_hi);
        int sub = 0, boxes = 0, ok = 1;
        double mm = 1e30;
        int n_init = 8;
        for (int s = 0; s < n_init && ok; s++) {
            long long Nlo = (long long)S->p_lo * S->q_hi, Nhi = (long long)S->p_hi * S->q_lo;
            long long Q = (long long)S->q_lo * S->q_hi * n_init;
            double a_lo = (s == 0) ? r2_lo : dn_div((double)(Nlo * (n_init - s) + Nhi * s), (double)Q);
            double a_hi = (s == 0) ? r2_hi : up_div((double)(Nlo * (n_init - s) + Nhi * s), (double)Q);
            double b_lo = (s == n_init - 1) ? r1_lo : dn_div((double)(Nlo * (n_init - s - 1) + Nhi * (s + 1)), (double)Q);
            double b_hi = (s == n_init - 1) ? r1_hi : up_div((double)(Nlo * (n_init - s - 1) + Nhi * (s + 1)), (double)Q);
            if (!certify_strip_recursive(a_lo, a_hi, b_lo, b_hi, lam_top, 0, &sub, &boxes, &mm)) ok = 0;
        }
        fesetround(FE_TONEAREST);
        printf("  Delta strip %2d [%d/%d, %d/%d] lam in [%.1f, %.1f] | %s | sub=%3d boxes=%5d | min_margin=%+7.2f\n",
               i, S->p_lo, S->q_lo, S->p_hi, S->q_hi, lam_floor, lam_top, ok ? "PASS" : "FAIL", sub, boxes, mm);
        FILE *fp = fopen(argv[5], "w");
        if (!fp) { fprintf(stderr, "FATAL: cannot open %s\n", argv[5]); return 1; }
        fprintf(fp, "{\"certificate\": \"polya_3d_prolate_compact_grid_delta\", \"strip\": %d, "
                    "\"rho_lo_frac\": \"%d/%d\", \"rho_hi_frac\": \"%d/%d\", \"lam_lo\": %.1f, \"lam_hi\": %.1f, "
                    "\"status\": \"%s\", \"sub_strips\": %d, \"boxes\": %d, \"min_margin\": %.6f}\n",
                i, S->p_lo, S->q_lo, S->p_hi, S->q_hi, lam_floor, lam_top, ok ? "CERTIFIED" : "FAILED", sub, boxes, mm);
        fclose(fp);
        return ok ? 0 : 1;
    }

    const char *out_json = (argc >= 2) ? argv[1] : "results/polya_3d_prolate_compact_grid_cert.json";
    StripResult results[27];
    memset(results, 0, sizeof(results));

    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < 27; i++) {
        fesetround(FE_UPWARD);
        double r2_lo = dn_div((double)HF1_STRIPS[i].p_lo, (double)HF1_STRIPS[i].q_lo);
        double r2_hi = up_div((double)HF1_STRIPS[i].p_lo, (double)HF1_STRIPS[i].q_lo);
        double r1_lo = dn_div((double)HF1_STRIPS[i].p_hi, (double)HF1_STRIPS[i].q_hi);
        double r1_hi = up_div((double)HF1_STRIPS[i].p_hi, (double)HF1_STRIPS[i].q_hi);

        int sub = 0, boxes = 0;
        double mm = 1e30;
        /* Pre-split each strip into 8 initial uniform sub-strips for fast convergence */
        int n_init = 8;
        int ok = 1;
        for (int s = 0; s < n_init; s++) {
            double a_lo = (s == 0) ? r2_lo : dn_div((double)(HF1_STRIPS[i].p_lo * HF1_STRIPS[i].q_hi * (n_init - s) + HF1_STRIPS[i].p_hi * HF1_STRIPS[i].q_lo * s),
                                                    (double)(HF1_STRIPS[i].q_lo * HF1_STRIPS[i].q_hi * n_init));
            double a_hi = (s == 0) ? r2_hi : up_div((double)(HF1_STRIPS[i].p_lo * HF1_STRIPS[i].q_hi * (n_init - s) + HF1_STRIPS[i].p_hi * HF1_STRIPS[i].q_lo * s),
                                                    (double)(HF1_STRIPS[i].q_lo * HF1_STRIPS[i].q_hi * n_init));
            double b_lo = (s == n_init - 1) ? r1_lo : dn_div((double)(HF1_STRIPS[i].p_lo * HF1_STRIPS[i].q_hi * (n_init - s - 1) + HF1_STRIPS[i].p_hi * HF1_STRIPS[i].q_lo * (s + 1)),
                                                             (double)(HF1_STRIPS[i].q_lo * HF1_STRIPS[i].q_hi * n_init));
            double b_hi = (s == n_init - 1) ? r1_hi : up_div((double)(HF1_STRIPS[i].p_lo * HF1_STRIPS[i].q_hi * (n_init - s - 1) + HF1_STRIPS[i].p_hi * HF1_STRIPS[i].q_lo * (s + 1)),
                                                             (double)(HF1_STRIPS[i].q_lo * HF1_STRIPS[i].q_hi * n_init));
            if (!certify_strip_recursive(a_lo, a_hi, b_lo, b_hi, HF1_STRIPS[i].lam_start, 0, &sub, &boxes, &mm)) {
                ok = 0;
                break;
            }
        }
        results[i].strip_idx = i;
        results[i].sub_strips = sub;
        results[i].total_boxes = boxes;
        results[i].min_margin = mm;
        results[i].failed = ok ? 0 : 1;

        #pragma omp critical
        {
            fesetround(FE_TONEAREST);
            printf("  Strip %2d [%d/%d, %d/%d] lam<=%6.0f | %s | sub=%3d boxes=%5d | min_margin=%+7.2f\n",
                   i, HF1_STRIPS[i].p_lo, HF1_STRIPS[i].q_lo, HF1_STRIPS[i].p_hi, HF1_STRIPS[i].q_hi,
                   HF1_STRIPS[i].lam_start, ok ? "PASS" : "FAIL", sub, boxes, mm);
            fflush(stdout);
            fesetround(FE_UPWARD);
        }
    }

    fesetround(FE_TONEAREST);
    int total_fail = 0, total_sub = 0, total_boxes = 0;
    double global_min_margin = 1e30;
    for (int i = 0; i < 27; i++) {
        total_fail += results[i].failed;
        total_sub += results[i].sub_strips;
        total_boxes += results[i].total_boxes;
        if (results[i].min_margin < global_min_margin) global_min_margin = results[i].min_margin;
    }

    FILE *fp = fopen(out_json, "w");
    if (!fp) {
        fprintf(stderr, "FATAL: cannot open %s\n", out_json);
        return 1;
    }
    fprintf(fp, "{\n");
    fprintf(fp, "  \"certificate\": \"polya_3d_prolate_compact_grid_cert\",\n");
    fprintf(fp, "  \"status\": \"%s\",\n", total_fail == 0 ? "CERTIFIED" : "FAILED");
    fprintf(fp, "  \"lam_min\": 9.86,\n");
    fprintf(fp, "  \"rho_min_frac\": \"1/50\",\n");
    fprintf(fp, "  \"rho_max_frac\": \"49/50\",\n");
    fprintf(fp, "  \"total_strips\": 27,\n");
    fprintf(fp, "  \"total_sub_strips\": %d,\n", total_sub);
    fprintf(fp, "  \"total_boxes\": %d,\n", total_boxes);
    fprintf(fp, "  \"failures\": %d,\n", total_fail);
    fprintf(fp, "  \"global_min_margin\": %.6f,\n", global_min_margin);
    fprintf(fp, "  \"strips\": [\n");
    for (int i = 0; i < 27; i++) {
        fprintf(fp, "    {\"rho_lo_frac\": \"%d/%d\", \"rho_hi_frac\": \"%d/%d\", \"lam_min\": 9.86, \"lam_max\": %.1f, \"sub_strips\": %d, \"boxes\": %d, \"min_margin\": %.6f, \"failures\": %d}%s\n",
                HF1_STRIPS[i].p_lo, HF1_STRIPS[i].q_lo, HF1_STRIPS[i].p_hi, HF1_STRIPS[i].q_hi,
                HF1_STRIPS[i].lam_start, results[i].sub_strips, results[i].total_boxes,
                results[i].min_margin, results[i].failed, (i == 26) ? "" : ",");
    }
    fprintf(fp, "  ]\n");
    fprintf(fp, "}\n");
    fclose(fp);

    printf("\nSUMMARY: failures=%d, total_sub_strips=%d, total_boxes=%d, global_min_margin=%+.4f\n",
           total_fail, total_sub, total_boxes, global_min_margin);
    return (total_fail == 0) ? 0 : 1;
}
