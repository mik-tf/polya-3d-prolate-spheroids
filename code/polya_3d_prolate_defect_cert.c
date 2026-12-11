/* polya_3d_prolate_defect_cert.c
 *
 * Langer-shift defect bound of this paper (Remark 5.2) for the 3D prolate
 * radial operator, integer order m = 1, 2, 3, ...  (m = 1 checked explicitly).
 *
 * Statement certified.  For real m >= 1 (x = 1/m in (0, 1]):
 *     B(m) := (m - sqrt(m^2 - 1/4)) + 1/(8 sqrt(m^2 + m/2)) < 1/(4 m),
 * equivalently  m B(m) = 1/(4(1 + sqrt(1 - x^2/4))) + 1/(8 sqrt(1 + x/2)) < 1/4.
 * Together with the analytic steps (0)-(4) of Remark 5.2 (min-max floor
 * Lam >= m(m+1) from the c = 0 Legendre spectrum (m+k)(m+k+1), tangent-line
 * bounds Q <= 1/(2M), P <= 1/(2 sqrt h), h >= m^2 + m/2) this gives
 * D_{m,k}(c) <= B(m) < 1/(4 m) for every integer m >= 1.
 *
 * Checks, all in IEEE double with FE_UPWARD and the negation trick for downward
 * rounding (no libm beyond sqrt, correctly rounded in the current mode by IEEE 754):
 *  (A1) analytic tail: 32 (1/56 + 3/256) < 1 (x0 = 1), which with
 *       m B <= 1/(8 - x^2) + 1/8 - x/32 + 3 x^2/256 (from 1 + sqrt(1-y) >= 2 - y and
 *       (1+t)^(-1/2) <= 1 - t/2 + 3t^2/8, t >= 0) gives m B < 1/4 on all x in (0, 1].
 *  (A2) cell sweep on x in [2^-40, 1]: geometric cells, endpoint monotonicity
 *       (first term increasing in x, second decreasing), upper bound < 1/4.
 *  (B)  step (4) floor: m^2 + m/2 <= (m(m+1) + m^2)/2 and 2 m^2 >= m^2 + m/2,
 *       checked on the integer lattice m = 1 .. 10^6 in exact double arithmetic.
 *  (M1) explicit m = 1 (x = 1): upper bound of B(1) = 1 - sqrt(3)/2 + 1/(8 sqrt(3/2))
 *       is < 1/4; also m = 2, 3 point values.
 *
 * Output: JSON on stdout. Build:
 *   cc -std=c99 -O0|-O2 -frounding-math -fno-fast-math -ffp-contract=off -mno-fma \
 *      polya_3d_prolate_defect_cert.c -lm
 * Signed-by: mik-tf <mik-tf@noreply.invalid>
 */
#include <fenv.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#pragma STDC FENV_ACCESS ON

static volatile double vz = 0.0;
/* all arithmetic below runs in FE_UPWARD */
static double up_add(double a, double b) { return a + b + vz; }
static double dn_add(double a, double b) { return -((-a) + (-b) + vz); }
static double up_sub(double a, double b) { return a - b + vz; }
static double dn_sub(double a, double b) { return -((b - a) + vz); }
static double up_mul(double a, double b) { return a * b + vz; }
static double dn_mul(double a, double b) { return -(((-a) * b) + vz); }
static double up_div(double a, double b) { return a / b + vz; } /* b > 0 */
static double dn_div(double a, double b) { return -(((-a) / b) + vz); }
static double up_sqrt(double a) { return sqrt(a + vz); }
static double dn_sqrt(double a)
{ /* a >= 0: s >= sqrt(a) so a/s <= sqrt(a) */
    if (a <= 0.0) return 0.0;
    double s = up_sqrt(a);
    return dn_div(a, s);
}

/* upper bound of nu B at x in [xl, xh], 0 < xl <= xh <= 2 */
static double nuB_up(double xl, double xh)
{
    /* term1 = 1/(4 (1 + sqrt(1 - x^2/4))) increasing in x: evaluate at xh, lower the denominator */
    double y = up_div(up_mul(xh, xh), 4.0);
    double r = dn_sqrt(dn_sub(1.0, y));
    double t1 = up_div(1.0, dn_mul(4.0, dn_add(1.0, r)));
    /* term2 = 1/(8 sqrt(1 + x/2)) decreasing in x: evaluate at xl */
    double s = dn_sqrt(dn_add(1.0, dn_div(xl, 2.0)));
    double t2 = up_div(1.0, dn_mul(8.0, s));
    return up_add(t1, t2);
}

/* lower bound of nu B at a single x */
static double nuB_dn(double x)
{
    double y = dn_div(dn_mul(x, x), 4.0);
    double r = up_sqrt(up_sub(1.0, y));
    double t1 = dn_div(1.0, up_mul(4.0, up_add(1.0, r)));
    double s = up_sqrt(up_add(1.0, up_div(x, 2.0)));
    double t2 = dn_div(1.0, up_mul(8.0, s));
    return dn_add(t1, t2);
}

int main(int argc, char **argv)
{
    (void)argc; (void)argv;
    if (fesetround(FE_UPWARD) != 0) { fprintf(stderr, "fesetround failed\n"); return 2; }
    int ok = 1;

    /* sanity of directed rounding */
    double third_up = up_div(1.0, 3.0), third_dn = dn_div(1.0, 3.0);
    int rnd_ok = (third_up > third_dn);
    ok &= rnd_ok;

    /* (A1) analytic tail at x0 = 1: 32 (1/(8 (8 - 1)) + 3/256) < 1 */
    double a1 = up_mul(32.0, up_add(up_div(1.0, 56.0), up_div(3.0, 256.0)));
    int a1_ok = (a1 < 1.0);
    ok &= a1_ok;

    /* (A2) cell sweep on [2^-40, 1] */
    double xlo = 1.0;
    for (int i = 0; i < 40; i++) xlo *= 0.5;           /* 2^-40 exact */
    double xhi = 1.0;
    double ratio = 1.001;
    long ncell = 0;
    double worst = 0.0, worst_x = 0.0;
    int a2_ok = 1;
    double a = xlo;
    while (a < xhi) {
        double b = up_mul(a, ratio);
        if (b > xhi) b = xhi;
        double u = nuB_up(a, b);
        double gap = dn_sub(0.25, u);
        if (!(u < 0.25)) a2_ok = 0;
        if (ncell == 0 || gap < worst) { worst = gap; worst_x = a; }
        a = b;
        ncell++;
    }
    ok &= a2_ok;

    /* (B) step (4) floor on the integer lattice m = 1 .. 10^6 (exact in double) */
    int b_ok = 1;
    for (long k = 1; k <= 1000000; k++) {
        double m = (double)k;
        double lhs = m * m + m / 2.0;
        double rhs1 = (m * (m + 1.0) + m * m) / 2.0;
        double rhs2 = 2.0 * m * m;
        if (!(lhs <= rhs1) || !(lhs <= rhs2)) { b_ok = 0; break; }
    }
    ok &= b_ok;

    /* (M1) explicit m = 1, 2, 3 */
    double mB1_hi = nuB_up(1.0, 1.0), mB1_lo = nuB_dn(1.0);
    double mB2_hi = nuB_up(0.5, 0.5);
    double x3 = up_div(1.0, 3.0), x3l = dn_div(1.0, 3.0);
    double mB3_hi = nuB_up(x3l, x3);
    int m1_ok = (mB1_hi < 0.25) && (mB1_lo <= mB1_hi) && (mB1_hi < 0.2361) && (mB1_lo > 0.2360);
    int m23_ok = (mB2_hi < 0.25) && (mB3_hi < 0.25);
    ok &= m1_ok; ok &= m23_ok;
    double m1_margin = dn_sub(0.25, mB1_hi);

    printf("{\n");
    printf("  \"certificate\": \"polya_3d_prolate_defect_cert\",\n");
    printf("  \"statement\": \"m*B(m) < 1/4 for all real m >= 1 (x=1/m in (0,1]); m = 1 checked explicitly\",\n");
    printf("  \"rounding_selftest\": %s,\n", rnd_ok ? "true" : "false");
    printf("  \"A1_tail_value_at_x0_1\": %.17g,\n", a1);
    printf("  \"A1_ok\": %s,\n", a1_ok ? "true" : "false");
    printf("  \"A2_x_lo\": %.17g,\n", xlo);
    printf("  \"A2_x_hi\": %.17g,\n", xhi);
    printf("  \"A2_ratio\": %.17g,\n", ratio);
    printf("  \"A2_cells\": %ld,\n", ncell);
    printf("  \"A2_worst_margin_lb\": %.17g,\n", worst);
    printf("  \"A2_worst_x\": %.17g,\n", worst_x);
    printf("  \"A2_ok\": %s,\n", a2_ok ? "true" : "false");
    printf("  \"B_floor_lattice_max_m\": 1000000,\n");
    printf("  \"B_ok\": %s,\n", b_ok ? "true" : "false");
    printf("  \"m1_B_lower\": %.17g,\n", mB1_lo);
    printf("  \"m1_B_upper\": %.17g,\n", mB1_hi);
    printf("  \"m1_margin_to_quarter_lb\": %.17g,\n", m1_margin);
    printf("  \"m1_ok\": %s,\n", m1_ok ? "true" : "false");
    printf("  \"m2_mB_upper\": %.17g,\n", mB2_hi);
    printf("  \"m3_mB_upper\": %.17g,\n", mB3_hi);
    printf("  \"all_ok\": %s,\n", ok ? "true" : "false");
    printf("  \"PASS\": %s\n", ok ? "true" : "false");
    printf("}\n");
    return ok ? 0 : 1;
}
