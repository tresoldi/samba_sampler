#include "dmath.h"

#include <math.h>

/* fdlibm k_sin.c / k_cos.c: the kernels on [-pi/4, pi/4]. */
static const double S1 = -1.66666666666666324348e-01, S2 = 8.33333333332248946124e-03,
                    S3 = -1.98412698298579493134e-04, S4 = 2.75573137070700676789e-06,
                    S5 = -2.50507602534068634195e-08, S6 = 1.58969099521155010221e-10;
static const double C1 = 4.16666666666666019037e-02, C2 = -1.38888888888741095749e-03,
                    C3 = 2.48015872894767294178e-05, C4 = -2.75573143513906633035e-07,
                    C5 = 2.08757232129817482790e-09, C6 = -1.13596475577881948265e-11;

static double kernel_sin(double x, double y) {
    double z = x * x, v = z * x;
    double r = S2 + z * (S3 + z * (S4 + z * (S5 + z * S6)));
    return x - ((z * (0.5 * y - v * r) - y) - v * S1);
}

static double kernel_cos(double x, double y) {
    double z = x * x;
    double r = z * (C1 + z * (C2 + z * (C3 + z * (C4 + z * (C5 + z * C6)))));
    double hz = 0.5 * z, w = 1.0 - hz;
    return w + (((1.0 - w) - hz) + (z * r - x * y));
}

/* Cody-Waite reduction by pi/2 in three parts (fdlibm e_rem_pio2.c), ample for |x| <= 2*pi. */
static const double INVPIO2 = 6.36619772367581382433e-01, PIO2_1 = 1.57079632673412561417e+00,
                    PIO2_1T = 6.07710050650619224932e-11, PIO2_2 = 6.07710050630396597660e-11,
                    PIO2_2T = 2.02226624879595063154e-21, PIO2_3 = 2.02226624871116645580e-21,
                    PIO2_3T = 8.47842766036889956997e-32;

static int reduce(double x, double *y0, double *y1) {
    double fn = x * INVPIO2;
    double r, w, t;
    int n;
    fn = fn < 0 ? -floor(-fn + 0.5) : floor(fn + 0.5);
    n = (int)fn;
    /* PIO2_1T = PIO2_2 + PIO2_2T, PIO2_2T = PIO2_3 + PIO2_3T: both refinements, always */
    (void)PIO2_1T;
    r = x - fn * PIO2_1;
    t = r;
    w = fn * PIO2_2;
    r = t - w;
    w = fn * PIO2_2T - ((t - r) - w);
    t = r;
    w = fn * PIO2_3;
    r = t - w;
    w = fn * PIO2_3T - ((t - r) - w);
    *y0 = r - w;
    *y1 = (r - *y0) - w;
    return n;
}

double sbi_sin(double x) {
    double y0, y1;
    int n;
    if (fabs(x) <= 7.85398163397448278999e-01) return kernel_sin(x, 0.0);
    n = reduce(x, &y0, &y1);
    switch (n & 3) {
    case 0: return kernel_sin(y0, y1);
    case 1: return kernel_cos(y0, y1);
    case 2: return -kernel_sin(y0, y1);
    default: return -kernel_cos(y0, y1);
    }
}

double sbi_cos(double x) {
    double y0, y1;
    int n;
    if (fabs(x) <= 7.85398163397448278999e-01) return kernel_cos(x, 0.0);
    n = reduce(x, &y0, &y1);
    switch (n & 3) {
    case 0: return kernel_cos(y0, y1);
    case 1: return -kernel_sin(y0, y1);
    case 2: return -kernel_cos(y0, y1);
    default: return kernel_sin(y0, y1);
    }
}

/* fdlibm e_asin.c, without the bit manipulation of its fast paths. */
static const double PIO2_HI = 1.57079632679489655800e+00, PIO2_LO = 6.12323399573676603587e-17,
                    PIO4_HI = 7.85398163397448278999e-01, PS0 = 1.66666666666666657415e-01,
                    PS1 = -3.25565818622400915405e-01, PS2 = 2.01212532134862925881e-01,
                    PS3 = -4.00555345006794114027e-02, PS4 = 7.91534994289814532176e-04,
                    PS5 = 3.47933107596021167570e-05, QS1 = -2.40339491173441421878e+00,
                    QS2 = 2.02094576023350569471e+00, QS3 = -6.88283971605453293030e-01,
                    QS4 = 7.70381505559019352791e-02;

static double rational(double t) {
    double p = t * (PS0 + t * (PS1 + t * (PS2 + t * (PS3 + t * (PS4 + t * PS5)))));
    double q = 1.0 + t * (QS1 + t * (QS2 + t * (QS3 + t * QS4)));
    return p / q;
}

double sbi_asin(double x) {
    double ax = fabs(x), t, w, s, r, res;
    if (ax >= 1.0) return x > 0 ? PIO2_HI + PIO2_LO : -(PIO2_HI + PIO2_LO);
    if (ax < 0.5) {
        if (ax < 1e-8) return x;
        t = x * x;
        return x + x * rational(t);
    }
    w = 1.0 - ax;
    t = w * 0.5;
    r = rational(t);
    s = sqrt(t);
    if (ax >= 0.975) {
        res = PIO2_HI - (2.0 * (s + s * r) - PIO2_LO);
    } else {
        /* df: s truncated to a multiple of 2^-26 (s < 0.5, so at most 25 bits: df * df is exact) */
        double df = ldexp(floor(ldexp(s, 26)), -26), c, p, q;
        c = (t - df * df) / (s + df);
        p = 2.0 * s * r - (PIO2_LO - 2.0 * c);
        q = PIO4_HI - 2.0 * df;
        res = PIO4_HI - (p - q);
    }
    return x > 0 ? res : -res;
}
