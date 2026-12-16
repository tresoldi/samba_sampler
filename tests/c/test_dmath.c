#include <math.h>

#include "check.h"
#include "dmath.h"
#include "samba.h"

int main(void) {
    int i;
    double worst = 0.0;
    for (i = -100000; i <= 100000; i++) {
        double x = (double)i * (6.283185307179586 / 100000.0);
        double ds = fabs(sbi_sin(x) - sin(x)), dc = fabs(sbi_cos(x) - cos(x));
        if (ds > worst) worst = ds;
        if (dc > worst) worst = dc;
    }
    CHECK(worst <= 2.3e-16);
    worst = 0.0;
    for (i = -100000; i <= 100000; i++) {
        double x = (double)i / 100000.0, d = fabs(sbi_asin(x) - asin(x));
        if (d > worst) worst = d;
    }
    CHECK(worst <= 4.5e-16);
    /* London to Paris, about 343.5 km; antipodes, half the circumference */
    CHECK_NEAR(sb_great_circle_km(51.5074, -0.1278, 48.8566, 2.3522), 343.56, 0.05);
    CHECK_NEAR(sb_great_circle_km(0, 0, 0, 180), 3.141592653589793 * 6371.0088, 1e-6);
    CHECK(sb_great_circle_km(10, 20, 10, 20) == 0.0);
    /* Bits fixed on every platform: a change here breaks reproducibility. */
    {
        volatile double d = sb_great_circle_km(59.8586, 17.6389, -33.8688, 151.2093);
        CHECK(d == 15599.763981533932 || (fprintf(stderr, "Uppsala-Sydney %.17g\n", d), 0));
    }
    DONE();
}
