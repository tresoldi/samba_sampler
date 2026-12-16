#include <math.h>
#include <stdint.h>

#include "check.h"
#include "rng.h"
#include "samba.h"

int main(void) {
    /* Reference values from an independent implementation: python tools/reference_rng.py 0 4 */
    static const uint64_t SEED0[4] = {0x99ec5f36cb75f2b4ULL, 0xbf6e1f784956452aULL, 0x1a5f849d4933e6e0ULL,
                                      0x6aa594f1262d2d2cULL};
    uint64_t out[4];
    sbi_rng r;
    size_t counts[6] = {0}, i, items[10];
    sb_random_stream(0, out, 4);
    for (i = 0; i < 4; i++) CHECK(out[i] == SEED0[i]);
    sbi_rng_seed(&r, 42);
    for (i = 0; i < 60000; i++) counts[sbi_rng_below(&r, 6)]++;
    for (i = 0; i < 6; i++) CHECK(counts[i] > 9500 && counts[i] < 10500);
    for (i = 0; i < 1000; i++) {
        double u = sbi_rng_unit(&r);
        CHECK(u >= 0.0 && u < 1.0);
    }
    for (i = 0; i < 10; i++) items[i] = i;
    sbi_rng_select(&r, items, 10, 10);
    {
        size_t seen = 0;
        for (i = 0; i < 10; i++) seen |= (size_t)1 << items[i];
        CHECK(seen == 0x3ff);
    }
    DONE();
}
