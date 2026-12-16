#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include "check.h"
#include "core.h"

static void parse(const char *s, double expect) {
    double v = 0;
    CHECK(sbi_parse_double(s, strlen(s), &v));
    CHECK(v == expect || (isnan(v) && isnan(expect)));
}

int main(void) {
    double v;
    uint64_t u;
    sbi_index ix;
    static const char *keys[] = {"alpha", "beta", "gamma", "delta", "epsilon"};
    size_t i;
    bool existed;
    parse("0", 0.0);
    parse("1.5", 1.5);
    parse("-0.25", -0.25);
    parse("3.141592653589793", 3.141592653589793);
    parse("0.1", 0.1);
    parse("123456.789", 123456.789);
    parse("1e3", 1000.0);
    parse("2.5E-3", 0.0025);
    parse("-73.0", -73.0);
    parse("6371.0088", 6371.0088);
    parse("0.000000000000000000001", 1e-21);
    parse("1e300", 1e300);
    parse("inf", HUGE_VAL);
    parse("NaN", NAN);
    /* agrees with strtod on many values */
    for (i = 0; i < 20000; i++) {
        char buf[64];
        double x = (double)(i * 7919 % 100003) / 997.0 - 50.0;
        snprintf(buf, sizeof buf, "%.6f", x);
        CHECK(sbi_parse_double(buf, strlen(buf), &v));
        CHECK(v == strtod(buf, NULL));
    }
    CHECK(!sbi_parse_double("", 0, &v));
    CHECK(!sbi_parse_double("1.2.3", 5, &v));
    CHECK(!sbi_parse_double("abc", 3, &v));
    CHECK(!sbi_parse_double("1e", 2, &v));
    CHECK(sbi_parse_u64("18446744073709551615", 20, &u) && u == UINT64_MAX);
    CHECK(!sbi_parse_u64("18446744073709551616", 20, &u));
    CHECK(!sbi_parse_u64("-1", 2, &u));

    CHECK(sbi_index_init(&ix, 1));
    for (i = 0; i < 5; i++) CHECK(sbi_index_put(&ix, keys[i], i, &existed) && !existed);
    CHECK(sbi_index_put(&ix, keys[2], 99, &existed) && existed);
    for (i = 0; i < 5; i++) CHECK(sbi_index_get(&ix, keys[i], strlen(keys[i])) == i);
    CHECK(sbi_index_get(&ix, "alp", 3) == SIZE_MAX);
    CHECK(sbi_index_get(&ix, "alphabet", 8) == SIZE_MAX);
    sbi_index_free(&ix);
    DONE();
}
