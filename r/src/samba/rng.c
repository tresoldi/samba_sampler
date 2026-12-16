#include "rng.h"

#include "samba.h"

static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

void sbi_rng_seed(sbi_rng *r, uint64_t seed) {
    int i;
    for (i = 0; i < 4; i++) r->s[i] = splitmix64(&seed);
}

static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }

uint64_t sbi_rng_next(sbi_rng *r) {
    uint64_t *s = r->s;
    uint64_t result = rotl(s[1] * 5, 7) * 9;
    uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl(s[3], 45);
    return result;
}

/* The high and low 64 bits of a 64 x 64 product, in portable C99. */
static void mul128(uint64_t a, uint64_t b, uint64_t *hi, uint64_t *lo) {
    uint64_t a0 = a & 0xffffffffULL, a1 = a >> 32, b0 = b & 0xffffffffULL, b1 = b >> 32;
    uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
    uint64_t mid = (p00 >> 32) + (p01 & 0xffffffffULL) + (p10 & 0xffffffffULL);
    *lo = (mid << 32) | (p00 & 0xffffffffULL);
    *hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
}

uint64_t sbi_rng_below(sbi_rng *r, uint64_t n) {
    uint64_t hi, lo;
    mul128(sbi_rng_next(r), n, &hi, &lo);
    if (lo < n) {
        uint64_t threshold = (0 - n) % n;
        while (lo < threshold) mul128(sbi_rng_next(r), n, &hi, &lo);
    }
    return hi;
}

double sbi_rng_unit(sbi_rng *r) { return (double)(sbi_rng_next(r) >> 11) * (1.0 / 9007199254740992.0); }

void sbi_rng_select(sbi_rng *r, size_t *items, size_t n, size_t k) {
    size_t i;
    if (k > n) k = n;
    for (i = 0; i < k; i++) {
        size_t j = i + (size_t)sbi_rng_below(r, (uint64_t)(n - i));
        size_t t = items[i];
        items[i] = items[j];
        items[j] = t;
    }
}

void sb_random_stream(uint64_t seed, uint64_t *out, size_t n) {
    sbi_rng r;
    size_t i;
    sbi_rng_seed(&r, seed);
    for (i = 0; i < n; i++) out[i] = sbi_rng_next(&r);
}
