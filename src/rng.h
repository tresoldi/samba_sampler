/* The random number generator: xoshiro256** seeded through splitmix64. */
#ifndef SB_RNG_H
#define SB_RNG_H

#include <stddef.h>
#include <stdint.h>

typedef struct sbi_rng {
    uint64_t s[4];
} sbi_rng;

void sbi_rng_seed(sbi_rng *r, uint64_t seed);
uint64_t sbi_rng_next(sbi_rng *r);
/* Uniform on [0, n), without bias (Lemire's method with rejection); n > 0. */
uint64_t sbi_rng_below(sbi_rng *r, uint64_t n);
/* Uniform on [0, 1), 53 bits. */
double sbi_rng_unit(sbi_rng *r);
/* Moves a uniformly random selection of k of the n items to the front (partial Fisher-Yates). */
void sbi_rng_select(sbi_rng *r, size_t *items, size_t n, size_t k);

#endif
