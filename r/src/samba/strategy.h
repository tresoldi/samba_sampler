/* The sampling strategies (docs/method/strategies.md). */
#ifndef SB_STRATEGY_H
#define SB_STRATEGY_H

#include "request.h"

/*
 * Draws one sample into `out` (dataset indexes, capacity r->m), setting *n.
 * Strategies read the generator in a fixed order, so the same request and
 * seed give the same sample everywhere.
 */
sb_status sbi_strategy_run(const sbi_request *r, sbi_rng *rng, size_t *out, size_t *n, sb_error *err);

/* A uniformly random sample of k eligible languages within the caps (the baseline of the measures). */
sb_status sbi_strategy_random(const sbi_request *r, sbi_rng *rng, size_t k, size_t *out, size_t *n, sb_error *err);

#endif
