/* Parameters: the keys a request understands, their defaults and checks. */
#ifndef SB_PARAMS_H
#define SB_PARAMS_H

#include "core.h"

typedef enum sbi_key {
    SBI_STRATEGY,
    SBI_K,
    SBI_SAMPLES,
    SBI_SEED,
    SBI_IDS,
    SBI_EXCLUDE,
    SBI_REQUIRE,
    SBI_WHERE,
    SBI_MAX_PER_GENUS,
    SBI_MAX_PER_FAMILY,
    SBI_GENUS,
    SBI_FAMILY,
    SBI_MACROAREA,
    SBI_TREE,
    SBI_BETWEEN,
    SBI_DISTANCE,
    SBI_SCALING,
    SBI_CANDIDATES,
    SBI_POOL,
    SBI_BASELINE,
    SBI_MAX_USES,
    SBI_STRATUM,
    SBI_ALLOCATION,
    SBI_QUOTA_MIN,
    SBI_CELL,
    SBI_WEIGHTING,
    SBI_TEST,
    SBI_AREAS,
    SBI_NKEYS
} sbi_key;

struct sb_params {
    char *value[SBI_NKEYS]; /* NULL: the default */
};

const char *sbi_key_name(sbi_key k);
/* The value in effect: as set, or the default. */
const char *sbi_param(const sb_params *p, sbi_key k);

#endif
