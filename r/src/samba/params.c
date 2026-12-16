#include "params.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef enum kind { TEXT, COUNT, SEED, FRACTION, CHOICE, BETWEEN, DEGREES } kind;

typedef struct spec {
    const char *name;
    const char *fallback;
    kind type;
    const char *choices; /* for CHOICE: "|a|b|c|" */
} spec;

/* The order here is the order of the recipe. */
static const spec SPECS[SBI_NKEYS] = {
    {"strategy", "random", CHOICE,
     "|random|genus|family|greedy-pd|maxmin|samba|samba-progressive|weighted|grid|quota|gm|dv|perkins|"},
    {"k", "0", COUNT, NULL},
    {"samples", "1", COUNT, NULL},
    {"seed", "0", SEED, NULL},
    {"ids", "", TEXT, NULL},
    {"exclude", "", TEXT, NULL},
    {"require", "", TEXT, NULL},
    {"where", "", TEXT, NULL},
    {"max_per_genus", "0", COUNT, NULL},
    {"max_per_family", "0", COUNT, NULL},
    {"genus", "genus", TEXT, NULL},
    {"family", "family", TEXT, NULL},
    {"macroarea", "macroarea", TEXT, NULL},
    {"tree", "", TEXT, NULL},
    {"between", "root", BETWEEN, NULL},
    {"distance", "tree", TEXT, NULL},
    {"scaling", "max", CHOICE, "|max|quantile|zscore|"},
    {"candidates", "1000", COUNT, NULL},
    {"pool", "0.1", FRACTION, NULL},
    {"baseline", "0", COUNT, NULL},
    {"max_uses", "0", COUNT, NULL},
    {"stratum", "macroarea", TEXT, NULL},
    {"allocation", "genera", CHOICE, "|languages|genera|equal|"},
    {"quota_min", "0", COUNT, NULL},
    {"cell", "10", DEGREES, NULL},
    {"weighting", "gsc", CHOICE, "|genus|family|gsc|"},
    {"test", "", TEXT, NULL},
    {"areas", "dryer_area", TEXT, NULL},
};

const char *sbi_key_name(sbi_key k) { return SPECS[k].name; }

const char *sbi_param(const sb_params *p, sbi_key k) {
    return p && p->value[k] ? p->value[k] : SPECS[k].fallback;
}

sb_params *sb_params_new(void) { return sbi_calloc(1, sizeof(sb_params)); }

void sb_params_free(sb_params *p) {
    int k;
    if (!p) return;
    for (k = 0; k < SBI_NKEYS; k++) free(p->value[k]);
    free(p);
}

static bool has_choice(const char *choices, const char *value) {
    size_t n = strlen(value);
    const char *p = choices;
    while ((p = strstr(p, value)) != NULL) {
        if (p[-1] == '|' && p[n] == '|') return true;
        p++;
    }
    return false;
}

sb_status sb_params_set(sb_params *p, const char *key, const char *value, sb_error *err) {
    int k;
    char *copy;
    if (!p || !key || !value) return sbi_fail(err, SB_ERR_ARGUMENT, "no parameters, key or value");
    for (k = 0; k < SBI_NKEYS; k++)
        if (strcmp(SPECS[k].name, key) == 0) break;
    if (k == SBI_NKEYS) return sbi_fail(err, SB_ERR_UNKNOWN, "unknown parameter %s", key);
    if (strchr(value, ';') || strchr(value, '\n') || strchr(value, '\t'))
        return sbi_fail(err, SB_ERR_PARSE, "%s: no ';', tab or line break in a value", key);
    switch (SPECS[k].type) {
    case COUNT: {
        uint64_t v;
        if (!sbi_parse_u64(value, strlen(value), &v) || v > 100000000ULL)
            return sbi_fail(err, SB_ERR_PARSE, "%s must be a whole number, not %s", key, value);
        break;
    }
    case FRACTION: {
        double v;
        if (!sbi_parse_double(value, strlen(value), &v) || !(v > 0.0 && v <= 1.0))
            return sbi_fail(err, SB_ERR_PARSE, "%s must be in (0, 1], not %s", key, value);
        break;
    }
    case CHOICE:
        if (!*value || !has_choice(SPECS[k].choices, value))
            return sbi_fail(err, SB_ERR_PARSE, "%s cannot be %s", key, value);
        break;
    case BETWEEN: {
        double v;
        if (strcmp(value, "root") != 0 &&
            (!sbi_parse_double(value, strlen(value), &v) || !(v >= 0.0) || v == HUGE_VAL))
            return sbi_fail(err, SB_ERR_PARSE, "between must be root or a number >= 0, not %s", value);
        break;
    }
    case DEGREES: {
        double v;
        if (!sbi_parse_double(value, strlen(value), &v) || !(v >= 0.5 && v <= 90.0))
            return sbi_fail(err, SB_ERR_PARSE, "%s must be between 0.5 and 90 degrees, not %s", key, value);
        break;
    }
    case SEED:
        if (!*value) return sbi_fail(err, SB_ERR_PARSE, "the seed is empty");
        break;
    case TEXT:
        break;
    }
    copy = sbi_strdup(value);
    if (!copy) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    free(p->value[k]);
    p->value[k] = copy;
    return SB_OK;
}

const char *sb_params_get(const sb_params *p, const char *key) {
    int k;
    if (!p || !key) return NULL;
    for (k = 0; k < SBI_NKEYS; k++)
        if (strcmp(SPECS[k].name, key) == 0) return p->value[k];
    return NULL;
}
