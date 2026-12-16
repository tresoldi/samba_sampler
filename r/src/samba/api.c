/* Entry points: version, statuses, sampling and results. */
#include <stdlib.h>
#include <string.h>

#include "request.h"
#include "strategy.h"

const char *sb_version(void) { return SB_VERSION_STRING; }

const char *sb_status_string(sb_status status) {
    switch (status) {
    case SB_OK: return "ok";
    case SB_ERR_NOMEM: return "out of memory";
    case SB_ERR_ARGUMENT: return "invalid argument";
    case SB_ERR_PARSE: return "malformed input";
    case SB_ERR_UNKNOWN: return "unknown name";
    case SB_ERR_DUPLICATE: return "duplicate";
    case SB_ERR_INFEASIBLE: return "infeasible request";
    case SB_ERR_MISSING: return "missing data";
    }
    return "unknown status";
}

struct sb_result {
    size_t count;
    size_t *size;
    size_t **members;
    char *recipe;
};

void sb_result_free(sb_result *r) {
    size_t i;
    if (!r) return;
    for (i = 0; i < r->count; i++) free(r->members[i]);
    free(r->members);
    free(r->size);
    free(r->recipe);
    free(r);
}

size_t sb_result_count(const sb_result *r) { return r ? r->count : 0; }
size_t sb_result_size(const sb_result *r, size_t s) { return r && s < r->count ? r->size[s] : 0; }
const size_t *sb_result_members(const sb_result *r, size_t s) { return r && s < r->count ? r->members[s] : NULL; }
const char *sb_result_recipe(const sb_result *r) { return r ? r->recipe : NULL; }

sb_status sb_sample(const sb_dataset *ds, const sb_params *p, sb_result **out, sb_error *err) {
    sbi_request r;
    sbi_rng rng;
    sb_result *res;
    size_t *uses = NULL;
    size_t s;
    sb_status st;
    if (!out) return sbi_fail(err, SB_ERR_ARGUMENT, "no output");
    *out = NULL;
    st = sbi_request_init(&r, ds, p, true, err);
    if (st != SB_OK) return st;
    res = sbi_calloc(1, sizeof *res);
    if (res) {
        res->size = sbi_calloc(r.samples, sizeof *res->size);
        res->members = sbi_calloc(r.samples, sizeof *res->members);
    }
    if (!res || !res->size || !res->members) {
        sb_result_free(res);
        sbi_request_free(&r);
        return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    }
    sbi_rng_seed(&rng, r.seed);
    for (s = 0; s < r.samples; s++) {
        res->members[s] = sbi_alloc(r.m ? r.m : 1, sizeof **res->members);
        res->count = s + 1;
        if (!res->members[s]) {
            st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
            break;
        }
        st = sbi_strategy_run(&r, &rng, res->members[s], &res->size[s], err);
        if (st != SB_OK) break;
        /* overlap control: a language in max_uses samples leaves the eligible languages */
        if (r.max_uses) {
            size_t i, kept = 0;
            if (!uses && !(uses = sbi_calloc(ds->n ? ds->n : 1, sizeof *uses))) {
                st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
                break;
            }
            for (i = 0; i < res->size[s]; i++) uses[res->members[s][i]]++;
            for (i = 0; i < r.m; i++)
                if (uses[r.eligible[i]] < r.max_uses) r.eligible[kept++] = r.eligible[i];
            r.m = kept;
        }
    }
    free(uses);
    if (st == SB_OK) {
        res->recipe = r.recipe;
        r.recipe = NULL;
    }
    sbi_request_free(&r);
    if (st != SB_OK) {
        sb_result_free(res);
        return st;
    }
    *out = res;
    return SB_OK;
}
