/* Measures of a sample (docs/method/measures.md). */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "request.h"
#include "strategy.h"

typedef enum measure {
    M_SIZE,
    M_GENERA,
    M_FAMILIES,
    M_MACROAREAS,
    M_GENUS_COVERAGE,
    M_FAMILY_COVERAGE,
    M_MACROAREA_COVERAGE,
    M_GENUS_DUPLICATES,
    M_FAMILY_DUPLICATES,
    M_PD,
    M_MPD,
    M_MNTD,
    M_MPD_WITHIN,
    M_GEO_MEAN,
    M_GEO_MIN,
    M_GEO_MNTD,
    M_SCORE,
    M_SCORE_WITHIN,
    M_COUNT
} measure;

static const char *const NAMES[M_COUNT] = {
    "size",       "genera",       "families",         "macroareas",       "genus_coverage",   "family_coverage",
    "macroarea_coverage", "genus_duplicates", "family_duplicates", "pd", "mpd",           "mntd",
    "mpd_within", "geo_mean_km", "geo_min_km",       "geo_mntd_km",      "score",            "score_within"};

/* Higher is better for the percentile, except for duplicates. */
struct sb_report {
    size_t count;
    char **keys;
    double *values;
};

void sb_report_free(sb_report *r) {
    size_t i;
    if (!r) return;
    for (i = 0; i < r->count; i++) free(r->keys[i]);
    free(r->keys);
    free(r->values);
    free(r);
}

size_t sb_report_count(const sb_report *r) { return r ? r->count : 0; }
const char *sb_report_key(const sb_report *r, size_t i) { return r && i < r->count ? r->keys[i] : NULL; }
double sb_report_value(const sb_report *r, size_t i) { return r && i < r->count ? r->values[i] : NAN; }

typedef struct context {
    const sbi_request *r;
    /* denominators over the universe */
    size_t genera, families, macroareas;
    char **macro_names; /* distinct macroareas of the universe */
    size_t nmacro;
    bool *mark;       /* scratch: tree nodes */
    size_t *seen;     /* scratch: group counts */
    size_t seen_size;
} context;

static bool add_macro(context *c, const char *item, size_t n) {
    size_t i;
    char **grown;
    for (i = 0; i < c->nmacro; i++)
        if (strlen(c->macro_names[i]) == n && memcmp(c->macro_names[i], item, n) == 0) return true;
    grown = realloc(c->macro_names, (c->nmacro + 1) * sizeof *grown);
    if (!grown) return false;
    c->macro_names = grown;
    c->macro_names[c->nmacro] = sbi_strndup(item, n);
    if (!c->macro_names[c->nmacro]) return false;
    c->nmacro++;
    return true;
}

static bool each_macro(context *c, const char *value, bool *hit) {
    const char *p = value;
    if (!value) return true;
    while (*p) {
        const char *end = strchr(p, ';');
        size_t n = end ? (size_t)(end - p) : strlen(p);
        if (n) {
            if (hit) {
                size_t i;
                for (i = 0; i < c->nmacro; i++)
                    if (strlen(c->macro_names[i]) == n && memcmp(c->macro_names[i], p, n) == 0) hit[i] = true;
            } else if (!add_macro(c, p, n)) {
                return false;
            }
        }
        if (!end) break;
        p = end + 1;
    }
    return true;
}

static size_t distinct(context *c, const size_t *group_of, const size_t *s, size_t n) {
    size_t i, count = 0;
    for (i = 0; i < n; i++) {
        size_t g = group_of[s[i]];
        if (g == SIZE_MAX) continue;
        if (c->seen[g] == 0) count++;
        c->seen[g]++;
    }
    for (i = 0; i < n; i++)
        if (group_of[s[i]] != SIZE_MAX) c->seen[group_of[s[i]]] = 0;
    return count;
}

static size_t with_group(const size_t *group_of, const size_t *s, size_t n) {
    size_t i, k = 0;
    for (i = 0; i < n; i++) k += group_of[s[i]] != SIZE_MAX;
    return k;
}

/* both languages in the same family */
static bool same_family(const sbi_request *r, size_t a, size_t b) {
    return r->nfamilies && r->family_of[a] != SIZE_MAX && r->family_of[a] == r->family_of[b];
}

static void measure_all(context *c, const size_t *s, size_t n, double *v) {
    const sbi_request *r = c->r;
    const sb_dataset *ds = r->ds;
    size_t i, j;
    for (i = 0; i < M_COUNT; i++) v[i] = NAN;
    v[M_SIZE] = (double)n;
    if (r->ngenera) {
        size_t g = distinct(c, r->genus_of, s, n);
        v[M_GENERA] = (double)g;
        v[M_GENUS_COVERAGE] = c->genera ? (double)g / (double)c->genera : NAN;
        v[M_GENUS_DUPLICATES] = (double)(with_group(r->genus_of, s, n) - g);
    }
    if (r->nfamilies) {
        size_t f = distinct(c, r->family_of, s, n);
        v[M_FAMILIES] = (double)f;
        v[M_FAMILY_COVERAGE] = c->families ? (double)f / (double)c->families : NAN;
        v[M_FAMILY_DUPLICATES] = (double)(with_group(r->family_of, s, n) - f);
    }
    if (r->macro_col != SIZE_MAX && c->nmacro) {
        bool hit[64] = {false};
        size_t count = 0;
        if (c->nmacro <= 64) {
            for (i = 0; i < n; i++) each_macro(c, ds->values[r->macro_col][s[i]], hit);
            for (i = 0; i < c->nmacro; i++) count += hit[i];
            v[M_MACROAREAS] = (double)count;
            v[M_MACROAREA_COVERAGE] = (double)count / (double)c->nmacro;
        }
    }
    if (r->tree) {
        const sbi_tree *t = r->tree;
        bool all = true;
        for (i = 0; i < n; i++)
            if (t->tip_of[s[i]] < 0) all = false;
        if (all && n) {
            double pd = 0.0, total = 0.0, nn = 0.0;
            for (i = 0; i < n; i++) {
                size_t u = (size_t)t->tip_of[s[i]];
                while (u != 0 && !c->mark[u]) {
                    c->mark[u] = true;
                    pd += sbi_request_branch(r, t, u);
                    u = (size_t)t->parent[u];
                }
            }
            for (i = 0; i < n; i++) {
                size_t u = (size_t)t->tip_of[s[i]];
                while (u != 0 && c->mark[u]) {
                    c->mark[u] = false;
                    u = (size_t)t->parent[u];
                }
            }
            v[M_PD] = pd;
            if (n >= 2) {
                double within = 0.0;
                size_t pairs = 0;
                for (i = 0; i < n; i++) {
                    double nearest = HUGE_VAL;
                    for (j = 0; j < n; j++) {
                        double d;
                        if (i == j) continue;
                        d = sbi_request_patristic(r, t, s[i], s[j]);
                        if (j > i) {
                            total += d;
                            if (same_family(r, s[i], s[j])) {
                                within += d;
                                pairs++;
                            }
                        }
                        if (d < nearest) nearest = d;
                    }
                    nn += nearest;
                }
                v[M_MPD] = total / ((double)n * (double)(n - 1) / 2.0);
                v[M_MNTD] = nn / (double)n;
                if (pairs) v[M_MPD_WITHIN] = within / (double)pairs;
            }
        }
    }
    {
        bool all = n >= 2;
        for (i = 0; i < n; i++)
            if (isnan(ds->lat[s[i]])) all = false;
        if (all) {
            double total = 0.0, min = HUGE_VAL, nn = 0.0;
            for (i = 0; i < n; i++) {
                double nearest = HUGE_VAL;
                for (j = 0; j < n; j++) {
                    double d;
                    if (i == j) continue;
                    d = sbi_geo_distance(ds, s[i], s[j]);
                    if (j > i) {
                        total += d;
                        if (d < min) min = d;
                    }
                    if (d < nearest) nearest = d;
                }
                nn += nearest;
            }
            v[M_GEO_MEAN] = total / ((double)n * (double)(n - 1) / 2.0);
            v[M_GEO_MIN] = min;
            v[M_GEO_MNTD] = nn / (double)n;
        }
    }
    if (r->nsources && n >= 2) {
        bool all = true;
        for (i = 0; i < n; i++)
            if (!sbi_request_has_distance(r, s[i])) all = false;
        if (all) {
            double total = 0.0, within = 0.0;
            size_t pairs = 0;
            for (i = 0; i < n; i++)
                for (j = i + 1; j < n; j++) {
                    double d = sbi_request_distance(r, s[i], s[j]);
                    total += d;
                    if (same_family(r, s[i], s[j])) {
                        within += d;
                        pairs++;
                    }
                }
            v[M_SCORE] = total / ((double)n * (double)(n - 1) / 2.0);
            if (pairs) v[M_SCORE_WITHIN] = within / (double)pairs;
        }
    }
}

static bool push(sb_report *rep, size_t *cap, const char *key, double value);

/*
 * Dryer's (1989, 1992) test of a yes/no column (1 or 0; other values are
 * ignored) over large areas: in each area, the genera of the sample with a
 * language that has the type and those with one that lacks it (a genus can
 * count for both). An area conforms if the first outnumber the second, and
 * goes against it if fewer; the sign test gives the one-sided probability of
 * at least that many conforming areas among those that are not tied.
 */
static sb_status dryer_test(const sbi_request *r, const sb_params *p, const size_t *s, size_t n, sb_report *rep,
                            size_t *cap, sb_error *err) {
    const sb_dataset *ds = r->ds;
    const char *test = sbi_param(p, SBI_TEST), *areas = sbi_param(p, SBI_AREAS);
    size_t tcol = sbi_dataset_column(ds, test), *area_of = NULL, narea = 0, i, j, a;
    size_t *yes = NULL, *no = NULL, counted = 0, conform = 0, against = 0;
    char **names = NULL, key[300];
    double share = 0.0, pval = 0.0, term;
    sb_status st;
    if (!*test) return SB_OK;
    if (tcol == SIZE_MAX) return sbi_fail(err, SB_ERR_MISSING, "no column %s to test", test);
    if (sbi_dataset_column(ds, areas) == SIZE_MAX) return sbi_fail(err, SB_ERR_MISSING, "no area column %s", areas);
    st = sbi_first_item_groups(ds, areas, &area_of, &names, &narea, err);
    if (st != SB_OK) goto done;
    yes = sbi_calloc(narea + 1, sizeof *yes);
    no = sbi_calloc(narea + 1, sizeof *no);
    if (!yes || !no) goto nomem;
    /* each (area, genus) once, at its first language in the sample; a language without a genus is its own */
    for (i = 0; i < n; i++) {
        size_t g = r->genus_of[s[i]];
        bool first = true, has = false, lacks = false;
        a = area_of[s[i]];
        if (a == SIZE_MAX) continue;
        for (j = 0; j < i && first; j++)
            if (area_of[s[j]] == a && g != SIZE_MAX && r->genus_of[s[j]] == g) first = false;
        if (!first) continue;
        for (j = i; j < n; j++) {
            const char *v;
            if (j != i && (g == SIZE_MAX || area_of[s[j]] != a || r->genus_of[s[j]] != g)) continue;
            v = ds->values[tcol][s[j]];
            if (v && strcmp(v, "1") == 0) has = true;
            if (v && strcmp(v, "0") == 0) lacks = true;
        }
        yes[a] += has;
        no[a] += lacks;
    }
    for (a = 0; a < narea; a++) {
        if (!yes[a] && !no[a]) continue;
        counted++;
        share += (double)yes[a] / (double)(yes[a] + no[a]);
        conform += yes[a] > no[a];
        against += yes[a] < no[a];
    }
    /* P(X >= conform), X ~ Binomial(conform + against, 1/2) */
    {
        size_t m = conform + against, x;
        term = 1.0;
        for (x = 0; x < m; x++) term *= 0.5;
        for (x = 0; x <= m; x++) {
            if (x >= conform) pval += term;
            term = term * (double)(m - x) / (double)(x + 1);
        }
    }
    if (!push(rep, cap, "dryer_areas", (double)counted) || !push(rep, cap, "dryer_conforming", (double)conform) ||
        !push(rep, cap, "dryer_against", (double)against) || !push(rep, cap, "dryer_p", conform + against ? pval : NAN) ||
        !push(rep, cap, "dryer_proportion", counted ? share / (double)counted : NAN))
        goto nomem;
    for (a = 0; a < narea; a++) {
        snprintf(key, sizeof key, "dryer_yes:%s", names[a]);
        if (!push(rep, cap, key, (double)yes[a])) goto nomem;
        snprintf(key, sizeof key, "dryer_no:%s", names[a]);
        if (!push(rep, cap, key, (double)no[a])) goto nomem;
    }
    goto done;
nomem:
    st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
done:
    for (i = 0; i < narea; i++) free(names[i]);
    free(names);
    free(area_of);
    free(yes);
    free(no);
    return st;
}

static bool push(sb_report *rep, size_t *cap, const char *key, double value) {
    if (!sbi_reserve((void **)&rep->keys, cap, rep->count + 1, sizeof *rep->keys)) return false;
    {
        double *vals = realloc(rep->values, *cap * sizeof *vals);
        if (!vals) return false;
        rep->values = vals;
    }
    rep->keys[rep->count] = sbi_strdup(key);
    if (!rep->keys[rep->count]) return false;
    rep->values[rep->count++] = value;
    return true;
}

sb_status sb_evaluate(const sb_dataset *ds, const sb_params *p, const size_t *members, size_t n, sb_report **out,
                      sb_error *err) {
    sbi_request r;
    context c;
    sb_report *rep = NULL;
    double v[M_COUNT];
    size_t i, cap = 0;
    sb_status st;
    if (!out) return sbi_fail(err, SB_ERR_ARGUMENT, "no output");
    *out = NULL;
    if (!members && n) return sbi_fail(err, SB_ERR_ARGUMENT, "no members");
    for (i = 0; ds && i < n; i++)
        if (members[i] >= ds->n) return sbi_fail(err, SB_ERR_ARGUMENT, "member %zu is not in the dataset", i);
    st = sbi_request_init(&r, ds, p, false, err);
    if (st != SB_OK) return st;
    /* the baseline draws from the universe with the caps, like strategy=random */
    memset(&c, 0, sizeof c);
    c.r = &r;
    c.seen_size = (r.ngenera > r.nfamilies ? r.ngenera : r.nfamilies) + 1;
    c.seen = sbi_calloc(c.seen_size, sizeof *c.seen);
    c.mark = r.tree ? sbi_calloc(r.tree->nodes, sizeof *c.mark) : NULL;
    rep = sbi_calloc(1, sizeof *rep);
    if (!c.seen || (r.tree && !c.mark) || !rep) goto nomem;
    c.genera = distinct(&c, r.genus_of, r.universe, r.nuniverse);
    c.families = distinct(&c, r.family_of, r.universe, r.nuniverse);
    if (r.macro_col != SIZE_MAX)
        for (i = 0; i < r.nuniverse; i++)
            if (!each_macro(&c, ds->values[r.macro_col][r.universe[i]], NULL)) goto nomem;
    measure_all(&c, members, n, v);
    for (i = 0; i < M_COUNT; i++)
        if (!push(rep, &cap, NAMES[i], v[i])) goto nomem;
    {
        size_t outside = 0, j;
        bool *in = sbi_calloc(ds->n, sizeof *in);
        if (!in) goto nomem;
        for (j = 0; j < r.nuniverse; j++) in[r.universe[j]] = true;
        for (j = 0; j < n; j++) outside += !in[members[j]];
        free(in);
        if (!push(rep, &cap, "outside_universe", (double)outside)) goto nomem;
    }
    st = dryer_test(&r, p, members, n, rep, &cap, err);
    if (st != SB_OK) goto fail;
    if (r.baseline) {
        /* percentiles against random samples of the same size from the same universe */
        size_t below[M_COUNT] = {0}, equal[M_COUNT] = {0}, valid[M_COUNT] = {0}, b, k;
        size_t *sample = sbi_alloc(n ? n : 1, sizeof *sample), got;
        double bv[M_COUNT];
        sbi_rng rng;
        if (!sample) goto nomem;
        /* the random strategy draws from `eligible`; for evaluation it is the universe */
        sbi_rng_seed(&rng, r.seed);
        for (b = 0; b < r.baseline; b++) {
            st = sbi_strategy_random(&r, &rng, n, sample, &got, err);
            if (st != SB_OK) {
                free(sample);
                goto fail;
            }
            measure_all(&c, sample, got, bv);
            for (k = 0; k < M_COUNT; k++) {
                if (isnan(bv[k]) || isnan(v[k])) continue;
                valid[k]++;
                if (bv[k] < v[k]) below[k]++;
                if (bv[k] == v[k]) equal[k]++;
            }
        }
        free(sample);
        if (!push(rep, &cap, "baseline", (double)r.baseline)) goto nomem;
        for (k = 1; k < M_COUNT; k++) {
            char key[64];
            double pct = valid[k] ? ((double)below[k] + 0.5 * (double)equal[k]) / (double)valid[k] : NAN;
            strcpy(key, NAMES[k]);
            strcat(key, "_percentile");
            if (!push(rep, &cap, key, pct)) goto nomem;
        }
    }
    for (i = 0; i < c.nmacro; i++) free(c.macro_names[i]);
    free(c.macro_names);
    free(c.seen);
    free(c.mark);
    sbi_request_free(&r);
    *out = rep;
    return SB_OK;
nomem:
    st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
fail:
    for (i = 0; i < c.nmacro; i++) free(c.macro_names[i]);
    free(c.macro_names);
    free(c.seen);
    free(c.mark);
    sb_report_free(rep);
    sbi_request_free(&r);
    return st;
}
