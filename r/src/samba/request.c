#include "request.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Pairs drawn to estimate quantile and z-score scaling; the seed is fixed so
 * that the scaling does not depend on the seed of the request. */
#define SCALING_PAIRS 100000
#define SCALING_SEED 0x53414d4241ULL /* "SAMBA" */

void sbi_request_free(sbi_request *r) {
    size_t i;
    if (!r) return;
    free(r->universe);
    free(r->eligible);
    free(r->genus_of);
    free(r->family_of);
    free(r->stratum_of);
    for (i = 0; i < r->nstrata; i++) free(r->stratum_names[i]);
    free(r->stratum_names);
    for (i = 0; i < r->nsources; i++) free(r->sources[i].sorted);
    free(r->sources);
    free(r->recipe);
    memset(r, 0, sizeof *r);
}

static size_t count_value(const char *s) {
    uint64_t v = 0;
    sbi_parse_u64(s, strlen(s), &v);
    return (size_t)v;
}

/* Calls fn(item, n, ctx) for each item of a `sep`-separated list, skipping empty ones. */
typedef sb_status (*item_fn)(const char *item, size_t n, void *ctx, sb_error *err);

static sb_status each_item(const char *list, char sep, item_fn fn, void *ctx, sb_error *err) {
    const char *p = list;
    while (*p) {
        const char *end = strchr(p, sep);
        size_t n = end ? (size_t)(end - p) : strlen(p);
        /* trim spaces */
        while (n && *p == ' ') {
            p++;
            n--;
        }
        while (n && p[n - 1] == ' ') n--;
        if (n) {
            sb_status st = fn(p, n, ctx, err);
            if (st != SB_OK) return st;
        }
        if (!end) break;
        p = end + 1;
    }
    return SB_OK;
}

typedef struct mark_ctx {
    const sb_dataset *ds;
    bool *mark;
    bool value;
} mark_ctx;

static sb_status mark_id(const char *item, size_t n, void *ctx, sb_error *err) {
    mark_ctx *c = ctx;
    size_t i = sbi_index_get(&c->ds->index, item, n);
    if (i == SIZE_MAX) return sbi_fail(err, SB_ERR_UNKNOWN, "unknown language %.*s", (int)n, item);
    c->mark[i] = c->value;
    return SB_OK;
}

typedef struct filter_ctx {
    const sb_dataset *ds;
    bool *keep;
} filter_ctx;

static sb_status require_column(const char *item, size_t n, void *ctx, sb_error *err) {
    filter_ctx *c = ctx;
    char name[128];
    size_t col, i;
    if (n >= sizeof name) return sbi_fail(err, SB_ERR_ARGUMENT, "column name too long");
    memcpy(name, item, n);
    name[n] = '\0';
    col = sbi_dataset_column(c->ds, name);
    if (col == SIZE_MAX) return sbi_fail(err, SB_ERR_UNKNOWN, "require: no column %s", name);
    for (i = 0; i < c->ds->n; i++) {
        const char *v = c->ds->values[col][i];
        if (!v || !*v || strcmp(v, "0") == 0) c->keep[i] = false;
    }
    return SB_OK;
}

/* One clause of `where`: column=a|b or column!=a|b. */
static sb_status where_clause(const char *item, size_t n, void *ctx, sb_error *err) {
    filter_ctx *c = ctx;
    char name[128];
    const char *eq = memchr(item, '=', n);
    const char *vals;
    size_t namelen, vlen, col, i;
    bool negate;
    if (!eq || eq == item) return sbi_fail(err, SB_ERR_PARSE, "where: %.*s is not column=value", (int)n, item);
    negate = eq[-1] == '!';
    namelen = (size_t)(eq - item) - (negate ? 1 : 0);
    if (namelen == 0 || namelen >= sizeof name) return sbi_fail(err, SB_ERR_PARSE, "where: bad column");
    memcpy(name, item, namelen);
    name[namelen] = '\0';
    col = sbi_dataset_column(c->ds, name);
    if (col == SIZE_MAX) return sbi_fail(err, SB_ERR_UNKNOWN, "where: no column %s", name);
    vals = eq + 1;
    vlen = n - (size_t)(vals - item);
    for (i = 0; i < c->ds->n; i++) {
        const char *v = c->ds->values[col][i];
        bool any = false;
        const char *p = vals;
        size_t left = vlen;
        if (!c->keep[i]) continue;
        while (left) {
            const char *bar = memchr(p, '|', left);
            size_t len = bar ? (size_t)(bar - p) : left;
            if (len && sbi_has_item(v, p, len)) any = true;
            if (!bar) break;
            left -= len + 1;
            p = bar + 1;
        }
        if (any == negate) c->keep[i] = false;
    }
    return SB_OK;
}

/* Group numbers of a column's values over the dataset, in order of first appearance. */
static sb_status groups(const sb_dataset *ds, const char *column, size_t **out, size_t *count, sb_error *err) {
    size_t col = sbi_dataset_column(ds, column), i;
    sbi_index ix;
    size_t *g = sbi_alloc(ds->n, sizeof *g);
    *out = g;
    *count = 0;
    if (!g) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    if (col == SIZE_MAX) {
        for (i = 0; i < ds->n; i++) g[i] = SIZE_MAX;
        return SB_OK;
    }
    if (!sbi_index_init(&ix, 1024)) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    for (i = 0; i < ds->n; i++) {
        const char *v = ds->values[col][i];
        bool existed;
        if (!v || !*v) {
            g[i] = SIZE_MAX;
            continue;
        }
        if (!sbi_index_put(&ix, v, *count, &existed)) {
            sbi_index_free(&ix);
            return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
        }
        g[i] = sbi_index_get(&ix, v, strlen(v));
        if (!existed) (*count)++;
    }
    sbi_index_free(&ix);
    return SB_OK;
}

sb_status sbi_first_item_groups(const sb_dataset *ds, const char *column, size_t **of, char ***names, size_t *n,
                                sb_error *err) {
    size_t col = sbi_dataset_column(ds, column), i, cap = 0;
    sbi_index ix;
    *n = 0;
    *names = NULL;
    *of = sbi_alloc(ds->n ? ds->n : 1, sizeof **of);
    if (!*of) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    for (i = 0; i < ds->n; i++) (*of)[i] = SIZE_MAX;
    if (col == SIZE_MAX) return SB_OK;
    if (!sbi_index_init(&ix, 64)) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    for (i = 0; i < ds->n; i++) {
        const char *v = ds->values[col][i];
        size_t len, g;
        if (!v || !*v) continue;
        len = strcspn(v, ";");
        if (!len) continue;
        g = sbi_index_get(&ix, v, len);
        if (g == SIZE_MAX) {
            char *name = sbi_strndup(v, len);
            bool existed;
            if (!name || !sbi_reserve((void **)names, &cap, *n + 1, sizeof **names)) {
                free(name);
                sbi_index_free(&ix);
                return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
            }
            (*names)[*n] = name;
            g = (*n)++;
            if (!sbi_index_put(&ix, name, g, &existed)) {
                sbi_index_free(&ix);
                return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
            }
        }
        (*of)[i] = g;
    }
    sbi_index_free(&ix);
    return SB_OK;
}

typedef struct source_ctx {
    sbi_request *r;
    const char *tree_name;
} source_ctx;

static sb_status add_source(const char *item, size_t n, void *ctx, sb_error *err) {
    source_ctx *c = ctx;
    sbi_request *r = c->r;
    sbi_source s;
    char name[160];
    const char *star = memchr(item, '*', n);
    size_t len = star ? (size_t)(star - item) : n;
    sbi_source *grown;
    memset(&s, 0, sizeof s);
    s.weight = 1.0;
    if (star) {
        if (!sbi_parse_double(star + 1, n - len - 1, &s.weight) || !isfinite(s.weight) || s.weight < 0)
            return sbi_fail(err, SB_ERR_PARSE, "distance: bad weight in %.*s", (int)n, item);
    }
    if (len >= sizeof name) return sbi_fail(err, SB_ERR_PARSE, "distance: name too long");
    memcpy(name, item, len);
    name[len] = '\0';
    if (strcmp(name, "geo") == 0) {
        s.kind = SBI_SRC_GEO;
    } else if (strcmp(name, "tree") == 0 || strncmp(name, "tree:", 5) == 0) {
        const char *tn = name[4] ? name + 5 : c->tree_name;
        s.kind = SBI_SRC_TREE;
        s.tree = tn ? sbi_dataset_tree(r->ds, tn) : NULL;
        if (!s.tree) return sbi_fail(err, SB_ERR_MISSING, "distance: no tree %s", tn ? tn : "(none loaded)");
    } else if (strncmp(name, "matrix:", 7) == 0) {
        s.kind = SBI_SRC_MATRIX;
        s.matrix = sbi_dataset_matrix(r->ds, name + 7);
        if (!s.matrix) return sbi_fail(err, SB_ERR_UNKNOWN, "distance: no matrix %s", name + 7);
    } else {
        return sbi_fail(err, SB_ERR_PARSE, "distance: unknown source %s (tree, tree:NAME, geo, matrix:NAME)", name);
    }
    grown = realloc(r->sources, (r->nsources + 1) * sizeof *grown);
    if (!grown) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    r->sources = grown;
    r->sources[r->nsources++] = s;
    return SB_OK;
}

static bool source_has(const sbi_request *r, const sbi_source *s, size_t lang) {
    switch (s->kind) {
    case SBI_SRC_TREE: return s->tree->tip_of[lang] >= 0;
    case SBI_SRC_GEO: return !isnan(r->ds->lat[lang]);
    case SBI_SRC_MATRIX: return s->matrix->present[lang];
    }
    return false;
}

bool sbi_request_has_distance(const sbi_request *r, size_t lang) {
    size_t i;
    for (i = 0; i < r->nsources; i++)
        if (!source_has(r, &r->sources[i], lang)) return false;
    return true;
}

double sbi_request_patristic(const sbi_request *r, const sbi_tree *t, size_t a, size_t b) {
    if (!isnan(r->between) && a != b &&
        sbi_tree_lca(t, (size_t)t->tip_of[a], (size_t)t->tip_of[b]) == 0)
        return r->between * 2.0 * t->max_depth;
    return sbi_tree_distance(t, a, b);
}

double sbi_request_branch(const sbi_request *r, const sbi_tree *t, size_t node) {
    if (!isnan(r->between) && t->parent[node] == 0) return r->between * t->max_depth;
    return t->length[node];
}

double sbi_source_raw(const sbi_request *r, const sbi_source *s, size_t a, size_t b) {
    switch (s->kind) {
    case SBI_SRC_TREE: return sbi_request_patristic(r, s->tree, a, b);
    case SBI_SRC_GEO: return sbi_geo_distance(r->ds, a, b);
    case SBI_SRC_MATRIX: return sbi_matrix_distance(s->matrix, a, b);
    }
    return NAN;
}

static double scaled(const sbi_source *s, double d) {
    if (s->sorted) {
        /* mid-rank of d among the sampled distances */
        size_t lo = 0, hi = s->nsorted, below, upto;
        while (lo < hi) {
            size_t mid = lo + (hi - lo) / 2;
            if (s->sorted[mid] < d)
                lo = mid + 1;
            else
                hi = mid;
        }
        below = lo;
        hi = s->nsorted;
        while (lo < hi) {
            size_t mid = lo + (hi - lo) / 2;
            if (s->sorted[mid] <= d)
                lo = mid + 1;
            else
                hi = mid;
        }
        upto = lo;
        return ((double)below + (double)upto) / (2.0 * (double)s->nsorted);
    }
    return (d - s->shift) / s->scale;
}

double sbi_request_distance(const sbi_request *r, size_t a, size_t b) {
    double total = 0.0;
    size_t i;
    if (a == b) return 0.0;
    for (i = 0; i < r->nsources; i++) {
        const sbi_source *s = &r->sources[i];
        total += s->weight * scaled(s, sbi_source_raw(r, s, a, b));
    }
    return total;
}

static int cmp_double(const void *x, const void *y) {
    double a = *(const double *)x, b = *(const double *)y;
    return a < b ? -1 : a > b ? 1 : 0;
}

/* The largest patristic distance between two of the languages marked in `in`. */
static double tree_diameter(const sbi_request *r, const sbi_tree *t, const bool *in) {
    bool forest = !isnan(r->between);
    size_t families = 0;
    size_t n = t->nodes, i;
    double *deep = sbi_alloc(n, sizeof *deep), best = 0.0;
    if (!deep) return NAN;
    for (i = 0; i < n; i++) deep[i] = -1.0;
    for (i = n; i-- > 0;) {
        long lang = t->language[i];
        if (lang >= 0 && in[lang]) deep[i] = t->depth[i];
        if (i > 0 && deep[i] >= 0) {
            size_t par = (size_t)t->parent[i];
            if (forest && par == 0) {
                /* families meet only through `between` */
                families++;
                continue;
            }
            if (deep[par] >= 0) {
                double through = deep[par] + deep[i] - 2.0 * t->depth[par];
                if (through > best) best = through;
            }
            if (deep[i] > deep[par]) deep[par] = deep[i];
        }
    }
    free(deep);
    if (forest && families > 1 && r->between * 2.0 * t->max_depth > best) best = r->between * 2.0 * t->max_depth;
    return best;
}

static sb_status scale_sources(sbi_request *r, const size_t *langs, size_t m, sb_error *err) {
    size_t i, j, q;
    for (q = 0; q < r->nsources; q++) {
        sbi_source *s = &r->sources[q];
        s->shift = 0.0;
        s->scale = 1.0;
        if (m < 2) continue;
        if (r->scaling == SBI_SCALE_MAX) {
            double max = 0.0;
            if (s->kind == SBI_SRC_TREE) {
                bool *in = sbi_calloc(r->ds->n, sizeof *in);
                if (!in) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
                for (i = 0; i < m; i++) in[langs[i]] = true;
                max = tree_diameter(r, s->tree, in);
                free(in);
            } else if (s->kind == SBI_SRC_MATRIX) {
                bool *in = sbi_calloc(r->ds->n, sizeof *in);
                if (!in) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
                for (i = 0; i < m; i++) in[langs[i]] = true;
                for (i = 0; i < s->matrix->pairs; i++)
                    if (in[s->matrix->a[i]] && in[s->matrix->b[i]] && s->matrix->value[i] > max)
                        max = s->matrix->value[i];
                /* a missing pair counts as the matrix's maximum */
                if (s->matrix->pairs < m * (m - 1) / 2) max = s->matrix->max;
                free(in);
            } else {
                /* the distance grows with the chord: find the longest chord, then measure that pair only */
                const sb_dataset *ds = r->ds;
                double best = -1.0;
                size_t bi = 0, bj = 0;
                for (i = 0; i < m; i++) {
                    double x = ds->ux[langs[i]], y = ds->uy[langs[i]], z = ds->uz[langs[i]];
                    for (j = i + 1; j < m; j++) {
                        double dx = x - ds->ux[langs[j]], dy = y - ds->uy[langs[j]], dz = z - ds->uz[langs[j]];
                        double c2 = dx * dx + dy * dy + dz * dz;
                        if (c2 > best) {
                            best = c2;
                            bi = i;
                            bj = j;
                        }
                    }
                }
                max = sbi_geo_distance(ds, langs[bi], langs[bj]);
            }
            s->scale = max > 0.0 ? max : 1.0;
        } else {
            sbi_rng rng;
            size_t npairs = SCALING_PAIRS;
            double *v = sbi_alloc(npairs, sizeof *v);
            if (!v) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
            sbi_rng_seed(&rng, SCALING_SEED);
            for (i = 0; i < npairs; i++) {
                size_t a = (size_t)sbi_rng_below(&rng, m), b = (size_t)sbi_rng_below(&rng, m - 1);
                if (b >= a) b++;
                v[i] = sbi_source_raw(r, s, langs[a], langs[b]);
            }
            if (r->scaling == SBI_SCALE_QUANTILE) {
                qsort(v, npairs, sizeof *v, cmp_double);
                s->sorted = v;
                s->nsorted = npairs;
            } else {
                double mean = 0.0, var = 0.0;
                for (i = 0; i < npairs; i++) mean += v[i];
                mean /= (double)npairs;
                for (i = 0; i < npairs; i++) var += (v[i] - mean) * (v[i] - mean);
                var /= (double)(npairs - 1);
                s->shift = mean;
                s->scale = var > 0.0 ? sqrt(var) : 1.0;
                free(v);
            }
        }
    }
    return SB_OK;
}

static bool append(char **buf, size_t *len, size_t *cap, const char *text) {
    size_t n = strlen(text);
    if (!sbi_reserve((void **)buf, cap, *len + n + 1, 1)) return false;
    memcpy(*buf + *len, text, n + 1);
    *len += n;
    return true;
}

static sb_status make_recipe(sbi_request *r, const sb_params *p, const char *tree_name, sb_error *err) {
    size_t len = 0, cap = 0;
    int k;
    char *buf = NULL;
    bool ok = append(&buf, &len, &cap, "samba ") && append(&buf, &len, &cap, sb_version()) &&
              append(&buf, &len, &cap, "; dataset=") &&
              append(&buf, &len, &cap, r->ds->label ? r->ds->label : "");
    for (k = 0; ok && k < SBI_NKEYS; k++) {
        const char *v = k == SBI_TREE ? (tree_name ? tree_name : "") : sbi_param(p, (sbi_key)k);
        ok = append(&buf, &len, &cap, "; ") && append(&buf, &len, &cap, sbi_key_name((sbi_key)k)) &&
             append(&buf, &len, &cap, "=") && append(&buf, &len, &cap, v);
    }
    if (!ok) {
        free(buf);
        return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    }
    r->recipe = buf;
    return SB_OK;
}

static const char *const STRATEGIES[] = {"random", "genus", "family", "greedy-pd", "maxmin", "samba",
                                         "samba-progressive", "weighted", "grid", "quota", "gm", "dv", "perkins"};
#define NSTRATEGIES (sizeof STRATEGIES / sizeof *STRATEGIES)

static bool needs_distance(sbi_strategy s) {
    return s == SBI_MAXMIN || s == SBI_SAMBA || s == SBI_SAMBA_PROGRESSIVE;
}

sb_status sbi_request_init(sbi_request *r, const sb_dataset *ds, const sb_params *p, bool sampling, sb_error *err) {
    sb_status st;
    bool *keep = NULL;
    const char *seed_text, *tree_name = NULL;
    size_t i;
    int s;
    memset(r, 0, sizeof *r);
    r->ds = ds;
    if (!ds || !ds->loaded) return sbi_fail(err, SB_ERR_ARGUMENT, "the dataset has no languages");
    for (s = 0; s < (int)NSTRATEGIES; s++)
        if (strcmp(sbi_param(p, SBI_STRATEGY), STRATEGIES[s]) == 0) r->strategy = (sbi_strategy)s;
    r->k = count_value(sbi_param(p, SBI_K));
    r->samples = count_value(sbi_param(p, SBI_SAMPLES));
    r->candidates = count_value(sbi_param(p, SBI_CANDIDATES));
    r->baseline = count_value(sbi_param(p, SBI_BASELINE));
    r->max_per_genus = count_value(sbi_param(p, SBI_MAX_PER_GENUS));
    r->max_per_family = count_value(sbi_param(p, SBI_MAX_PER_FAMILY));
    r->max_uses = count_value(sbi_param(p, SBI_MAX_USES));
    r->quota_min = count_value(sbi_param(p, SBI_QUOTA_MIN));
    r->allocation = strcmp(sbi_param(p, SBI_ALLOCATION), "languages") == 0 ? SBI_ALLOC_LANGUAGES
                    : strcmp(sbi_param(p, SBI_ALLOCATION), "equal") == 0   ? SBI_ALLOC_EQUAL
                                                                             : SBI_ALLOC_GENERA;
    r->weighting = strcmp(sbi_param(p, SBI_WEIGHTING), "genus") == 0    ? SBI_WEIGH_GENUS
                   : strcmp(sbi_param(p, SBI_WEIGHTING), "family") == 0 ? SBI_WEIGH_FAMILY
                                                                          : SBI_WEIGH_GSC;
    sbi_parse_double(sbi_param(p, SBI_CELL), strlen(sbi_param(p, SBI_CELL)), &r->cell);
    sbi_parse_double(sbi_param(p, SBI_POOL), strlen(sbi_param(p, SBI_POOL)), &r->pool);
    seed_text = sbi_param(p, SBI_SEED);
    if (!sbi_parse_u64(seed_text, strlen(seed_text), &r->seed)) r->seed = sbi_fnv1a(seed_text, strlen(seed_text));
    r->between = strcmp(sbi_param(p, SBI_BETWEEN), "root") == 0 ? NAN : 0.0;
    if (!isnan(r->between))
        sbi_parse_double(sbi_param(p, SBI_BETWEEN), strlen(sbi_param(p, SBI_BETWEEN)), &r->between);
    r->scaling = strcmp(sbi_param(p, SBI_SCALING), "quantile") == 0 ? SBI_SCALE_QUANTILE
                 : strcmp(sbi_param(p, SBI_SCALING), "zscore") == 0 ? SBI_SCALE_ZSCORE
                                                                      : SBI_SCALE_MAX;
    if (r->samples == 0) return sbi_fail(err, SB_ERR_ARGUMENT, "samples must be at least 1");

    /* the tree: as named, else glottolog-asjp (the release), else the first */
    if (*sbi_param(p, SBI_TREE)) {
        r->tree = sbi_dataset_tree(ds, sbi_param(p, SBI_TREE));
        if (!r->tree) return sbi_fail(err, SB_ERR_UNKNOWN, "no tree %s", sbi_param(p, SBI_TREE));
    } else {
        r->tree = sbi_dataset_tree(ds, "glottolog-asjp");
        if (!r->tree && ds->ntrees) r->tree = &ds->trees[0];
    }
    if (r->tree) tree_name = r->tree->name;

    /* the universe: ids, exclude, require, where */
    keep = sbi_alloc(ds->n, sizeof *keep);
    if (!keep) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    {
        mark_ctx mc;
        filter_ctx fc;
        bool restricted = *sbi_param(p, SBI_IDS) != '\0';
        for (i = 0; i < ds->n; i++) keep[i] = !restricted;
        mc.ds = ds;
        mc.mark = keep;
        mc.value = true;
        st = each_item(sbi_param(p, SBI_IDS), ',', mark_id, &mc, err);
        if (st != SB_OK) goto fail;
        mc.value = false;
        st = each_item(sbi_param(p, SBI_EXCLUDE), ',', mark_id, &mc, err);
        if (st != SB_OK) goto fail;
        fc.ds = ds;
        fc.keep = keep;
        st = each_item(sbi_param(p, SBI_REQUIRE), ',', require_column, &fc, err);
        if (st != SB_OK) goto fail;
        st = each_item(sbi_param(p, SBI_WHERE), ',', where_clause, &fc, err);
        if (st != SB_OK) goto fail;
    }
    st = groups(ds, sbi_param(p, SBI_GENUS), &r->genus_of, &r->ngenera, err);
    if (st != SB_OK) goto fail;
    st = groups(ds, sbi_param(p, SBI_FAMILY), &r->family_of, &r->nfamilies, err);
    if (st != SB_OK) goto fail;
    r->macro_col = sbi_dataset_column(ds, sbi_param(p, SBI_MACROAREA));
    {
        /* gm: Dryer's (1992) six areas, shares by genera (docs/method/strategies.md) */
        const char *stratum = r->strategy == SBI_GM ? "dryer_area" : sbi_param(p, SBI_STRATUM);
        if (r->strategy == SBI_GM) r->allocation = SBI_ALLOC_GENERA;
        st = sbi_first_item_groups(ds, stratum, &r->stratum_of, &r->stratum_names, &r->nstrata, err);
        if (st != SB_OK) goto fail;
        if ((r->strategy == SBI_QUOTA || r->strategy == SBI_GM) && sbi_dataset_column(ds, stratum) == SIZE_MAX) {
            st = sbi_fail(err, SB_ERR_MISSING, "no stratum column %s", stratum);
            goto fail;
        }
    }
    if (r->strategy == SBI_GENUS_ONE && sbi_dataset_column(ds, sbi_param(p, SBI_GENUS)) == SIZE_MAX) {
        st = sbi_fail(err, SB_ERR_MISSING, "no genus column %s", sbi_param(p, SBI_GENUS));
        goto fail;
    }
    if (r->strategy == SBI_FAMILY_ONE && sbi_dataset_column(ds, sbi_param(p, SBI_FAMILY)) == SIZE_MAX) {
        st = sbi_fail(err, SB_ERR_MISSING, "no family column %s", sbi_param(p, SBI_FAMILY));
        goto fail;
    }
    if ((r->max_per_genus && sbi_dataset_column(ds, sbi_param(p, SBI_GENUS)) == SIZE_MAX) ||
        (r->max_per_family && sbi_dataset_column(ds, sbi_param(p, SBI_FAMILY)) == SIZE_MAX)) {
        st = sbi_fail(err, SB_ERR_MISSING, "a cap needs its genus or family column");
        goto fail;
    }

    /* distance sources: needed by the dispersion strategies and by the score */
    {
        source_ctx sc;
        sc.r = r;
        sc.tree_name = tree_name;
        st = each_item(sbi_param(p, SBI_DISTANCE), ',', add_source, &sc, err);
        if (st != SB_OK) {
            /* evaluation without any usable source reports NaN scores instead */
            bool needed = sampling && needs_distance(r->strategy);
            if (needed || st != SB_ERR_MISSING) goto fail;
            free(r->sources);
            r->sources = NULL;
            r->nsources = 0;
            st = SB_OK;
        }
        if (r->nsources == 0 && sampling && needs_distance(r->strategy)) {
            st = sbi_fail(err, SB_ERR_ARGUMENT, "the strategy needs a distance");
            goto fail;
        }
    }
    if (sampling && r->strategy == SBI_GREEDY_PD && !r->tree) {
        st = sbi_fail(err, SB_ERR_MISSING, "greedy-pd needs a tree");
        goto fail;
    }

    r->universe = sbi_alloc(ds->n, sizeof *r->universe);
    r->eligible = sbi_alloc(ds->n, sizeof *r->eligible);
    if (!r->universe || !r->eligible) {
        st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
        goto fail;
    }
    for (i = 0; i < ds->n; i++) {
        bool ok;
        if (!keep[i]) continue;
        r->universe[r->nuniverse++] = i;
        ok = true;
        if (sampling) {
            switch (r->strategy) {
            case SBI_GREEDY_PD: ok = r->tree->tip_of[i] >= 0; break;
            case SBI_MAXMIN:
            case SBI_SAMBA:
            case SBI_SAMBA_PROGRESSIVE: ok = sbi_request_has_distance(r, i); break;
            case SBI_WEIGHTED: ok = r->weighting != SBI_WEIGH_GSC || (r->tree && r->tree->tip_of[i] >= 0); break;
            case SBI_GRID:
            case SBI_PERKINS: ok = !isnan(ds->lat[i]); break;
            case SBI_QUOTA:
            case SBI_GM: ok = r->stratum_of[i] != SIZE_MAX; break;
            case SBI_DV: ok = r->tree && r->tree->tip_of[i] >= 0; break;
            case SBI_GENUS_ONE: ok = r->genus_of[i] != SIZE_MAX; break;
            case SBI_FAMILY_ONE: ok = r->family_of[i] != SIZE_MAX; break;
            case SBI_RANDOM: break;
            }
        }
        if (ok) r->eligible[r->m++] = i;
    }
    {
        /* scale over the universe's languages that have every source */
        size_t *with = sbi_alloc(r->nuniverse, sizeof *with), mw = 0;
        if (!with) {
            st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
            goto fail;
        }
        for (i = 0; i < r->nuniverse; i++)
            if (sbi_request_has_distance(r, r->universe[i])) with[mw++] = r->universe[i];
        st = scale_sources(r, with, mw, err);
        free(with);
        if (st != SB_OK) goto fail;
    }
    st = make_recipe(r, p, tree_name, err);
    if (st != SB_OK) goto fail;
    free(keep);
    return SB_OK;
fail:
    free(keep);
    sbi_request_free(r);
    return st;
}
