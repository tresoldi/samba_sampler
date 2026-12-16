#include "strategy.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Caps on languages per genus and per family. */
typedef struct caps {
    const sbi_request *r;
    size_t *genus, *family; /* counts per group */
} caps;

static bool caps_init(caps *c, const sbi_request *r) {
    c->r = r;
    c->genus = sbi_calloc(r->ngenera + 1, sizeof *c->genus);
    c->family = sbi_calloc(r->nfamilies + 1, sizeof *c->family);
    if (!c->genus || !c->family) {
        free(c->genus);
        free(c->family);
        return false;
    }
    return true;
}

static void caps_free(caps *c) {
    free(c->genus);
    free(c->family);
}

static bool caps_allow(const caps *c, size_t lang) {
    size_t g = c->r->genus_of[lang], f = c->r->family_of[lang];
    if (c->r->max_per_genus && g != SIZE_MAX && c->genus[g] >= c->r->max_per_genus) return false;
    if (c->r->max_per_family && f != SIZE_MAX && c->family[f] >= c->r->max_per_family) return false;
    return true;
}

static void caps_add(caps *c, size_t lang) {
    size_t g = c->r->genus_of[lang], f = c->r->family_of[lang];
    if (g != SIZE_MAX) c->genus[g]++;
    if (f != SIZE_MAX) c->family[f]++;
}

static bool has_caps(const sbi_request *r) { return r->max_per_genus || r->max_per_family; }

static sb_status too_few(sb_error *err, size_t k, size_t got) {
    return sbi_fail(err, SB_ERR_INFEASIBLE, "only %zu languages can be sampled under these conditions, not %zu", got,
                    k);
}

sb_status sbi_strategy_random(const sbi_request *r, sbi_rng *rng, size_t k, size_t *out, size_t *n, sb_error *err) {
    size_t *pos = sbi_alloc(r->m, sizeof *pos), i;
    *n = 0;
    if (!pos) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    for (i = 0; i < r->m; i++) pos[i] = r->eligible[i];
    if (!has_caps(r)) {
        if (k > r->m) {
            free(pos);
            return too_few(err, k, r->m);
        }
        sbi_rng_select(rng, pos, r->m, k);
        memcpy(out, pos, k * sizeof *out);
        *n = k;
    } else {
        caps c;
        if (!caps_init(&c, r)) {
            free(pos);
            return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
        }
        sbi_rng_select(rng, pos, r->m, r->m);
        for (i = 0; i < r->m && *n < k; i++) {
            if (!caps_allow(&c, pos[i])) continue;
            caps_add(&c, pos[i]);
            out[(*n)++] = pos[i];
        }
        caps_free(&c);
        if (*n < k) {
            free(pos);
            return too_few(err, k, *n);
        }
    }
    free(pos);
    return SB_OK;
}

/* One language per genus or family: groups in random order, a random member of each. */
static sb_status one_per_group(const sbi_request *r, sbi_rng *rng, const size_t *group_of, size_t ngroups, size_t *out,
                               size_t *n, sb_error *err) {
    size_t *count = sbi_calloc(ngroups, sizeof *count), *start = sbi_calloc(ngroups + 1, sizeof *start);
    size_t *members = sbi_alloc(r->m, sizeof *members), *order = sbi_alloc(ngroups, sizeof *order);
    size_t *fill = sbi_calloc(ngroups, sizeof *fill);
    size_t present = 0, i, want;
    caps c;
    sb_status st = SB_OK;
    *n = 0;
    if (!count || !start || !members || !order || !fill || !caps_init(&c, r)) {
        free(count);
        free(start);
        free(members);
        free(order);
        free(fill);
        return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    }
    for (i = 0; i < r->m; i++) count[group_of[r->eligible[i]]]++;
    for (i = 0; i < ngroups; i++) start[i + 1] = start[i] + count[i];
    for (i = 0; i < r->m; i++) {
        size_t g = group_of[r->eligible[i]];
        members[start[g] + fill[g]++] = r->eligible[i];
    }
    for (i = 0; i < ngroups; i++)
        if (count[i]) order[present++] = i;
    want = r->k ? r->k : present;
    if (want > present) {
        st = sbi_fail(err, SB_ERR_INFEASIBLE, "%zu groups can be sampled under these conditions, not %zu", present,
                      want);
        goto done;
    }
    sbi_rng_select(rng, order, present, present);
    for (i = 0; i < present && *n < want; i++) {
        size_t g = order[i];
        size_t lang = members[start[g] + (size_t)sbi_rng_below(rng, count[g])];
        if (!caps_allow(&c, lang)) continue;
        caps_add(&c, lang);
        out[(*n)++] = lang;
    }
    if (r->k && *n < want) st = too_few(err, want, *n);
done:
    caps_free(&c);
    free(count);
    free(start);
    free(members);
    free(order);
    free(fill);
    return st;
}

/*
 * Greedy phylogenetic diversity: each step adds the language that adds the
 * most branch length (rooted PD, Faith 1992); ties are broken at random.
 * Greedy is optimal for rooted PD (Steel 2005; Pardi & Goldman 2005).
 */
static sb_status greedy_pd(const sbi_request *r, sbi_rng *rng, size_t *out, size_t *n, sb_error *err) {
    const sbi_tree *t = r->tree;
    bool *marked = sbi_calloc(t->nodes, sizeof *marked), *taken = sbi_calloc(r->m, sizeof *taken);
    caps c;
    size_t step;
    *n = 0;
    if (!marked || !taken || !caps_init(&c, r)) {
        free(marked);
        free(taken);
        return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    }
    if (r->k > r->m) {
        free(marked);
        free(taken);
        caps_free(&c);
        return too_few(err, r->k, r->m);
    }
    marked[0] = true;
    for (step = 0; step < r->k; step++) {
        double best = -1.0;
        size_t best_pos = SIZE_MAX, ties = 0, i;
        for (i = 0; i < r->m; i++) {
            size_t lang = r->eligible[i], u;
            double gain;
            if (taken[i] || !caps_allow(&c, lang)) continue;
            u = (size_t)t->tip_of[lang];
            if (isnan(r->between)) {
                while (!marked[u]) u = (size_t)t->parent[u];
                gain = t->depth[t->tip_of[lang]] - t->depth[u];
            } else {
                gain = 0.0;
                while (!marked[u]) {
                    gain += sbi_request_branch(r, t, u);
                    u = (size_t)t->parent[u];
                }
            }
            if (gain > best) {
                best = gain;
                best_pos = i;
                ties = 1;
            } else if (gain == best) {
                ties++;
                if (sbi_rng_below(rng, ties) == 0) best_pos = i;
            }
        }
        if (best_pos == SIZE_MAX) break;
        {
            size_t lang = r->eligible[best_pos];
            size_t u = (size_t)t->tip_of[lang];
            while (!marked[u]) {
                marked[u] = true;
                u = (size_t)t->parent[u];
            }
            taken[best_pos] = true;
            caps_add(&c, lang);
            out[(*n)++] = lang;
        }
    }
    free(marked);
    free(taken);
    caps_free(&c);
    if (*n < r->k) return too_few(err, r->k, *n);
    return SB_OK;
}

/* Max-min dispersion (farthest-point insertion, Gonzalez 1985) from a random first language. */
static sb_status maxmin(const sbi_request *r, sbi_rng *rng, size_t *out, size_t *n, sb_error *err) {
    double *mind = sbi_alloc(r->m, sizeof *mind);
    bool *taken = sbi_calloc(r->m, sizeof *taken);
    caps c;
    size_t i, first;
    *n = 0;
    if (!mind || !taken || !caps_init(&c, r)) {
        free(mind);
        free(taken);
        return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    }
    if (r->k > r->m || r->m == 0) {
        free(mind);
        free(taken);
        caps_free(&c);
        return too_few(err, r->k, r->m);
    }
    first = (size_t)sbi_rng_below(rng, r->m);
    for (i = 0; i < r->m; i++) mind[i] = HUGE_VAL;
    for (;;) {
        size_t lang = r->eligible[first];
        taken[first] = true;
        caps_add(&c, lang);
        out[(*n)++] = lang;
        if (*n >= r->k) break;
        {
            double best = -HUGE_VAL;
            size_t ties = 0;
            first = SIZE_MAX;
            for (i = 0; i < r->m; i++) {
                double d;
                if (taken[i]) continue;
                d = sbi_request_distance(r, lang, r->eligible[i]);
                if (d < mind[i]) mind[i] = d;
                if (!caps_allow(&c, r->eligible[i])) continue;
                if (mind[i] > best) {
                    best = mind[i];
                    first = i;
                    ties = 1;
                } else if (mind[i] == best) {
                    ties++;
                    if (sbi_rng_below(rng, ties) == 0) first = i;
                }
            }
            if (first == SIZE_MAX) break;
        }
    }
    free(mind);
    free(taken);
    caps_free(&c);
    if (*n < r->k) return too_few(err, r->k, *n);
    return SB_OK;
}

static double mean_pairwise(const sbi_request *r, const size_t *s, size_t n) {
    double total = 0.0;
    size_t i, j;
    if (n < 2) return 0.0;
    for (i = 0; i < n; i++)
        for (j = i + 1; j < n; j++) total += sbi_request_distance(r, s[i], s[j]);
    return total / ((double)n * (double)(n - 1) / 2.0);
}

/* SAMBA, standard: the best of `candidates` random samples by mean pairwise distance. */
static sb_status samba_standard(const sbi_request *r, sbi_rng *rng, size_t *out, size_t *n, sb_error *err) {
    size_t *cand = sbi_alloc(r->k ? r->k : 1, sizeof *cand), c, got;
    double best = -HUGE_VAL;
    sb_status st = SB_OK;
    *n = 0;
    if (!cand) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    if (r->candidates == 0) {
        free(cand);
        return sbi_fail(err, SB_ERR_ARGUMENT, "candidates must be at least 1");
    }
    for (c = 0; c < r->candidates; c++) {
        double score;
        st = sbi_strategy_random(r, rng, r->k, cand, &got, err);
        if (st != SB_OK) break;
        score = mean_pairwise(r, cand, got);
        if (score > best) {
            best = score;
            memcpy(out, cand, got * sizeof *out);
            *n = got;
        }
    }
    free(cand);
    return st;
}

/*
 * SAMBA, progressive: a random first language, then at each step a random
 * pool of the remaining languages (the fraction `pool`), from which the one
 * farthest on average from those already chosen is added.
 */
static sb_status samba_progressive(const sbi_request *r, sbi_rng *rng, size_t *out, size_t *n, sb_error *err) {
    size_t *avail = sbi_alloc(r->m, sizeof *avail), navail, i;
    double *sum = sbi_calloc(r->m, sizeof *sum);
    bool *taken = sbi_calloc(r->m, sizeof *taken);
    caps c;
    *n = 0;
    if (!avail || !sum || !taken || !caps_init(&c, r)) {
        free(avail);
        free(sum);
        free(taken);
        return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    }
    if (r->k > r->m || r->m == 0) {
        free(avail);
        free(sum);
        free(taken);
        caps_free(&c);
        return too_few(err, r->k, r->m);
    }
    {
        size_t first = (size_t)sbi_rng_below(rng, r->m);
        taken[first] = true;
        caps_add(&c, r->eligible[first]);
        out[(*n)++] = r->eligible[first];
    }
    while (*n < r->k) {
        size_t pool, best_pos = SIZE_MAX, ties = 0;
        double best = -HUGE_VAL;
        navail = 0;
        for (i = 0; i < r->m; i++)
            if (!taken[i] && caps_allow(&c, r->eligible[i])) avail[navail++] = i;
        if (navail == 0) break;
        pool = (size_t)ceil(r->pool * (double)navail);
        if (pool < 1) pool = 1;
        if (pool > navail) pool = navail;
        sbi_rng_select(rng, avail, navail, pool);
        for (i = 0; i < pool; i++) {
            size_t p = avail[i], j;
            double total = 0.0;
            for (j = 0; j < *n; j++) total += sbi_request_distance(r, out[j], r->eligible[p]);
            if (total > best) {
                best = total;
                best_pos = p;
                ties = 1;
            } else if (total == best) {
                ties++;
                if (sbi_rng_below(rng, ties) == 0) best_pos = p;
            }
        }
        taken[best_pos] = true;
        caps_add(&c, r->eligible[best_pos]);
        out[(*n)++] = r->eligible[best_pos];
    }
    free(avail);
    free(sum);
    free(taken);
    caps_free(&c);
    if (*n < r->k) return too_few(err, r->k, *n);
    return SB_OK;
}

sb_status sbi_strategy_run(const sbi_request *r, sbi_rng *rng, size_t *out, size_t *n, sb_error *err) {
    if (r->k == 0 && r->strategy != SBI_GENUS_ONE && r->strategy != SBI_FAMILY_ONE)
        return sbi_fail(err, SB_ERR_ARGUMENT, "k, the sample size, must be at least 1");
    switch (r->strategy) {
    case SBI_RANDOM: return sbi_strategy_random(r, rng, r->k, out, n, err);
    case SBI_GENUS_ONE: return one_per_group(r, rng, r->genus_of, r->ngenera, out, n, err);
    case SBI_FAMILY_ONE: return one_per_group(r, rng, r->family_of, r->nfamilies, out, n, err);
    case SBI_GREEDY_PD: return greedy_pd(r, rng, out, n, err);
    case SBI_MAXMIN: return maxmin(r, rng, out, n, err);
    case SBI_SAMBA: return samba_standard(r, rng, out, n, err);
    case SBI_SAMBA_PROGRESSIVE: return samba_progressive(r, rng, out, n, err);
    }
    return sbi_fail(err, SB_ERR_ARGUMENT, "unknown strategy");
}
