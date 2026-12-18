#include "strategy.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "dmath.h"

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

/* ---- weighted: draws without replacement with probability proportional to a weight ---- */

/*
 * Gerstein, Sonnhammer & Chothia (1994) weights on the tree pruned to the
 * eligible languages: from the tips up, the branch above each node is shared
 * among the tips below it in proportion to their current weights (equally
 * when these are all zero). A tip starts with its own branch.
 */
static bool gsc_weights(const sbi_request *r, double *w) {
    const sbi_tree *t = r->tree;
    size_t *end = sbi_alloc(t->nodes, sizeof *end), v, u;
    double *tw = sbi_calloc(t->nodes, sizeof *tw); /* per node: the weight of an eligible tip */
    bool *live = sbi_calloc(t->nodes, sizeof *live);
    if (!end || !tw || !live) {
        free(end);
        free(tw);
        free(live);
        return false;
    }
    for (v = 0; v < r->m; v++) live[t->tip_of[r->eligible[v]]] = true;
    /* preorder: the subtree of v is the nodes v .. end[v] - 1 */
    for (v = 0; v < t->nodes; v++) end[v] = v + 1;
    for (v = t->nodes; v-- > 1;) {
        size_t p = (size_t)t->parent[v];
        if (end[v] > end[p]) end[p] = end[v];
    }
    for (v = t->nodes; v-- > 0;) {
        double b = v ? sbi_request_branch(r, t, v) : 0.0, sum = 0.0;
        size_t tips = 0;
        if (b == 0.0) continue;
        for (u = v; u < end[v]; u++)
            if (live[u]) {
                sum += tw[u];
                tips++;
            }
        if (!tips) continue;
        for (u = v; u < end[v]; u++) {
            if (!live[u]) continue;
            tw[u] += sum > 0.0 ? b * tw[u] / sum : b / (double)tips;
        }
    }
    for (v = 0; v < r->m; v++) w[v] = tw[t->tip_of[r->eligible[v]]];
    free(end);
    free(tw);
    free(live);
    return true;
}

/* 1 / the number of eligible languages of the group (a language without a group is its own). */
static bool group_weights(const sbi_request *r, const size_t *group_of, size_t ngroups, double *w) {
    size_t *count = sbi_calloc(ngroups + 1, sizeof *count), i;
    if (!count) return false;
    for (i = 0; i < r->m; i++) {
        size_t g = group_of[r->eligible[i]];
        if (g != SIZE_MAX) count[g]++;
    }
    for (i = 0; i < r->m; i++) {
        size_t g = group_of[r->eligible[i]];
        w[i] = g == SIZE_MAX ? 1.0 : 1.0 / (double)count[g];
    }
    free(count);
    return true;
}

static sb_status weighted(const sbi_request *r, sbi_rng *rng, size_t *out, size_t *n, sb_error *err) {
    double *w = sbi_alloc(r->m ? r->m : 1, sizeof *w);
    bool *taken = sbi_calloc(r->m ? r->m : 1, sizeof *taken), ok;
    caps c;
    *n = 0;
    if (!w || !taken || !caps_init(&c, r)) {
        free(w);
        free(taken);
        return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    }
    switch (r->weighting) {
    case SBI_WEIGH_GENUS: ok = group_weights(r, r->genus_of, r->ngenera, w); break;
    case SBI_WEIGH_FAMILY: ok = group_weights(r, r->family_of, r->nfamilies, w); break;
    default: ok = gsc_weights(r, w); break;
    }
    if (!ok) {
        free(w);
        free(taken);
        caps_free(&c);
        return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    }
    while (*n < r->k) {
        double total = 0.0, x;
        size_t i, avail = 0, pick = SIZE_MAX;
        for (i = 0; i < r->m; i++)
            if (!taken[i] && caps_allow(&c, r->eligible[i])) {
                total += w[i];
                avail++;
            }
        if (!avail) break;
        if (total > 0.0) {
            x = sbi_rng_unit(rng) * total;
            for (i = 0; i < r->m; i++) {
                if (taken[i] || !caps_allow(&c, r->eligible[i]) || w[i] <= 0.0) continue;
                pick = i;
                if (x < w[i]) break;
                x -= w[i];
            }
        } else {
            size_t j = (size_t)sbi_rng_below(rng, avail);
            for (i = 0; i < r->m; i++)
                if (!taken[i] && caps_allow(&c, r->eligible[i]) && j-- == 0) {
                    pick = i;
                    break;
                }
        }
        taken[pick] = true;
        caps_add(&c, r->eligible[pick]);
        out[(*n)++] = r->eligible[pick];
    }
    free(w);
    free(taken);
    caps_free(&c);
    if (*n < r->k) return too_few(err, r->k, *n);
    return SB_OK;
}

/* ---- grid: one language per cell of a roughly equal-area grid ---- */

/* The grid cell of every dataset language (SIZE_MAX without coordinates) in *cell_of; returns the cells, 0 if out of
 * memory. */
static size_t grid_cells(const sbi_request *r, size_t **cell_of) {
    const double pi = 3.14159265358979323846;
    size_t bands = (size_t)ceil(180.0 / r->cell), b, i, total = 0;
    size_t *offset = sbi_alloc(bands + 1, sizeof *offset), *cols = sbi_alloc(bands, sizeof *cols);
    *cell_of = sbi_alloc(r->ds->n ? r->ds->n : 1, sizeof **cell_of);
    if (!offset || !cols || !*cell_of) {
        free(offset);
        free(cols);
        free(*cell_of);
        *cell_of = NULL;
        return 0;
    }
    /* each band of `cell` degrees of latitude has as many cells as keep them about `cell` wide at its centre */
    for (b = 0; b < bands; b++) {
        double top = -90.0 + (double)(b + 1) * r->cell, centre;
        if (top > 90.0) top = 90.0;
        centre = (-90.0 + (double)b * r->cell + top) / 2.0;
        cols[b] = (size_t)floor(360.0 / r->cell * sbi_cos(centre * pi / 180.0) + 0.5);
        if (cols[b] < 1) cols[b] = 1;
        offset[b] = total;
        total += cols[b];
    }
    offset[bands] = total;
    for (i = 0; i < r->ds->n; i++) {
        double lat = r->ds->lat[i], lon = r->ds->lon[i];
        size_t col;
        if (isnan(lat)) {
            (*cell_of)[i] = SIZE_MAX;
            continue;
        }
        b = (size_t)floor((lat + 90.0) / r->cell);
        if (b >= bands) b = bands - 1;
        col = (size_t)floor((lon + 180.0) / 360.0 * (double)cols[b]);
        if (col >= cols[b]) col = cols[b] - 1;
        (*cell_of)[i] = offset[b] + col;
    }
    free(offset);
    free(cols);
    return total;
}

static sb_status grid(const sbi_request *r, sbi_rng *rng, size_t *out, size_t *n, sb_error *err) {
    size_t *cell_of, cells = grid_cells(r, &cell_of);
    sb_status st;
    if (!cells) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    st = one_per_group(r, rng, cell_of, cells, out, n, err);
    free(cell_of);
    return st;
}

/*
 * After Perkins (1980, 1992): no two languages of one family and no two of
 * one area, the areas being grid cells, as a stand-in for the cultural areas
 * he used (Kenny 1974). The eligible languages in random order, each taken if
 * its family and its cell are still free; until k, or as many as can be.
 */
static sb_status perkins(const sbi_request *r, sbi_rng *rng, size_t *out, size_t *n, sb_error *err) {
    size_t *cell_of, cells = grid_cells(r, &cell_of), i;
    size_t *order = sbi_alloc(r->m + 1, sizeof *order);
    bool *cell_used = sbi_calloc(cells + 1, sizeof *cell_used), *fam_used = sbi_calloc(r->nfamilies + 1, sizeof *fam_used);
    caps c;
    bool have_caps = false;
    sb_status st = SB_OK;
    *n = 0;
    if (!cells || !order || !cell_used || !fam_used || !(have_caps = caps_init(&c, r))) {
        st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
        goto done;
    }
    for (i = 0; i < r->m; i++) order[i] = r->eligible[i];
    sbi_rng_select(rng, order, r->m, r->m);
    for (i = 0; i < r->m && (!r->k || *n < r->k); i++) {
        size_t lang = order[i], f = r->family_of[lang], cell = cell_of[lang];
        if (cell_used[cell] || (f != SIZE_MAX && fam_used[f]) || !caps_allow(&c, lang)) continue;
        cell_used[cell] = true;
        if (f != SIZE_MAX) fam_used[f] = true;
        caps_add(&c, lang);
        out[(*n)++] = lang;
    }
    if (r->k && *n < r->k) st = too_few(err, r->k, *n);
done:
    if (have_caps) caps_free(&c);
    free(cell_of);
    free(order);
    free(cell_used);
    free(fam_used);
    return st;
}

/* ---- quota: k shared among strata, then one per genus within each, families in rotation ---- */

/*
 * Shares k among ns parts in proportion to w (largest remainders, ties broken
 * at random), after a minimum each, never beyond a part's capacity. Fails if
 * the minimums alone exceed k.
 */
static sb_status allocate(sbi_rng *rng, size_t ns, size_t k, size_t minimum, const double *w, const size_t *cap,
                          size_t *q, sb_error *err) {
    size_t s, rest = k;
    double *rem = sbi_alloc(ns ? ns : 1, sizeof *rem);
    if (!rem) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    for (s = 0; s < ns; s++) {
        q[s] = minimum < cap[s] ? minimum : cap[s];
        if (q[s] > rest) {
            free(rem);
            return sbi_fail(err, SB_ERR_INFEASIBLE, "quota_min %zu in %zu strata exceeds k = %zu", minimum, ns, k);
        }
        rest -= q[s];
    }
    while (rest) {
        double wsum = 0.0;
        size_t given = 0, open = 0;
        for (s = 0; s < ns; s++)
            if (q[s] < cap[s]) {
                wsum += w[s];
                open++;
            }
        if (!open) break;
        for (s = 0; s < ns; s++) {
            double ideal;
            size_t whole;
            rem[s] = -1.0;
            if (q[s] >= cap[s]) continue;
            ideal = wsum > 0.0 ? (double)rest * w[s] / wsum : (double)rest / (double)open;
            whole = (size_t)floor(ideal);
            if (whole > cap[s] - q[s]) whole = cap[s] - q[s];
            q[s] += whole;
            given += whole;
            rem[s] = q[s] < cap[s] ? ideal - floor(ideal) : -1.0;
        }
        rest -= given;
        while (rest) {
            size_t best = SIZE_MAX, ties = 0;
            for (s = 0; s < ns; s++) {
                if (rem[s] < 0.0) continue;
                if (best == SIZE_MAX || rem[s] > rem[best]) {
                    best = s;
                    ties = 1;
                } else if (rem[s] == rem[best] && sbi_rng_below(rng, ++ties) == 0) {
                    best = s;
                }
            }
            if (best == SIZE_MAX) break;
            q[best]++;
            rest--;
            given++;
            rem[best] = -1.0;
        }
        if (!given) break;
    }
    free(rem);
    if (rest) return too_few(err, k, k - rest);
    return SB_OK;
}

static sb_status quota(const sbi_request *r, sbi_rng *rng, size_t *out, size_t *n, sb_error *err) {
    size_t ns = r->nstrata, s, i;
    size_t *cap = sbi_calloc(ns + 1, sizeof *cap), *q = sbi_calloc(ns + 1, sizeof *q);
    size_t *start = sbi_calloc(ns + 2, sizeof *start), *members = sbi_alloc(r->m + 1, sizeof *members);
    size_t *fill = sbi_calloc(ns + 1, sizeof *fill), *stamp = sbi_calloc(r->ngenera + 1, sizeof *stamp);
    size_t *local = sbi_alloc(r->m + 1, sizeof *local), *gcount = sbi_alloc(r->m + 1, sizeof *gcount);
    size_t *gstart = sbi_alloc(r->m + 2, sizeof *gstart), *byg = sbi_alloc(r->m + 1, sizeof *byg);
    size_t *gorder = sbi_alloc(r->m + 1, sizeof *gorder), *gfam = sbi_alloc(r->m + 1, sizeof *gfam);
    size_t *fam_round = sbi_calloc(r->nfamilies + 1, sizeof *fam_round), round_id = 0;
    bool *taken = sbi_calloc(r->m + 1, sizeof *taken);
    double *w = sbi_calloc(ns + 1, sizeof *w);
    caps c;
    bool have_caps = false;
    sb_status st = SB_OK;
    *n = 0;
    if (!cap || !q || !start || !members || !fill || !stamp || !local || !gcount || !gstart || !byg || !gorder ||
        !gfam || !fam_round || !taken || !w || !(have_caps = caps_init(&c, r))) {
        st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
        goto done;
    }
    /* members of each stratum, as positions in eligible */
    for (i = 0; i < r->m; i++) cap[r->stratum_of[r->eligible[i]]]++;
    for (s = 0; s < ns; s++) start[s + 1] = start[s] + cap[s];
    for (i = 0; i < r->m; i++) {
        size_t t = r->stratum_of[r->eligible[i]];
        members[start[t] + fill[t]++] = i;
    }
    /* the weights: languages, genera (a language without a genus counts as one) or equal */
    for (s = 0; s < ns; s++) {
        if (r->allocation == SBI_ALLOC_LANGUAGES) {
            w[s] = (double)cap[s];
        } else if (r->allocation == SBI_ALLOC_EQUAL) {
            w[s] = cap[s] ? 1.0 : 0.0;
        } else {
            size_t genera = 0;
            for (i = start[s]; i < start[s + 1]; i++) {
                size_t g = r->genus_of[r->eligible[members[i]]];
                if (g == SIZE_MAX) {
                    genera++;
                } else if (stamp[g] != s + 1) {
                    stamp[g] = s + 1;
                    genera++;
                }
            }
            w[s] = (double)genera;
        }
    }
    st = allocate(rng, ns, r->k, r->quota_min, w, cap, q, err);
    if (st != SB_OK) goto done;
    /* within each stratum: genera in random order, a random member of each; then the rest at random */
    for (i = 0; i <= r->ngenera; i++) stamp[i] = SIZE_MAX;
    for (s = 0; s < ns; s++) {
        size_t lo = start[s], len = cap[s], ng = 0, got = 0, j;
        if (!q[s]) continue;
        for (i = 0; i < len; i++) {
            size_t g = r->genus_of[r->eligible[members[lo + i]]];
            if (g == SIZE_MAX || stamp[g] == SIZE_MAX || stamp[g] < lo) {
                if (g != SIZE_MAX) stamp[g] = lo + ng;
                local[i] = ng;
                gfam[ng] = r->family_of[r->eligible[members[lo + i]]];
                gcount[ng++] = 0;
            } else {
                local[i] = stamp[g] - lo;
            }
            gcount[local[i]]++;
        }
        gstart[0] = 0;
        for (j = 0; j < ng; j++) gstart[j + 1] = gstart[j] + gcount[j];
        for (j = 0; j < ng; j++) gcount[j] = 0;
        for (i = 0; i < len; i++) byg[gstart[local[i]] + gcount[local[i]]++] = members[lo + i];
        /*
         * Miestamo et al. (2016: 257): a random genus, then a random member;
         * a family that has given a language is unavailable until every
         * family of the stratum has, when a new round starts. gorder holds
         * the genera not yet used.
         */
        for (j = 0; j < ng; j++) gorder[j] = j;
        {
            size_t left = ng;
            round_id++;
            while (left && got < q[s]) {
                size_t avail = 0, pick = SIZE_MAX, g, pos, f, x;
                for (j = 0; j < left; j++) {
                    f = gfam[gorder[j]];
                    if (f == SIZE_MAX || fam_round[f] != round_id) avail++;
                }
                if (!avail) {
                    round_id++;
                    continue;
                }
                x = (size_t)sbi_rng_below(rng, avail);
                for (j = 0; j < left; j++) {
                    f = gfam[gorder[j]];
                    if ((f == SIZE_MAX || fam_round[f] != round_id) && x-- == 0) {
                        pick = j;
                        break;
                    }
                }
                g = gorder[pick];
                gorder[pick] = gorder[--left];
                f = gfam[g];
                if (f != SIZE_MAX) fam_round[f] = round_id;
                pos = byg[gstart[g] + (size_t)sbi_rng_below(rng, gcount[g])];
                if (!caps_allow(&c, r->eligible[pos])) continue;
                taken[pos] = true;
                caps_add(&c, r->eligible[pos]);
                out[(*n)++] = r->eligible[pos];
                got++;
            }
        }
        if (got < q[s]) {
            for (i = 0; i < len; i++) byg[i] = members[lo + i];
            sbi_rng_select(rng, byg, len, len);
            for (i = 0; i < len && got < q[s]; i++) {
                size_t pos = byg[i];
                if (taken[pos] || !caps_allow(&c, r->eligible[pos])) continue;
                taken[pos] = true;
                caps_add(&c, r->eligible[pos]);
                out[(*n)++] = r->eligible[pos];
                got++;
            }
        }
    }
    if (*n < r->k) st = too_few(err, r->k, *n);
done:
    if (have_caps) caps_free(&c);
    free(cap);
    free(q);
    free(start);
    free(members);
    free(fill);
    free(stamp);
    free(local);
    free(gcount);
    free(gstart);
    free(byg);
    free(gorder);
    free(gfam);
    free(fam_round);
    free(taken);
    free(w);
    return st;
}

/* ---- dv: Diversity Value (Rijkhoff et al. 1993; Rijkhoff & Bakker 1998) ---- */

/*
 * The tree pruned to the eligible languages, as child lists. A node is live
 * if an eligible language is at or below it; non-terminal if it is live and
 * not a tip. Levels and Diversity Value follow Rijkhoff & Bakker (1998:
 * 269-281): the top node is level 0 (excluded), intermediate non-terminal
 * levels below it are 1..L with preterminal lineages extended downward,
 * isolates get DV 1.0, flat families/subfamilies (L = 0, >1 language) get
 * DV 1.5, and N_max is adapted at each recursive level to the deepest sibling
 * under the current mother node.
 */
typedef struct dv_tree {
    const sbi_request *r;
    const sbi_tree *t;
    bool *live;
    size_t *first, *next; /* first live child, next live sibling (SIZE_MAX: none) */
    size_t *tips;         /* eligible languages at or below */
    size_t *L;            /* intermediate non-terminal depth below each node */
    size_t *cnt, *ends, *stack, *depth;
    bool *taken; /* per eligible position */
    long *pos;   /* per dataset language: position in eligible, or -1 */
    caps c;
    size_t *out, *n, k;
} dv_tree;

static bool dv_nonterminal(const dv_tree *d, size_t v) { return d->live[v] && d->t->language[v] < 0; }

/*
 * L and N_x of the intermediate non-terminal levels strictly below v:
 * N[x - 1] for x = 1 .. L; returns L (0 for a tip or a flat node whose
 * children are all terminal languages). cnt and ends must be zero on entry;
 * ends is zero again on return, and the caller clears cnt[0 .. L - 1].
 */
static size_t dv_levels(const dv_tree *d, size_t v) {
    size_t top = 0, maxd = 0, ch, i;
    if (!dv_nonterminal(d, v)) return 0;
    for (ch = d->first[v]; ch != SIZE_MAX; ch = d->next[ch])
        if (dv_nonterminal(d, ch)) {
            d->stack[top] = ch;
            d->depth[top++] = 0;
        }
    if (top == 0) return 0;
    while (top) {
        size_t u = d->stack[--top], du = d->depth[top];
        bool inner = false;
        d->cnt[du]++;
        if (du > maxd) maxd = du;
        for (ch = d->first[u]; ch != SIZE_MAX; ch = d->next[ch])
            if (dv_nonterminal(d, ch)) {
                inner = true;
                d->stack[top] = ch;
                d->depth[top++] = du + 1;
            }
        if (!inner) d->ends[du]++;
    }
    /* N_x: non-terminal nodes at level x, plus preterminal lineages extended downward */
    {
        size_t carried = 0;
        for (i = 0; i <= maxd; i++) {
            size_t here = d->cnt[i];
            d->cnt[i] = here + carried;
            carried += d->ends[i];
            d->ends[i] = 0;
        }
    }
    return maxd + 1;
}

/* Formula (1) of Rijkhoff & Bakker (1998: 271), plus 1.0 (isolate) and 1.5 (flat group, p. 278). */
static double dv_value(size_t tips, const size_t *N, size_t L, size_t nmax) {
    double c, sum, nm;
    size_t x;
    if (tips <= 1) return 1.0;
    if (L == 0) return 1.5;
    nm = (double)(nmax > 0 ? nmax : 1);
    c = (double)N[0];
    sum = c;
    for (x = 2; x <= L; x++) {
        c += (double)(N[x - 1] - N[x - 2]) * (nm - (double)(x - 1)) / nm;
        sum += c;
    }
    return sum / (double)L;
}

/*
 * Three-phase allocation of Rijkhoff & Bakker (1998: 271-273, Table 6) when
 * q > nc, respecting each child's capacity cap[i].
 */
static sb_status dv_allocate(sbi_rng *rng, size_t nc, size_t q, const double *w, const size_t *cap, size_t *share,
                             sb_error *err) {
    bool *p1 = sbi_calloc(nc + 1, sizeof *p1);
    double *exact = sbi_calloc(nc + 1, sizeof *exact);
    double S = 0.0, thresh;
    size_t i, n1 = 0, used = 0, rem_q;
    if (!p1 || !exact) {
        free(p1);
        free(exact);
        return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    }
    for (i = 0; i < nc; i++) S += w[i];
    thresh = S / (double)q;
    /* Phase 1: children with DV < S_DV / q (or capacity 1) receive 1 language */
    for (i = 0; i < nc; i++) {
        if (w[i] < thresh || cap[i] <= 1) {
            p1[i] = true;
            share[i] = 1;
            n1++;
            used++;
        }
    }
    /* Phase 2: remaining q - n1 languages rounded proportionally over remaining children */
    rem_q = q - n1;
    for (i = 0; i < nc; i++) {
        size_t r;
        if (p1[i]) continue;
        exact[i] = (double)rem_q * w[i] / S;
        r = (size_t)floor(exact[i] + 0.5);
        if (r < 1) r = 1;
        if (r > cap[i]) r = cap[i];
        share[i] = r;
        used += r;
    }
    /* Phase 3: pad or trim by largest/smallest remainder (exact - share) */
    while (used < q) {
        size_t best = SIZE_MAX, ties = 0;
        double best_r = -1e300;
        for (i = 0; i < nc; i++) {
            double rem;
            if (p1[i] || share[i] >= cap[i]) continue;
            rem = exact[i] - (double)share[i];
            if (best == SIZE_MAX || rem > best_r + 1e-12) {
                best = i;
                best_r = rem;
                ties = 1;
            } else if (fabs(rem - best_r) <= 1e-12) {
                ties++;
                if (sbi_rng_below(rng, ties) == 0) best = i;
            }
        }
        /* If all Phase-2 children are at capacity, spill to Phase-1 children with room */
        if (best == SIZE_MAX) {
            for (i = 0; i < nc; i++) {
                double ratio;
                if (share[i] >= cap[i]) continue;
                ratio = w[i] / (double)share[i];
                if (best == SIZE_MAX || ratio > best_r + 1e-12) {
                    best = i;
                    best_r = ratio;
                    ties = 1;
                } else if (fabs(ratio - best_r) <= 1e-12) {
                    ties++;
                    if (sbi_rng_below(rng, ties) == 0) best = i;
                }
            }
        }
        if (best == SIZE_MAX) break;
        share[best]++;
        used++;
    }
    while (used > q) {
        size_t best = SIZE_MAX, ties = 0;
        double best_r = 1e300;
        for (i = 0; i < nc; i++) {
            double rem;
            if (p1[i] || share[i] <= 1) continue;
            rem = exact[i] - (double)share[i];
            if (best == SIZE_MAX || rem < best_r - 1e-12) {
                best = i;
                best_r = rem;
                ties = 1;
            } else if (fabs(rem - best_r) <= 1e-12) {
                ties++;
                if (sbi_rng_below(rng, ties) == 0) best = i;
            }
        }
        if (best == SIZE_MAX) break;
        share[best]--;
        used--;
    }
    free(p1);
    free(exact);
    return SB_OK;
}

static bool dv_take(dv_tree *d, size_t node) {
    long lang = d->t->language[node], p;
    if (lang < 0) return false;
    p = d->pos[lang];
    if (p < 0 || d->taken[p] || !caps_allow(&d->c, (size_t)lang)) return false;
    d->taken[p] = true;
    caps_add(&d->c, (size_t)lang);
    d->out[(*d->n)++] = (size_t)lang;
    return true;
}

/*
 * q languages from the subtree of v: if q < nc, draw q children without
 * replacement with probability proportional to their DV (Strategy c, Rijkhoff
 * & Bakker 1998: 276-277, 281); if q == nc, one each; if q > nc, three-phase
 * allocation (pp. 271-273). N_max is adapted to the deepest child of v (p. 273).
 */
static sb_status dv_assign(dv_tree *d, sbi_rng *rng, size_t v, size_t q, sb_error *err) {
    size_t nc = 0, ch, i, nmax = 0;
    size_t *kids, *cap, *share;
    double *w;
    sb_status st = SB_OK;
    if (q == 0) return SB_OK;
    if (d->t->language[v] >= 0) {
        dv_take(d, v);
        return SB_OK;
    }
    for (ch = d->first[v]; ch != SIZE_MAX; ch = d->next[ch]) {
        nc++;
        if (d->L[ch] > nmax) nmax = d->L[ch];
    }
    if (nmax == 0) nmax = 1;
    kids = sbi_alloc(nc + 1, sizeof *kids);
    cap = sbi_alloc(nc + 1, sizeof *cap);
    share = sbi_calloc(nc + 1, sizeof *share);
    w = sbi_alloc(nc + 1, sizeof *w);
    if (!kids || !cap || !share || !w) {
        st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
        goto done;
    }
    i = 0;
    for (ch = d->first[v]; ch != SIZE_MAX; ch = d->next[ch]) {
        size_t Lc = dv_levels(d, ch);
        kids[i] = ch;
        cap[i] = d->tips[ch];
        w[i++] = dv_value(d->tips[ch], d->cnt, Lc, nmax);
        if (Lc > 0) memset(d->cnt, 0, Lc * sizeof *d->cnt);
    }
    if (q < nc) {
        size_t got;
        for (got = 0; got < q; got++) {
            double total = 0.0, x;
            size_t pick = SIZE_MAX;
            for (i = 0; i < nc; i++)
                if (!share[i]) total += w[i];
            x = sbi_rng_unit(rng) * total;
            for (i = 0; i < nc; i++) {
                if (share[i]) continue;
                pick = i;
                if (x < w[i]) break;
                x -= w[i];
            }
            share[pick] = 1;
        }
    } else if (q == nc) {
        for (i = 0; i < nc; i++) share[i] = 1;
    } else {
        st = dv_allocate(rng, nc, q, w, cap, share, err);
        if (st != SB_OK) goto done;
    }
    for (i = 0; i < nc && st == SB_OK; i++) st = dv_assign(d, rng, kids[i], share[i], err);
done:
    free(kids);
    free(cap);
    free(share);
    free(w);
    return st;
}

static sb_status diversity_value(const sbi_request *r, sbi_rng *rng, size_t *out, size_t *n, sb_error *err) {
    const sbi_tree *t = r->tree;
    size_t nodes = t->nodes, v, i;
    dv_tree d;
    bool have_caps = false;
    sb_status st = SB_OK;
    *n = 0;
    memset(&d, 0, sizeof d);
    d.r = r;
    d.t = t;
    d.out = out;
    d.n = n;
    d.live = sbi_calloc(nodes, sizeof *d.live);
    d.first = sbi_alloc(nodes, sizeof *d.first);
    d.next = sbi_alloc(nodes, sizeof *d.next);
    d.tips = sbi_calloc(nodes, sizeof *d.tips);
    d.L = sbi_calloc(nodes, sizeof *d.L);
    d.cnt = sbi_calloc(nodes + 1, sizeof *d.cnt);
    d.ends = sbi_calloc(nodes + 1, sizeof *d.ends);
    d.stack = sbi_alloc(nodes + 1, sizeof *d.stack);
    d.depth = sbi_alloc(nodes + 1, sizeof *d.depth);
    d.taken = sbi_calloc(r->m + 1, sizeof *d.taken);
    d.pos = sbi_alloc(r->ds->n + 1, sizeof *d.pos);
    if (!d.live || !d.first || !d.next || !d.tips || !d.L || !d.cnt || !d.ends || !d.stack || !d.depth || !d.taken ||
        !d.pos || !(have_caps = caps_init(&d.c, r))) {
        st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
        goto done;
    }
    if (r->k > r->m) {
        st = too_few(err, r->k, r->m);
        goto done;
    }
    for (i = 0; i < r->ds->n; i++) d.pos[i] = -1;
    for (i = 0; i < r->m; i++) {
        d.pos[r->eligible[i]] = (long)i;
        d.live[t->tip_of[r->eligible[i]]] = true;
        d.tips[t->tip_of[r->eligible[i]]] = 1;
    }
    for (v = nodes; v-- > 1;)
        if (d.live[v]) {
            d.live[t->parent[v]] = true;
            d.tips[t->parent[v]] += d.tips[v];
        }
    /* child lists in preorder (children added in reverse, so walk backwards) */
    for (v = 0; v < nodes; v++) d.first[v] = d.next[v] = SIZE_MAX;
    for (v = nodes; v-- > 1;)
        if (d.live[v]) {
            size_t p = (size_t)t->parent[v];
            d.next[v] = d.first[p];
            d.first[p] = v;
        }
    /* L[v]: number of intermediate non-terminal levels strictly below v */
    for (v = 1; v < nodes; v++) {
        d.L[v] = dv_levels(&d, v);
        if (d.L[v] > 0) memset(d.cnt, 0, d.L[v] * sizeof *d.cnt);
    }
    st = dv_assign(&d, rng, 0, r->k, err);
    /* languages a cap kept out are replaced at random */
    if (st == SB_OK && *n < r->k) {
        size_t *rest = d.stack, nr = 0;
        for (i = 0; i < r->m; i++)
            if (!d.taken[i]) rest[nr++] = i;
        sbi_rng_select(rng, rest, nr, nr);
        for (i = 0; i < nr && *n < r->k; i++) {
            size_t lang = r->eligible[rest[i]];
            if (!caps_allow(&d.c, lang)) continue;
            caps_add(&d.c, lang);
            out[(*n)++] = lang;
        }
        if (*n < r->k) st = too_few(err, r->k, *n);
    }
done:
    if (have_caps) caps_free(&d.c);
    free(d.live);
    free(d.first);
    free(d.next);
    free(d.tips);
    free(d.L);
    free(d.cnt);
    free(d.ends);
    free(d.stack);
    free(d.depth);
    free(d.taken);
    free(d.pos);
    return st;
}

sb_status sbi_strategy_run(const sbi_request *r, sbi_rng *rng, size_t *out, size_t *n, sb_error *err) {
    if (r->k == 0 && r->strategy != SBI_GENUS_ONE && r->strategy != SBI_FAMILY_ONE && r->strategy != SBI_GRID &&
        r->strategy != SBI_PERKINS)
        return sbi_fail(err, SB_ERR_ARGUMENT, "k, the sample size, must be at least 1");
    switch (r->strategy) {
    case SBI_RANDOM: return sbi_strategy_random(r, rng, r->k, out, n, err);
    case SBI_GENUS_ONE: return one_per_group(r, rng, r->genus_of, r->ngenera, out, n, err);
    case SBI_FAMILY_ONE: return one_per_group(r, rng, r->family_of, r->nfamilies, out, n, err);
    case SBI_GREEDY_PD: return greedy_pd(r, rng, out, n, err);
    case SBI_MAXMIN: return maxmin(r, rng, out, n, err);
    case SBI_SAMBA: return samba_standard(r, rng, out, n, err);
    case SBI_SAMBA_PROGRESSIVE: return samba_progressive(r, rng, out, n, err);
    case SBI_WEIGHTED: return weighted(r, rng, out, n, err);
    case SBI_GRID: return grid(r, rng, out, n, err);
    case SBI_QUOTA:
    case SBI_GM: return quota(r, rng, out, n, err);
    case SBI_DV: return diversity_value(r, rng, out, n, err);
    case SBI_PERKINS: return perkins(r, rng, out, n, err);
    }
    return sbi_fail(err, SB_ERR_ARGUMENT, "unknown strategy");
}
