#include <math.h>
#include <stdlib.h>

#include "check.h"
#include "dataset.h"
#include "fixture.h"

/* Draws with the given parameters; returns the result or NULL (status in *st). */
static sb_result *draw(const sb_dataset *ds, const char *const *kv, sb_status *st) {
    sb_params *p = params(kv);
    sb_result *r = NULL;
    sb_error err;
    *st = p ? sb_sample(ds, p, &r, &err) : SB_ERR_ARGUMENT;
    if (*st != SB_OK && *st != SB_ERR_INFEASIBLE) fprintf(stderr, "  (%s)\n", err.message);
    sb_params_free(p);
    return r;
}

static bool distinct(const size_t *m, size_t n) {
    size_t i, j;
    for (i = 0; i < n; i++)
        for (j = i + 1; j < n; j++)
            if (m[i] == m[j]) return false;
    return true;
}

static size_t count_attr(const sb_dataset *ds, const size_t *m, size_t n, const char *col, const char *v) {
    size_t i, k = 0;
    for (i = 0; i < n; i++) k += strcmp(sb_dataset_attribute(ds, m[i], col), v) == 0;
    return k;
}

static bool same(const sb_result *a, const sb_result *b) {
    size_t s;
    if (sb_result_count(a) != sb_result_count(b)) return false;
    for (s = 0; s < sb_result_count(a); s++) {
        if (sb_result_size(a, s) != sb_result_size(b, s)) return false;
        if (memcmp(sb_result_members(a, s), sb_result_members(b, s), sb_result_size(a, s) * sizeof(size_t)))
            return false;
    }
    return strcmp(sb_result_recipe(a), sb_result_recipe(b)) == 0;
}

/* Rooted PD of a set, for the brute-force check. */
static double pd(const sbi_tree *t, const size_t *m, size_t n) {
    bool mark[64] = {false};
    double total = 0.0;
    size_t i;
    for (i = 0; i < n; i++) {
        size_t u = (size_t)t->tip_of[m[i]];
        while (u != 0 && !mark[u]) {
            mark[u] = true;
            total += t->length[u];
            u = (size_t)t->parent[u];
        }
    }
    return total;
}

int main(void) {
    sb_dataset *ds = fixture();
    sb_status st;
    sb_result *r, *r2;
    size_t s;
    CHECK(ds != NULL);

    /* random: k distinct languages, the same for the same seed, different for another */
    {
        const char *kv[] = {"k=5", "seed=7", "samples=20", NULL};
        const char *kv2[] = {"k=5", "seed=8", "samples=20", NULL};
        const char *kv3[] = {"k=5", "seed=hello", NULL};
        r = draw(ds, kv, &st);
        CHECK(st == SB_OK && sb_result_count(r) == 20);
        for (s = 0; r && s < 20; s++) CHECK(sb_result_size(r, s) == 5 && distinct(sb_result_members(r, s), 5));
        r2 = draw(ds, kv, &st);
        CHECK(r && r2 && same(r, r2));
        sb_result_free(r2);
        r2 = draw(ds, kv2, &st);
        CHECK(r && r2 && !same(r, r2));
        CHECK(r && strstr(sb_result_recipe(r), "strategy=random; k=5; samples=20; seed=7") != NULL);
        CHECK(r && strstr(sb_result_recipe(r), "dataset=fixture") != NULL);
        sb_result_free(r);
        sb_result_free(r2);
        r = draw(ds, kv3, &st);
        CHECK(st == SB_OK);
        sb_result_free(r);
    }
    /* filters and caps */
    {
        const char *kv[] = {"k=4", "where=macroarea=Africa", "samples=30", NULL};
        const char *kv2[] = {"k=5", "where=macroarea=Africa", NULL};
        const char *kv3[] = {"k=6", "require=wals", "where=family!=C", "samples=30", NULL};
        const char *kv4[] = {"k=6", "max_per_family=2", "samples=30", NULL};
        const char *kv5[] = {"k=9", "max_per_family=2", NULL};
        const char *kv6[] = {"k=3", "ids=a1,b1,c1", NULL};
        const char *kv7[] = {"k=2", "ids=a1,b1,c1", "exclude=b1", NULL};
        r = draw(ds, kv, &st);
        for (s = 0; r && s < 30; s++)
            CHECK(count_attr(ds, sb_result_members(r, s), 4, "family", "B") +
                      count_attr(ds, sb_result_members(r, s), 4, "genus", "A2") ==
                  4); /* b1 b2 b3 a4 */
        sb_result_free(r);
        r = draw(ds, kv2, &st);
        CHECK(st == SB_ERR_INFEASIBLE && !r);
        r = draw(ds, kv3, &st);
        CHECK(st == SB_OK);
        for (s = 0; r && s < 30; s++) {
            CHECK(count_attr(ds, sb_result_members(r, s), 6, "wals", "1") == 6);
            CHECK(count_attr(ds, sb_result_members(r, s), 6, "family", "C") == 0);
        }
        sb_result_free(r);
        r = draw(ds, kv4, &st);
        for (s = 0; r && s < 30; s++) {
            const size_t *m = sb_result_members(r, s);
            CHECK(count_attr(ds, m, 6, "family", "A") <= 2 && count_attr(ds, m, 6, "family", "C") <= 2);
        }
        sb_result_free(r);
        r = draw(ds, kv5, &st); /* 2 + 2 + 2 + 1 = 7 at most */
        CHECK(st == SB_ERR_INFEASIBLE);
        r = draw(ds, kv6, &st);
        CHECK(st == SB_OK && r && sb_result_size(r, 0) == 3);
        sb_result_free(r);
        r = draw(ds, kv7, &st);
        CHECK(st == SB_OK && r && count_attr(ds, sb_result_members(r, 0), 2, "family", "B") == 0);
        sb_result_free(r);
    }
    /* one per genus: all six genera, or k of them; one per family */
    {
        const char *kv[] = {"strategy=genus", "samples=30", NULL};
        const char *kv2[] = {"strategy=genus", "k=3", "samples=30", NULL};
        const char *kv3[] = {"strategy=family", NULL};
        const char *kv4[] = {"strategy=genus", "k=7", NULL};
        const char *kv5[] = {"strategy=genus", "max_per_family=1", "samples=10", NULL};
        r = draw(ds, kv, &st);
        for (s = 0; r && s < 30; s++) {
            const size_t *m = sb_result_members(r, s);
            CHECK(sb_result_size(r, s) == 6);
            CHECK(count_attr(ds, m, 6, "genus", "A1") == 1 && count_attr(ds, m, 6, "genus", "C1") == 1);
            CHECK(count_attr(ds, m, 6, "genus", "i1") == 1);
        }
        sb_result_free(r);
        r = draw(ds, kv2, &st);
        for (s = 0; r && s < 30; s++) {
            const size_t *m = sb_result_members(r, s);
            size_t g;
            const char *names[] = {"A1", "A2", "B1", "B2", "C1", "i1"};
            CHECK(sb_result_size(r, s) == 3);
            for (g = 0; g < 6; g++) CHECK(count_attr(ds, m, 3, "genus", names[g]) <= 1);
        }
        sb_result_free(r);
        r = draw(ds, kv3, &st);
        CHECK(r && sb_result_size(r, 0) == 4);
        sb_result_free(r);
        r = draw(ds, kv4, &st);
        CHECK(st == SB_ERR_INFEASIBLE);
        r = draw(ds, kv5, &st);
        for (s = 0; r && s < 10; s++) CHECK(sb_result_size(r, s) == 4);
        sb_result_free(r);
    }
    /* greedy PD: as much PD as the best subset of each size (brute force) */
    {
        const sbi_tree *t = sbi_dataset_tree(ds, "glottolog-asjp");
        size_t k;
        for (k = 1; k <= 6; k++) {
            char kk[16];
            const char *kv[] = {"strategy=greedy-pd", kk, "seed=3", NULL};
            double best = 0.0;
            unsigned mask;
            snprintf(kk, sizeof kk, "k=%zu", k);
            r = draw(ds, kv, &st);
            CHECK(st == SB_OK);
            for (mask = 0; mask < (1u << 13); mask++) {
                size_t m[13], n = 0, i;
                for (i = 0; i < 13; i++)
                    if (mask & (1u << i)) m[n++] = i;
                if (n == k) {
                    double v = pd(t, m, n);
                    if (v > best) best = v;
                }
            }
            CHECK(r && fabs(pd(t, sb_result_members(r, 0), k) - best) < 1e-12);
            sb_result_free(r);
        }
    }
    /* greedy PD in a forest (between): optimal against the evaluated PD of every subset */
    {
        const char *betweens[] = {"between=0", "between=0.3", "between=2"};
        size_t b, k;
        for (b = 0; b < 3; b++) {
            for (k = 1; k <= 5; k++) {
                char kk[16];
                const char *kv[] = {"strategy=greedy-pd", kk, "seed=3", betweens[b], NULL};
                const char *ev[] = {betweens[b], NULL};
                sb_params *pe = params(ev);
                double best = -1.0, got = -2.0;
                unsigned mask;
                snprintf(kk, sizeof kk, "k=%zu", k);
                r = draw(ds, kv, &st);
                CHECK(st == SB_OK);
                for (mask = 0; mask < (1u << 13); mask++) {
                    size_t m[13], n = 0, i;
                    sb_report *rep = NULL;
                    for (i = 0; i < 13; i++)
                        if (mask & (1u << i)) m[n++] = i;
                    if (n != k) continue;
                    if (sb_evaluate(ds, pe, m, n, &rep, NULL) == SB_OK) {
                        double v = sb_report_value(rep, 9); /* pd */
                        if (v > best) best = v;
                    }
                    sb_report_free(rep);
                }
                if (r) {
                    sb_report *rep = NULL;
                    if (sb_evaluate(ds, pe, sb_result_members(r, 0), k, &rep, NULL) == SB_OK)
                        got = sb_report_value(rep, 9);
                    CHECK(rep && strcmp(sb_report_key(rep, 9), "pd") == 0);
                    sb_report_free(rep);
                }
                CHECK(fabs(got - best) < 1e-12);
                sb_result_free(r);
                sb_params_free(pe);
            }
        }
    }
    /* max-min dispersion: the farthest from those chosen, each step */
    {
        const char *kv[] = {"strategy=maxmin", "k=4", "distance=tree", "samples=10", NULL};
        const sbi_tree *t = sbi_dataset_tree(ds, "glottolog-asjp");
        r = draw(ds, kv, &st);
        CHECK(st == SB_OK);
        for (s = 0; r && s < 10; s++) {
            const size_t *m = sb_result_members(r, s);
            size_t step;
            for (step = 1; step < 4; step++) {
                /* m[step] maximizes the distance to its nearest among m[0..step) */
                double chosen = HUGE_VAL, best = 0.0;
                size_t i, x;
                for (i = 0; i < step; i++) {
                    double d = sbi_tree_distance(t, m[i], m[step]);
                    if (d < chosen) chosen = d;
                }
                for (x = 0; x < 13; x++) {
                    double near = HUGE_VAL;
                    for (i = 0; i < step; i++) {
                        double d = sbi_tree_distance(t, m[i], x);
                        if (d < near) near = d;
                    }
                    if (near > best) best = near;
                }
                CHECK(fabs(chosen - best) < 1e-12);
            }
        }
        sb_result_free(r);
    }
    /* geo excludes the language without coordinates; samba strategies run and respect k */
    {
        const char *kv[] = {"strategy=maxmin", "k=12", "distance=geo", NULL};
        const char *kv2[] = {"strategy=maxmin", "k=13", "distance=geo", NULL};
        const char *kv3[] = {"strategy=samba", "k=4", "candidates=50", "distance=tree*2,geo", NULL};
        const char *kv4[] = {"strategy=samba-progressive", "k=5", "pool=0.5", "distance=tree,geo",
                             "scaling=quantile", NULL};
        const char *kv5[] = {"strategy=samba", "k=4", "candidates=20", "scaling=zscore", NULL};
        r = draw(ds, kv, &st);
        CHECK(st == SB_OK && r && count_attr(ds, sb_result_members(r, 0), 12, "family", "i1") == 0);
        sb_result_free(r);
        r = draw(ds, kv2, &st);
        CHECK(st == SB_ERR_INFEASIBLE);
        r = draw(ds, kv3, &st);
        CHECK(st == SB_OK && r && sb_result_size(r, 0) == 4 && distinct(sb_result_members(r, 0), 4));
        sb_result_free(r);
        r = draw(ds, kv4, &st);
        CHECK(st == SB_OK && r && sb_result_size(r, 0) == 5 && distinct(sb_result_members(r, 0), 5));
        sb_result_free(r);
        r = draw(ds, kv5, &st);
        CHECK(st == SB_OK);
        sb_result_free(r);
    }
    /* errors */
    {
        sb_params *p = sb_params_new();
        sb_error err;
        CHECK(sb_params_set(p, "nope", "1", &err) == SB_ERR_UNKNOWN);
        CHECK(sb_params_set(p, "k", "-1", &err) == SB_ERR_PARSE);
        CHECK(sb_params_set(p, "k", "1.5", &err) == SB_ERR_PARSE);
        CHECK(sb_params_set(p, "strategy", "rand", &err) == SB_ERR_PARSE);
        CHECK(sb_params_set(p, "pool", "0", &err) == SB_ERR_PARSE);
        CHECK(sb_params_set(p, "where", "a;b", &err) == SB_ERR_PARSE);
        CHECK(sb_params_get(p, "k") == NULL);
        CHECK_OK(sb_params_set(p, "k", "3", &err));
        CHECK(strcmp(sb_params_get(p, "k"), "3") == 0);
        sb_params_free(p);
    }
    {
        const char *kv[] = {"strategy=random", NULL};
        const char *kv2[] = {"k=2", "where=nocolumn=x", NULL};
        const char *kv3[] = {"k=2", "ids=zz", NULL};
        const char *kv4[] = {"strategy=maxmin", "k=2", "distance=matrix:none", NULL};
        const char *kv5[] = {"k=2", "tree=none", NULL};
        r = draw(ds, kv, &st);
        CHECK(st == SB_ERR_ARGUMENT);
        r = draw(ds, kv2, &st);
        CHECK(st == SB_ERR_UNKNOWN);
        r = draw(ds, kv3, &st);
        CHECK(st == SB_ERR_UNKNOWN);
        r = draw(ds, kv4, &st);
        CHECK(st == SB_ERR_UNKNOWN);
        r = draw(ds, kv5, &st);
        CHECK(st == SB_ERR_UNKNOWN);
    }
    sb_dataset_free(ds);
    DONE();
}
