#include <math.h>
#include <stdlib.h>

#include "check.h"
#include "fixture.h"

static double get(const sb_report *r, const char *key) {
    size_t i;
    for (i = 0; i < sb_report_count(r); i++)
        if (strcmp(sb_report_key(r, i), key) == 0) return sb_report_value(r, i);
    fprintf(stderr, "no key %s\n", key);
    return -12345.0;
}

static sb_report *eval(const sb_dataset *ds, const char *const *kv, const char *const *ids, size_t n) {
    sb_params *p = params(kv);
    sb_report *rep = NULL;
    size_t m[16], i;
    sb_error err;
    for (i = 0; i < n; i++) m[i] = (size_t)sb_dataset_index(ds, ids[i]);
    if (sb_evaluate(ds, p, m, n, &rep, &err) != SB_OK) fprintf(stderr, "evaluate: %s\n", err.message);
    sb_params_free(p);
    return rep;
}

int main(void) {
    sb_dataset *ds = fixture();
    sb_report *r;
    const char *none[] = {NULL};
    CHECK(ds != NULL);
    {
        const char *ids[] = {"a1", "a2", "b1", "c1"};
        r = eval(ds, none, ids, 4);
        CHECK(r != NULL);
        CHECK(get(r, "size") == 4);
        CHECK(get(r, "genera") == 3 && get(r, "families") == 3);
        CHECK_NEAR(get(r, "genus_coverage"), 3.0 / 6.0, 1e-12); /* of A1 A2 B1 B2 C1 i1 */
        CHECK(get(r, "genus_duplicates") == 1 && get(r, "family_duplicates") == 1);
        CHECK(get(r, "macroareas") == 3);
        CHECK_NEAR(get(r, "macroarea_coverage"), 3.0 / 4.0, 1e-12);
        /* PD: a1 .3 a2 .3 A1 .5 A .2; b1 .1 B1 .8 B .1; c1 .4 C .6 = 3.3 */
        CHECK_NEAR(get(r, "pd"), 3.3, 1e-12);
        /* pairs: a1a2 .6, a1b1 2.0, a1c1 2.0, a2b1 2.0, a2c1 2.0, b1c1 2.0 => 10.6 / 6 */
        CHECK_NEAR(get(r, "mpd"), 10.6 / 6.0, 1e-12);
        /* nearest: a1 .6 a2 .6 b1 2 c1 2 */
        CHECK_NEAR(get(r, "mntd"), 5.2 / 4.0, 1e-12);
        /* score: tree distance scaled by its maximum, 2.0 */
        CHECK_NEAR(get(r, "score"), 10.6 / 6.0 / 2.0, 1e-12);
        /* within families: only a1-a2 */
        CHECK_NEAR(get(r, "mpd_within"), 0.6, 1e-12);
        CHECK_NEAR(get(r, "score_within"), 0.6 / 2.0, 1e-12);
        CHECK(get(r, "geo_mean_km") > 1000.0);
        CHECK_NEAR(get(r, "geo_min_km"), sb_great_circle_km(50, 10, 51, 11), 1e-9);
        CHECK(get(r, "outside_universe") == 0);
        sb_report_free(r);
    }
    {
        /* forest: families 0.5 x (2 x root height 1.0) apart; each covered family adds 0.5 to PD */
        const char *kv[] = {"between=0.5", NULL};
        const char *kv0[] = {"between=0", NULL};
        const char *ids[] = {"a1", "a2", "b1", "c1"};
        r = eval(ds, kv, ids, 4);
        CHECK_NEAR(get(r, "pd"), 1.1 + 0.9 + 0.4 + 1.5, 1e-12);
        CHECK_NEAR(get(r, "mpd"), (0.6 + 5 * 1.0) / 6.0, 1e-12);
        CHECK_NEAR(get(r, "score"), (0.6 + 5 * 1.0) / 6.0 / 1.8, 1e-12); /* scaled by the largest: b1-b3, 1.8 */
        sb_report_free(r);
        r = eval(ds, kv0, ids, 4);
        CHECK_NEAR(get(r, "pd"), 1.1 + 0.9 + 0.4, 1e-12);
        sb_report_free(r);
    }
    {
        /* the isolate has no coordinates: geographic measures do not apply */
        const char *ids[] = {"a1", "i1"};
        r = eval(ds, none, ids, 2);
        CHECK(isnan(get(r, "geo_mean_km")) && !isnan(get(r, "pd")));
        CHECK(isnan(get(r, "mpd_within"))); /* no two languages of one family */
        sb_report_free(r);
    }
    {
        /* percentiles: one per genus beats random samples of six on genus coverage */
        const char *kv[] = {"baseline=500", "seed=1", NULL};
        const char *ids[] = {"a1", "a4", "b1", "b3", "c1", "i1"};
        r = eval(ds, kv, ids, 6);
        CHECK(get(r, "baseline") == 500);
        CHECK(get(r, "genus_coverage_percentile") > 0.95);
        CHECK(get(r, "genus_duplicates_percentile") < 0.05);
        CHECK(get(r, "pd_percentile") > 0.9);
        sb_report_free(r);
    }
    {
        /* the universe sets the denominators; members outside it are counted */
        const char *kv[] = {"where=family=A", NULL};
        const char *ids[] = {"a1", "a4", "b1"};
        r = eval(ds, kv, ids, 3);
        CHECK_NEAR(get(r, "genus_coverage"), 3.0 / 2.0, 1e-12);
        CHECK(get(r, "outside_universe") == 1);
        sb_report_free(r);
    }
    sb_dataset_free(ds);
    DONE();
}
