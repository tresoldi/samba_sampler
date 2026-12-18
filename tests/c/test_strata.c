/* quota, grid and weighted strategies, and overlap control across samples (max_uses). */
#include <math.h>
#include <stdlib.h>

#include "check.h"
#include "fixture.h"

static sb_result *draw(const sb_dataset *ds, const char *const *kv, sb_status *st) {
    sb_params *p = params(kv);
    sb_result *r = NULL;
    sb_error err;
    *st = p ? sb_sample(ds, p, &r, &err) : SB_ERR_ARGUMENT;
    sb_params_free(p);
    return r;
}

static size_t count_attr(const sb_dataset *ds, const size_t *m, size_t n, const char *col, const char *v) {
    size_t i, k = 0;
    for (i = 0; i < n; i++) k += strcmp(sb_dataset_attribute(ds, m[i], col), v) == 0;
    return k;
}

/* languages of the sample whose macroarea starts with `area` */
static size_t in_area(const sb_dataset *ds, const size_t *m, size_t n, const char *area) {
    size_t i, k = 0;
    for (i = 0; i < n; i++) k += strncmp(sb_dataset_attribute(ds, m[i], "macroarea"), area, strlen(area)) == 0;
    return k;
}

static size_t index_of(const sb_dataset *ds, const char *id) { return (size_t)sb_dataset_index(ds, id); }

/* how often `id` is the single language drawn by k=1 with seeds 0 .. n - 1 */
static double frequency(const sb_dataset *ds, const char *weighting, const char *id, int n) {
    char seed[32], w[32];
    int s, hits = 0;
    snprintf(w, sizeof w, "weighting=%s", weighting);
    for (s = 0; s < n; s++) {
        const char *kv[] = {"strategy=weighted", "k=1", w, seed, NULL};
        sb_status st;
        sb_result *r;
        snprintf(seed, sizeof seed, "seed=%d", s);
        r = draw(ds, kv, &st);
        if (r && sb_result_members(r, 0)[0] == index_of(ds, id)) hits++;
        sb_result_free(r);
    }
    return (double)hits / n;
}

int main(void) {
    sb_dataset *ds = fixture();
    sb_status st;
    sb_result *r;
    size_t s;
    CHECK(ds != NULL);

    /*
     * quota on macroareas (a language's first): Eurasia a1-a5 (genera A1, A2),
     * Africa b1-b3 (B1, B2), South America c1-c4 (C1), Papunesia i1.
     */
    {
        const char *kv[] = {"strategy=quota", "k=6", "samples=30", NULL};
        r = draw(ds, kv, &st);
        CHECK(st == SB_OK);
        for (s = 0; r && s < 30; s++) {
            const size_t *m = sb_result_members(r, s);
            CHECK(in_area(ds, m, 6, "Eurasia") == 2 && in_area(ds, m, 6, "Africa") == 2);
            CHECK(in_area(ds, m, 6, "South America") == 1 && in_area(ds, m, 6, "Papunesia") == 1);
            /* one per genus first: Eurasia's two are from A1 and A2 */
            CHECK(count_attr(ds, m, 6, "genus", "A1") == 1 && count_attr(ds, m, 6, "genus", "A2") == 1);
            CHECK(count_attr(ds, m, 6, "genus", "B1") == 1 && count_attr(ds, m, 6, "genus", "B2") == 1);
        }
        sb_result_free(r);
    }
    {
        /* genera 2, 2, 1, 1 for k = 3: one each to Eurasia and Africa, the third to either of the others */
        const char *kv[] = {"strategy=quota", "k=3", "samples=40", NULL};
        size_t sa = 0, pap = 0;
        r = draw(ds, kv, &st);
        CHECK(st == SB_OK);
        for (s = 0; r && s < 40; s++) {
            const size_t *m = sb_result_members(r, s);
            CHECK(in_area(ds, m, 3, "Eurasia") == 1 && in_area(ds, m, 3, "Africa") == 1);
            sa += in_area(ds, m, 3, "South America");
            pap += in_area(ds, m, 3, "Papunesia");
        }
        CHECK(sa + pap == 40 && sa > 5 && pap > 5);
        sb_result_free(r);
    }
    {
        /* equal shares of 8: Papunesia holds one, the spare goes to one of the others */
        const char *kv[] = {"strategy=quota", "k=8", "allocation=equal", "samples=20", NULL};
        r = draw(ds, kv, &st);
        CHECK(st == SB_OK);
        for (s = 0; r && s < 20; s++) {
            const size_t *m = sb_result_members(r, s);
            size_t eu = in_area(ds, m, 8, "Eurasia"), af = in_area(ds, m, 8, "Africa");
            size_t am = in_area(ds, m, 8, "South America");
            CHECK(in_area(ds, m, 8, "Papunesia") == 1 && eu + af + am == 7);
            CHECK(eu >= 2 && eu <= 3 && af >= 2 && af <= 3 && am >= 2 && am <= 3);
        }
        sb_result_free(r);
    }
    {
        /* by languages, 5 : 3 : 4 : 1 of 13, so everything */
        const char *kv[] = {"strategy=quota", "k=13", "allocation=languages", NULL};
        const char *kv2[] = {"strategy=quota", "k=4", "quota_min=1", "allocation=languages", NULL};
        const char *kv3[] = {"strategy=quota", "k=3", "quota_min=1", NULL};
        const char *kv4[] = {"strategy=quota", "k=3", "stratum=nothing", NULL};
        const char *kv5[] = {"strategy=quota", "k=6", "stratum=family", "allocation=equal", NULL};
        r = draw(ds, kv, &st);
        CHECK(st == SB_OK && sb_result_size(r, 0) == 13);
        sb_result_free(r);
        r = draw(ds, kv2, &st);
        CHECK(st == SB_OK);
        if (r) {
            const size_t *m = sb_result_members(r, 0);
            CHECK(in_area(ds, m, 4, "Eurasia") == 1 && in_area(ds, m, 4, "Papunesia") == 1);
        }
        sb_result_free(r);
        r = draw(ds, kv3, &st);
        CHECK(st == SB_ERR_INFEASIBLE && !r);
        r = draw(ds, kv4, &st);
        CHECK(st == SB_ERR_MISSING && !r);
        r = draw(ds, kv5, &st); /* families A, B, C, i1: 2, 2, 1, 1 or so; every family present */
        CHECK(st == SB_OK);
        if (r) {
            const size_t *m = sb_result_members(r, 0);
            CHECK(count_attr(ds, m, 6, "family", "A") >= 1 && count_attr(ds, m, 6, "family", "B") >= 1);
            CHECK(count_attr(ds, m, 6, "family", "C") >= 1 && count_attr(ds, m, 6, "family", "i1") == 1);
        }
        sb_result_free(r);
    }

    /* grid of 10 degrees: cells {a1 a2 a3}, {a4 a5}, {b1}, {b2 b3}, {c1 .. c4}; i1 has no coordinates */
    {
        const char *kv[] = {"strategy=grid", "samples=20", NULL};
        const char *kv2[] = {"strategy=grid", "k=6", NULL};
        r = draw(ds, kv, &st);
        CHECK(st == SB_OK);
        for (s = 0; r && s < 20; s++) {
            const size_t *m = sb_result_members(r, s);
            CHECK(sb_result_size(r, s) == 5);
            CHECK(count_attr(ds, m, 5, "genus", "A1") == 1 && count_attr(ds, m, 5, "genus", "A2") == 1);
            CHECK(count_attr(ds, m, 5, "family", "B") == 2 && count_attr(ds, m, 5, "family", "C") == 1);
            CHECK(m[0] == index_of(ds, "b1") || m[1] == index_of(ds, "b1") || m[2] == index_of(ds, "b1") ||
                  m[3] == index_of(ds, "b1") || m[4] == index_of(ds, "b1"));
        }
        sb_result_free(r);
        r = draw(ds, kv2, &st);
        CHECK(st == SB_ERR_INFEASIBLE);
        {
            sb_params *p = sb_params_new();
            CHECK(sb_params_set(p, "cell", "0.4", NULL) == SB_ERR_PARSE);
            sb_params_free(p);
        }
    }

    /* weighted: by genus, each of 6 genera has 1/6; by family, the isolate 1/4; GSC on the tree */
    {
        double f = frequency(ds, "genus", "b3", 3000);
        CHECK(f > 0.14 && f < 0.19);
        f = frequency(ds, "family", "i1", 3000);
        CHECK(f > 0.22 && f < 0.28);
        /*
         * GSC by hand: A1 tips 0.3 + 0.5/3 + 0.2/5 -> 0.5067 each; A2 tips 0.2 + 0.3 + 0.04 = 0.54;
         * b1, b2 0.1 + 0.4 + 0.1 * (0.5/1.9) = 0.5263; b3 0.9 + 0.1 * 0.9/1.9 = 0.9474;
         * c1 0.4 + 0.6/4; i1 1.0. Sum 7.5 or so: i1 about 0.133.
         */
        f = frequency(ds, "gsc", "i1", 3000);
        CHECK(f > 0.11 && f < 0.16);
    }
    {
        const char *kv[] = {"strategy=weighted", "k=13", NULL};
        const char *kv2[] = {"strategy=weighted", "k=5", "max_per_family=1", NULL};
        r = draw(ds, kv, &st);
        CHECK(st == SB_OK && sb_result_size(r, 0) == 13);
        sb_result_free(r);
        r = draw(ds, kv2, &st);
        CHECK(st == SB_ERR_INFEASIBLE);
    }

    /* max_uses: no language in more than that many samples */
    {
        const char *kv[] = {"k=4", "samples=3", "max_uses=1", NULL};
        const char *kv2[] = {"k=4", "samples=4", "max_uses=1", NULL};
        const char *kv3[] = {"k=3", "samples=6", "max_uses=2", NULL};
        size_t uses[16] = {0}, i;
        r = draw(ds, kv, &st);
        CHECK(st == SB_OK);
        for (s = 0; r && s < 3; s++)
            for (i = 0; i < 4; i++) uses[sb_result_members(r, s)[i]]++;
        for (i = 0; i < 13; i++) CHECK(uses[i] <= 1);
        sb_result_free(r);
        r = draw(ds, kv2, &st);
        CHECK(st == SB_ERR_INFEASIBLE);
        memset(uses, 0, sizeof uses);
        r = draw(ds, kv3, &st);
        CHECK(st == SB_OK);
        for (s = 0; r && s < 6; s++)
            for (i = 0; i < 3; i++) uses[sb_result_members(r, s)[i]]++;
        for (i = 0; i < 13; i++) CHECK(uses[i] <= 2);
        sb_result_free(r);
    }
    /* perkins: one per family and per 10-degree cell; three families have coordinates */
    {
        const char *kv[] = {"strategy=perkins", "samples=20", NULL};
        const char *kv2[] = {"strategy=perkins", "k=4", NULL};
        r = draw(ds, kv, &st);
        CHECK(st == SB_OK);
        for (s = 0; r && s < 20; s++) {
            const size_t *m = sb_result_members(r, s);
            CHECK(sb_result_size(r, s) == 3);
            CHECK(count_attr(ds, m, 3, "family", "A") == 1 && count_attr(ds, m, 3, "family", "B") == 1);
            CHECK(count_attr(ds, m, 3, "family", "C") == 1);
        }
        sb_result_free(r);
        r = draw(ds, kv2, &st);
        CHECK(st == SB_ERR_INFEASIBLE);
    }
    /* gm needs Dryer's areas, which the fixture lacks */
    {
        const char *kv[] = {"strategy=gm", "k=3", NULL};
        r = draw(ds, kv, &st);
        CHECK(st == SB_ERR_MISSING && !r);
    }
    /* dv: four stocks (A, B, C and the isolate i1); k = 4 takes one of each, k = 2 two of them */
    {
        const char *kv[] = {"strategy=dv", "k=4", "samples=20", NULL};
        const char *kv2[] = {"strategy=dv", "k=13", NULL};
        const char *kv3[] = {"strategy=dv", "k=7", "samples=20", NULL};
        r = draw(ds, kv, &st);
        CHECK(st == SB_OK);
        for (s = 0; r && s < 20; s++) {
            const size_t *m = sb_result_members(r, s);
            CHECK(count_attr(ds, m, 4, "family", "A") == 1 && count_attr(ds, m, 4, "family", "B") == 1);
            CHECK(count_attr(ds, m, 4, "family", "C") == 1 && count_attr(ds, m, 4, "family", "i1") == 1);
        }
        sb_result_free(r);
        r = draw(ds, kv2, &st);
        CHECK(st == SB_OK && sb_result_size(r, 0) == 13);
        sb_result_free(r);
        /* 7 over four stocks: the isolate 1, and inside A both genera, inside B both */
        r = draw(ds, kv3, &st);
        CHECK(st == SB_OK);
        for (s = 0; r && s < 20; s++) {
            const size_t *m = sb_result_members(r, s);
            CHECK(count_attr(ds, m, 7, "family", "i1") == 1);
            if (count_attr(ds, m, 7, "family", "A") >= 2)
                CHECK(count_attr(ds, m, 7, "genus", "A1") >= 1 && count_attr(ds, m, 7, "genus", "A2") >= 1);
            if (count_attr(ds, m, 7, "family", "B") >= 2)
                CHECK(count_attr(ds, m, 7, "genus", "B1") >= 1 && count_attr(ds, m, 7, "genus", "B2") >= 1);
        }
        sb_result_free(r);
    }
    /* dv: flat family (DV 1.5) vs isolate (DV 1.0) and Eskimo-Aleut topology (Rijkhoff & Bakker 1998: Fig. 1) */
    {
        const char *tsv =
            "id\tfamily\tgenus\tmacroarea\n"
            "al1\tEA\tEA1\tNorth America\n"
            "in1\tEA\tEA2\tNorth America\n"
            "ak1\tEA\tEA3\tNorth America\n"
            "si1\tEA\tEA3\tEurasia\n"
            "ch1\tEA\tEA3\tEurasia\n"
            "fl1\tFL\tFL1\tAfrica\n"
            "fl2\tFL\tFL1\tAfrica\n"
            "fl3\tFL\tFL1\tAfrica\n"
            "iso1\tISO\tISO\tEurasia\n";
        /* Eskimo-Aleut has 4 intermediate levels: (ALEUT, (INUIT, (ALASKAN, (SIRENIK, CHAPLINO-NAUKAN))));
         * FL is flat (0 intermediate levels, 3 languages -> DV 1.5); ISO is an isolate (DV 1.0). */
        const char *nwk =
            "(((al1:1):1,((in1:1):1,((ak1:1):1,((si1:1):1,(ch1:1):1):1):1):1):1,(fl1:1,fl2:1,fl3:1):1,iso1:1);";
        sb_dataset *ea = sb_dataset_new();
        sb_error err = {0};
        CHECK(ea && sb_dataset_load_languages(ea, tsv, strlen(tsv), &err) == SB_OK);
        CHECK(sb_dataset_add_tree(ea, "t", nwk, strlen(nwk), &err) == SB_OK);
        /* Flat (DV 1.5) vs isolate (DV 1.0) alone: P(FL) = 1.5 / 2.5 = 0.6 */
        {
            const char *kv[] = {"strategy=dv", "tree=t", "ids=fl1,fl2,fl3,iso1", "k=1", "samples=400", "seed=7", NULL};
            size_t fl_hits = 0;
            r = draw(ea, kv, &st);
            CHECK(st == SB_OK);
            for (s = 0; r && s < 400; s++) {
                const size_t *m = sb_result_members(r, s);
                if (count_attr(ea, m, 1, "family", "FL") == 1) fl_hits++;
            }
            CHECK(fl_hits > 200 && fl_hits < 280);
            sb_result_free(r);
        }
        /* k = 5 over EA (DV = 2.8125 with N_max = 4), FL (1.5), ISO (1.0): EA gets 3, FL 1, ISO 1 */
        {
            const char *kv[] = {"strategy=dv", "tree=t", "k=5", "samples=20", "seed=3", NULL};
            r = draw(ea, kv, &st);
            CHECK(st == SB_OK);
            for (s = 0; r && s < 20; s++) {
                const size_t *m = sb_result_members(r, s);
                CHECK(count_attr(ea, m, 5, "family", "EA") == 3);
                CHECK(count_attr(ea, m, 5, "family", "FL") == 1);
                CHECK(count_attr(ea, m, 5, "family", "ISO") == 1);
            }
            sb_result_free(r);
        }
        sb_dataset_free(ea);
    }
    /*
     * Dryer's test of `wals` over macroareas, on all 13 languages: Eurasia A1 yes and no, A2 yes
     * (2 : 1, conforms); Africa B1 yes, B2 no (tied); South America C1 yes and no (tied); Papunesia
     * yes (conforms). Two of two untied areas: p = 1/4.
     */
    {
        const char *kv[] = {"test=wals", "areas=macroarea", NULL};
        const char *kv2[] = {"test=nothing", NULL};
        size_t all[13], i;
        sb_params *p = params(kv);
        sb_report *rep = NULL;
        for (i = 0; i < 13; i++) all[i] = i;
        CHECK(sb_evaluate(ds, p, all, 13, &rep, NULL) == SB_OK);
        for (i = 0; rep && i < sb_report_count(rep); i++) {
            const char *key = sb_report_key(rep, i);
            double v = sb_report_value(rep, i);
            if (!strcmp(key, "dryer_areas")) CHECK(v == 4.0);
            if (!strcmp(key, "dryer_conforming")) CHECK(v == 2.0);
            if (!strcmp(key, "dryer_against")) CHECK(v == 0.0);
            if (!strcmp(key, "dryer_p")) CHECK(v == 0.25);
            if (!strcmp(key, "dryer_proportion")) CHECK(fabs(v - (2.0 / 3.0 + 0.5 + 0.5 + 1.0) / 4.0) < 1e-12);
            if (!strcmp(key, "dryer_yes:Eurasia")) CHECK(v == 2.0);
            if (!strcmp(key, "dryer_no:Eurasia")) CHECK(v == 1.0);
        }
        sb_report_free(rep);
        sb_params_free(p);
        p = params(kv2);
        rep = NULL;
        CHECK(sb_evaluate(ds, p, all, 13, &rep, NULL) == SB_ERR_MISSING);
        sb_params_free(p);
    }
    sb_dataset_free(ds);
    DONE();
}
