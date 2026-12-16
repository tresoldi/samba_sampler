/*
 * A small dataset: twelve languages in three families and an isolate, with
 * genera, macroareas, coordinates (one missing) and a tree with lengths.
 *
 *   family A: genera A1 (a1, a2, a3), A2 (a4, a5)
 *   family B: genera B1 (b1, b2), B2 (b3)
 *   family C: genus C1 (c1, c2, c3, c4)
 *   isolate:  i1 (no coordinates)
 */
#ifndef SB_FIXTURE_H
#define SB_FIXTURE_H

#include <stdlib.h>
#include <string.h>

#include "samba.h"

static const char FIXTURE_LANGUAGES[] =
    "id\tname\tlatitude\tlongitude\tfamily\tgenus\tmacroarea\twals\n"
    "a1\tA one\t50.0\t10.0\tA\tA1\tEurasia\t1\n"
    "a2\tA two\t51.0\t11.0\tA\tA1\tEurasia\t1\n"
    "a3\tA three\t52.0\t12.0\tA\tA1\tEurasia\t0\n"
    "a4\tA four\t40.0\t20.0\tA\tA2\tEurasia;Africa\t1\n"
    "a5\tA five\t41.0\t21.0\tA\tA2\tEurasia\t\n"
    "b1\tB one\t-10.0\t30.0\tB\tB1\tAfrica\t1\n"
    "b2\tB two\t-11.0\t31.0\tB\tB1\tAfrica\t1\n"
    "b3\tB three\t-20.0\t35.0\tB\tB2\tAfrica\t0\n"
    "c1\tC one\t10.0\t-70.0\tC\tC1\tSouth America\t1\n"
    "c2\tC two\t11.0\t-71.0\tC\tC1\tSouth America\t1\n"
    "c3\tC three\t12.0\t-72.0\tC\tC1\tSouth America\t1\n"
    "c4\tC four\t13.0\t-73.0\tC\tC1\tSouth America\t0\n"
    "i1\tIsolate\t\t\ti1\ti1\tPapunesia\t1\n";

/* Heights: A1 0.3, A2 0.2, A 0.8; B1 0.1, B 0.9; C1 0.4 (a ladder); root 1.0. */
static const char FIXTURE_TREE[] =
    "(((a1:0.3,a2:0.3,a3:0.3)A1:0.5,(a4:0.2,a5:0.2)A2:0.6)A:0.2,"
    "((b1:0.1,b2:0.1)B1:0.8,b3:0.9)B:0.1,"
    "(c1:0.4,(c2:0.2,(c3:0.1,c4:0.1):0.1):0.2)C:0.6,"
    "i1:1.0)root;";

static sb_dataset *fixture(void) {
    sb_dataset *ds = sb_dataset_new();
    if (sb_dataset_load_languages(ds, FIXTURE_LANGUAGES, strlen(FIXTURE_LANGUAGES), NULL) != SB_OK ||
        sb_dataset_add_tree(ds, "glottolog-asjp", FIXTURE_TREE, strlen(FIXTURE_TREE), NULL) != SB_OK ||
        sb_dataset_set_label(ds, "fixture", NULL) != SB_OK) {
        sb_dataset_free(ds);
        return NULL;
    }
    return ds;
}

/* Parameters from "key=value" strings, NULL-terminated. */
static sb_params *params(const char *const *kv) {
    sb_params *p = sb_params_new();
    for (; *kv; kv++) {
        char key[64];
        const char *eq = strchr(*kv, '=');
        size_t n = (size_t)(eq - *kv);
        memcpy(key, *kv, n);
        key[n] = '\0';
        if (sb_params_set(p, key, eq + 1, NULL) != SB_OK) {
            sb_params_free(p);
            return NULL;
        }
    }
    return p;
}

#endif
