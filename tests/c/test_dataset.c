#include <math.h>
#include <stdlib.h>

#include "check.h"
#include "fixture.h"

static sb_status load(const char *text) {
    sb_dataset *ds = sb_dataset_new();
    sb_status st = sb_dataset_load_languages(ds, text, strlen(text), NULL);
    sb_dataset_free(ds);
    return st;
}

int main(void) {
    sb_dataset *ds = fixture();
    sb_error err;
    CHECK(ds != NULL);
    CHECK(sb_dataset_size(ds) == 13);
    CHECK(sb_dataset_index(ds, "b2") == 6);
    CHECK(sb_dataset_index(ds, "zz") == -1);
    CHECK(strcmp(sb_dataset_id(ds, 0), "a1") == 0);
    CHECK(strcmp(sb_dataset_attribute(ds, 3, "macroarea"), "Eurasia;Africa") == 0);
    CHECK(strcmp(sb_dataset_attribute(ds, 4, "wals"), "") == 0);
    CHECK(sb_dataset_attribute(ds, 0, "latitude") == NULL); /* coordinates are not attributes */
    CHECK(sb_dataset_attribute(ds, 0, "nope") == NULL);
    CHECK(sb_dataset_tree_count(ds) == 1 && strcmp(sb_dataset_tree_name(ds, 0), "glottolog-asjp") == 0);
    CHECK(sb_dataset_load_languages(ds, FIXTURE_LANGUAGES, strlen(FIXTURE_LANGUAGES), &err) == SB_ERR_ARGUMENT);
    CHECK(sb_dataset_add_tree(ds, "glottolog-asjp", "(a1,a2);", 8, &err) == SB_ERR_DUPLICATE);
    CHECK(sb_dataset_add_tree(ds, "bad,name", "(a1,a2);", 8, &err) == SB_ERR_ARGUMENT);
    {
        const char m[] = "a1\ta2\t5\na1\tb1\t10\r\nb1\tb2\t2\n\n";
        CHECK_OK(sb_dataset_add_matrix(ds, "walk", m, strlen(m), &err));
        CHECK(sb_dataset_add_matrix(ds, "walk2", "a1\ta2\t5\na2\ta1\t6\n", 16, &err) == SB_ERR_DUPLICATE);
        CHECK(sb_dataset_add_matrix(ds, "walk3", "a1\tzz\t5\n", 8, &err) == SB_ERR_UNKNOWN);
        CHECK(sb_dataset_add_matrix(ds, "walk4", "a1\ta2\t-5\n", 9, &err) == SB_ERR_PARSE);
    }
    sb_dataset_free(ds);
    CHECK(load("") == SB_ERR_PARSE);
    CHECK(load("id\tname\nx\tX\nx\tY\n") == SB_ERR_DUPLICATE);
    CHECK(load("id\tname\nx\n") == SB_ERR_PARSE);
    CHECK(load("id\tlatitude\nx\t1\n") == SB_ERR_PARSE);
    CHECK(load("id\tlatitude\tlongitude\nx\t1\t\n") == SB_ERR_PARSE);
    CHECK(load("id\tlatitude\tlongitude\nx\t91\t0\n") == SB_ERR_PARSE);
    CHECK(load("id\tlatitude\tlongitude\nx\tabc\t0\n") == SB_ERR_PARSE);
    CHECK(load("id\tname\tname\nx\tX\tY\n") == SB_ERR_DUPLICATE);
    CHECK(load("id\tname\r\nx\tX\r\ny\tY") == SB_OK);
    sb_dataset_free(NULL);
    DONE();
}
