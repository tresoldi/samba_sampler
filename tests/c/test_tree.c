#include <math.h>
#include <stdlib.h>

#include "check.h"
#include "dataset.h"
#include "fixture.h"

static sb_status tree(sb_dataset *ds, const char *name, const char *nwk) {
    return sb_dataset_add_tree(ds, name, nwk, strlen(nwk), NULL);
}

int main(void) {
    sb_dataset *ds = fixture();
    const sbi_tree *t;
    long a1, a2, a4, b3, c1, c4, i1;
    CHECK(ds != NULL);
    t = sbi_dataset_tree(ds, "glottolog-asjp");
    a1 = sb_dataset_index(ds, "a1");
    a2 = sb_dataset_index(ds, "a2");
    a4 = sb_dataset_index(ds, "a4");
    b3 = sb_dataset_index(ds, "b3");
    c1 = sb_dataset_index(ds, "c1");
    c4 = sb_dataset_index(ds, "c4");
    i1 = sb_dataset_index(ds, "i1");
    CHECK_NEAR(sbi_tree_distance(t, (size_t)a1, (size_t)a2), 0.6, 1e-12);
    CHECK_NEAR(sbi_tree_distance(t, (size_t)a1, (size_t)a4), 1.6, 1e-12);
    CHECK_NEAR(sbi_tree_distance(t, (size_t)a1, (size_t)b3), 2.0, 1e-12);
    CHECK_NEAR(sbi_tree_distance(t, (size_t)c1, (size_t)c4), 0.8, 1e-12);
    CHECK_NEAR(sbi_tree_distance(t, (size_t)c1, (size_t)i1), 2.0, 1e-12);
    CHECK(sbi_tree_distance(t, (size_t)a1, (size_t)a1) == 0.0);
    /* every pair, against a walk up the tree */
    {
        size_t x, y;
        for (x = 0; x < ds->n; x++)
            for (y = 0; y < ds->n; y++) {
                size_t u = (size_t)t->tip_of[x], v = (size_t)t->tip_of[y], w, uu = u, vv = v;
                while (t->level[uu] > t->level[vv]) uu = (size_t)t->parent[uu];
                while (t->level[vv] > t->level[uu]) vv = (size_t)t->parent[vv];
                while (uu != vv) {
                    uu = (size_t)t->parent[uu];
                    vv = (size_t)t->parent[vv];
                }
                w = sbi_tree_lca(t, u, v);
                CHECK(w == uu);
            }
    }
    /* topology only: branches count 1; quoted labels, comments, a root length */
    CHECK(tree(ds, "topo", "((a1,'a2'),[comment](b1,b2)x);") == SB_OK);
    t = sbi_dataset_tree(ds, "topo");
    CHECK(t && sbi_tree_distance(t, (size_t)a1, (size_t)a2) == 2.0);
    CHECK(t && t->tip_of[c1] == -1);
    CHECK(tree(ds, "rootlen", "((a1:1,a2:1):0.5,b1:2):0.0;") == SB_OK);
    CHECK(tree(ds, "e1", "((a1:1,a2):1,b1:2);") == SB_ERR_PARSE);
    CHECK(tree(ds, "e2", "((a1,a2),b1;") == SB_ERR_PARSE);
    CHECK(tree(ds, "e3", "((a1,zz),b1);") == SB_ERR_UNKNOWN);
    CHECK(tree(ds, "e4", "((a1,a1),b1);") == SB_ERR_DUPLICATE);
    CHECK(tree(ds, "e5", "((a1,a2),b1)") == SB_ERR_PARSE);
    CHECK(tree(ds, "e6", "((a1,a2),());") == SB_ERR_PARSE);
    CHECK(tree(ds, "e7", "((a1:-1,a2:1),b1:1);") == SB_ERR_PARSE);
    CHECK(tree(ds, "e8", "(a1,a2)(b1,b2);") == SB_ERR_PARSE);
    sb_dataset_free(ds);
    DONE();
}
