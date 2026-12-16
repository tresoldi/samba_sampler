/* The dataset: languages, attributes, coordinates, trees and matrices. */
#ifndef SB_DATASET_H
#define SB_DATASET_H

#include <stdbool.h>
#include <stddef.h>

#include "core.h"

/*
 * A rooted tree over some of the dataset's languages. Nodes are numbered in
 * preorder; node 0 is the root.
 */
typedef struct sbi_tree {
    char *name;
    size_t nodes;
    long *parent;      /* -1 for the root */
    double *length;    /* branch length to the parent; 0 for the root */
    double *depth;     /* distance from the root */
    double max_depth;  /* the deepest tip: the root height of an ultrametric tree */
    long *language;    /* dataset index of a tip, or -1 */
    long *tip_of;      /* per dataset language: its node, or -1 when absent */
    size_t *level;     /* number of edges from the root */
    /* constant-time LCA: Euler tour and a sparse table of the shallowest node */
    size_t *euler;     /* 2 * nodes - 1 entries */
    size_t *first;     /* first position of each node in the tour */
    size_t **table;    /* table[k][i]: shallowest node in euler[i .. i + 2^k) */
    size_t levels;
} sbi_tree;

typedef struct sbi_matrix {
    char *name;
    /* the pairs (i < j) sorted, and their values */
    size_t pairs;
    size_t *a;
    size_t *b;
    double *value;
    bool *present; /* per language: in at least one row */
    double max;
} sbi_matrix;

struct sb_dataset {
    char *label;
    size_t n;
    char **ids;
    sbi_index index;
    double *lat; /* NaN when unknown */
    double *lon;
    double *ux, *uy, *uz; /* unit vectors of the coordinates */
    size_t columns;
    char **column_names;
    char ***values; /* values[column][language] */
    size_t ntrees;
    sbi_tree *trees;
    size_t nmatrices;
    sbi_matrix *matrices;
    bool loaded;
};

/* The column number, or SIZE_MAX. */
size_t sbi_dataset_column(const sb_dataset *ds, const char *name);
const sbi_tree *sbi_dataset_tree(const sb_dataset *ds, const char *name);
const sbi_matrix *sbi_dataset_matrix(const sb_dataset *ds, const char *name);

/* Whether `value` (items separated by ";") holds `item`. */
bool sbi_has_item(const char *value, const char *item, size_t n);

/* Trees (tree.c). */
sb_status sbi_tree_parse(sbi_tree *t, const sb_dataset *ds, const char *text, size_t len, sb_error *err);
void sbi_tree_free(sbi_tree *t);
size_t sbi_tree_lca(const sbi_tree *t, size_t u, size_t v);
/* Patristic distance between two tips (dataset indexes present in the tree). */
double sbi_tree_distance(const sbi_tree *t, size_t a, size_t b);

/* Matrices (matrix.c). */
sb_status sbi_matrix_parse(sbi_matrix *m, const sb_dataset *ds, const char *text, size_t len, sb_error *err);
void sbi_matrix_free(sbi_matrix *m);
/* The distance, or the matrix's largest when the pair is missing. */
double sbi_matrix_distance(const sbi_matrix *m, size_t a, size_t b);

/* Great-circle distance in km between two languages with coordinates. */
double sbi_geo_distance(const sb_dataset *ds, size_t a, size_t b);

#endif
