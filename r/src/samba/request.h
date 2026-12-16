/*
 * A request resolved against a dataset: the eligible languages, their
 * groups, the tree, the distance sources with their scaling, and the recipe.
 * Strategies and measures work on positions 0..m-1 of `eligible`.
 */
#ifndef SB_REQUEST_H
#define SB_REQUEST_H

#include "dataset.h"
#include "params.h"
#include "rng.h"

typedef enum sbi_strategy {
    SBI_RANDOM,
    SBI_GENUS_ONE,
    SBI_FAMILY_ONE,
    SBI_GREEDY_PD,
    SBI_MAXMIN,
    SBI_SAMBA,
    SBI_SAMBA_PROGRESSIVE,
    SBI_WEIGHTED,
    SBI_GRID,
    SBI_QUOTA,
    SBI_GM,
    SBI_DV,
    SBI_PERKINS
} sbi_strategy;

typedef enum sbi_source_kind { SBI_SRC_TREE, SBI_SRC_GEO, SBI_SRC_MATRIX } sbi_source_kind;
typedef enum sbi_allocation { SBI_ALLOC_LANGUAGES, SBI_ALLOC_GENERA, SBI_ALLOC_EQUAL } sbi_allocation;
typedef enum sbi_weighting { SBI_WEIGH_GENUS, SBI_WEIGH_FAMILY, SBI_WEIGH_GSC } sbi_weighting;
typedef enum sbi_scaling { SBI_SCALE_MAX, SBI_SCALE_QUANTILE, SBI_SCALE_ZSCORE } sbi_scaling;

typedef struct sbi_source {
    sbi_source_kind kind;
    const sbi_tree *tree;
    const sbi_matrix *matrix;
    double weight;
    /* max and zscore: (d - shift) / scale; quantile: the sorted sample */
    double shift, scale;
    double *sorted;
    size_t nsorted;
} sbi_source;

typedef struct sbi_request {
    const sb_dataset *ds;
    sbi_strategy strategy;
    size_t k, samples, candidates, baseline, max_per_genus, max_per_family, max_uses, quota_min;
    sbi_allocation allocation;
    sbi_weighting weighting;
    double cell;
    double pool;
    uint64_t seed;
    /* the universe after the filters, and the eligible languages for the strategy (a subset) */
    size_t *universe;
    size_t nuniverse;
    size_t *eligible;
    size_t m;
    /* per dataset language: genus and family group numbers (SIZE_MAX if no value or no column) */
    size_t *genus_of, *family_of;
    size_t ngenera, nfamilies;
    /* per dataset language: stratum (the first item of the `stratum` column), SIZE_MAX if none */
    size_t *stratum_of;
    size_t nstrata;
    char **stratum_names;
    size_t macro_col;
    const sbi_tree *tree;
    sbi_source *sources;
    size_t nsources;
    sbi_scaling scaling;
    /* between families: NaN for the common root, else the share f (docs/method/strategies.md) */
    double between;
    char *recipe;
} sbi_request;

/* `sampling`: restrict the eligible languages to those the strategy can use. */
/* Groups by the first `;`-separated item of a column's values: *of per language (SIZE_MAX for none),
 * the group names in order of first appearance. A missing column gives no groups. */
sb_status sbi_first_item_groups(const sb_dataset *ds, const char *column, size_t **of, char ***names, size_t *n,
                                sb_error *err);

sb_status sbi_request_init(sbi_request *r, const sb_dataset *ds, const sb_params *p, bool sampling, sb_error *err);
void sbi_request_free(sbi_request *r);
/* Whether a language has data for every distance source. */
bool sbi_request_has_distance(const sbi_request *r, size_t lang);
/* The combined, scaled distance between two languages (dataset indexes). */
double sbi_request_distance(const sbi_request *r, size_t a, size_t b);
/* Patristic distance on a tree, with the request's treatment of families (`between`). */
double sbi_request_patristic(const sbi_request *r, const sbi_tree *t, size_t a, size_t b);
/* The length a node's branch counts for phylogenetic diversity under `between`. */
double sbi_request_branch(const sbi_request *r, const sbi_tree *t, size_t node);
/* Raw distance of one source. */
double sbi_source_raw(const sbi_request *r, const sbi_source *s, size_t a, size_t b);

#endif
