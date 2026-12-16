/*
 * SAMBA: language samples, drawn and evaluated.
 *
 * This header is the whole public API. Python, R and the WebAssembly build
 * use it and nothing else. Conventions (docs/development/style.md):
 *
 *   - public names are sb_ and SB_; internal ones sbi_ and SBI_;
 *   - constructors are _new, destructors _free, and every destructor accepts NULL;
 *   - text is UTF-8; buffers are passed as pointer and length;
 *   - a function that can fail returns sb_status and, when given an
 *     sb_error, writes a message into it.
 *
 * Results are bit-identical on every platform: the library has its own
 * random number generator and its own trigonometry, and fixes every
 * iteration order (docs/method/determinism.md).
 */
#ifndef SB_SAMBA_H
#define SB_SAMBA_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32) && defined(SB_SHARED)
#define SB_API __declspec(dllexport)
#elif defined(__GNUC__)
#define SB_API __attribute__((visibility("default")))
#else
#define SB_API
#endif

#define SB_VERSION_MAJOR 1
#define SB_VERSION_MINOR 0
#define SB_VERSION_PATCH 0
#define SB_VERSION_STRING "1.0.0.dev0"

typedef enum sb_status {
    SB_OK = 0,
    SB_ERR_NOMEM,      /* out of memory */
    SB_ERR_ARGUMENT,   /* a NULL pointer or an invalid value */
    SB_ERR_PARSE,      /* malformed TSV, Newick or parameter */
    SB_ERR_UNKNOWN,    /* an identifier, tree, matrix, column or parameter that does not exist */
    SB_ERR_DUPLICATE,  /* a name or identifier given twice */
    SB_ERR_INFEASIBLE, /* no sample satisfies the request */
    SB_ERR_MISSING     /* data the request needs is missing (coordinates, a tree) */
} sb_status;

/* A message describing the last failure. Value type; may live on the stack. */
typedef struct sb_error {
    sb_status status;
    char message[256];
} sb_error;

SB_API const char *sb_version(void);
SB_API const char *sb_status_string(sb_status status);

/* ------------------------------------------------------------------------
 * Datasets: the languages that can be sampled, with their attributes,
 * coordinates, trees and distance matrices.
 * ------------------------------------------------------------------------ */

typedef struct sb_dataset sb_dataset;

SB_API sb_dataset *sb_dataset_new(void);
SB_API void sb_dataset_free(sb_dataset *ds);

/*
 * Loads the languages from a TSV table with a header row. The first column
 * is the identifier. The columns `latitude` and `longitude`, when present,
 * are decimal degrees (empty when unknown). Every other column is kept as a
 * text attribute; a value may hold several items separated by ";". Only
 * once per dataset, before trees and matrices.
 */
SB_API sb_status sb_dataset_load_languages(sb_dataset *ds, const char *tsv, size_t len, sb_error *err);

/*
 * Adds a rooted tree in Newick format, with branch lengths, under `name`.
 * Tips are language identifiers; tips not in the dataset are an error,
 * and languages missing from the tree cannot be sampled when the tree is used.
 */
SB_API sb_status sb_dataset_add_tree(sb_dataset *ds, const char *name, const char *newick, size_t len,
                                     sb_error *err);

/*
 * Adds a distance matrix under `name`, as TSV rows `id1 id2 value` (no
 * header; symmetric, so each pair once). Languages in no row cannot be
 * sampled when the matrix is used; a missing pair between languages that
 * are present counts as the largest distance of the matrix.
 */
SB_API sb_status sb_dataset_add_matrix(sb_dataset *ds, const char *name, const char *tsv, size_t len,
                                       sb_error *err);

/* Free-form metadata, such as the bundle version; recorded in every recipe. */
SB_API sb_status sb_dataset_set_label(sb_dataset *ds, const char *label, sb_error *err);

SB_API size_t sb_dataset_size(const sb_dataset *ds);
SB_API const char *sb_dataset_id(const sb_dataset *ds, size_t index);
/* The index of an identifier, or -1. */
SB_API long sb_dataset_index(const sb_dataset *ds, const char *id);
/* An attribute of a language, or NULL when the column does not exist. */
SB_API const char *sb_dataset_attribute(const sb_dataset *ds, size_t index, const char *column);
SB_API size_t sb_dataset_tree_count(const sb_dataset *ds);
SB_API const char *sb_dataset_tree_name(const sb_dataset *ds, size_t i);

/* ------------------------------------------------------------------------
 * Parameters: a request, as key=value pairs (docs/guide/parameters.md).
 * ------------------------------------------------------------------------ */

typedef struct sb_params sb_params;

SB_API sb_params *sb_params_new(void);
SB_API void sb_params_free(sb_params *p);
/* Sets a parameter; unknown keys and malformed values are refused. */
SB_API sb_status sb_params_set(sb_params *p, const char *key, const char *value, sb_error *err);
/* The value of a parameter as set, or NULL. */
SB_API const char *sb_params_get(const sb_params *p, const char *key);

/* ------------------------------------------------------------------------
 * Sampling.
 * ------------------------------------------------------------------------ */

typedef struct sb_result sb_result;

SB_API sb_status sb_sample(const sb_dataset *ds, const sb_params *p, sb_result **out, sb_error *err);
SB_API void sb_result_free(sb_result *r);
/* The number of samples drawn (the parameter `samples`). */
SB_API size_t sb_result_count(const sb_result *r);
/* Sample `s`: its size and its members, as dataset indexes in the order chosen. */
SB_API size_t sb_result_size(const sb_result *r, size_t s);
SB_API const size_t *sb_result_members(const sb_result *r, size_t s);
/*
 * The recipe: library version, dataset label and every parameter in effect,
 * defaults included. The same recipe on the same dataset gives the same samples.
 */
SB_API const char *sb_result_recipe(const sb_result *r);

/* ------------------------------------------------------------------------
 * Evaluation of a sample.
 * ------------------------------------------------------------------------ */

typedef struct sb_report sb_report;

SB_API sb_status sb_evaluate(const sb_dataset *ds, const sb_params *p, const size_t *members, size_t n,
                             sb_report **out, sb_error *err);
SB_API void sb_report_free(sb_report *r);
SB_API size_t sb_report_count(const sb_report *r);
SB_API const char *sb_report_key(const sb_report *r, size_t i);
/* NaN when the measure does not apply (for example, PD without a tree). */
SB_API double sb_report_value(const sb_report *r, size_t i);

/* ------------------------------------------------------------------------
 * Determinism primitives, public so that bindings and tests can check them.
 * ------------------------------------------------------------------------ */

/* Great-circle distance in km between two points in decimal degrees (R = 6371.0088 km). */
SB_API double sb_great_circle_km(double lat1, double lon1, double lat2, double lon2);
/* The first `n` outputs of the generator seeded with `seed`. */
SB_API void sb_random_stream(uint64_t seed, uint64_t *out, size_t n);

#ifdef __cplusplus
}
#endif

#endif /* SB_SAMBA_H */
