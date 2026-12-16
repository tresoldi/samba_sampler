/* Mechanics shared by every module: errors, memory, text and numbers. */
#ifndef SB_CORE_H
#define SB_CORE_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "samba.h"

/* Records a failure in `err` (may be NULL) and returns `status`. printf-style. */
sb_status sbi_fail(sb_error *err, sb_status status, const char *fmt, ...);

/* Allocation that checks for overflow of n * size; NULL on failure. */
void *sbi_alloc(size_t n, size_t size);
void *sbi_calloc(size_t n, size_t size);
/* Grows *buf to hold at least `need` items; false on failure (the buffer is kept). */
bool sbi_reserve(void **buf, size_t *cap, size_t need, size_t size);

char *sbi_strndup(const char *s, size_t n);
char *sbi_strdup(const char *s);

/*
 * Parses a decimal number, independently of the C locale, exactly as a
 * correctly rounded conversion would for up to 19 significant digits and
 * up to 22 decimals; "inf", "-inf" and "nan" are accepted. Returns false on
 * malformed text. Every number the library reads goes through here.
 */
bool sbi_parse_double(const char *s, size_t n, double *out);
/* A non-negative decimal integer that fits in 64 bits. */
bool sbi_parse_u64(const char *s, size_t n, uint64_t *out);

/* FNV-1a, 64 bits: seeds given as text rather than a number. */
uint64_t sbi_fnv1a(const char *s, size_t n);

/* An open-addressing map from strings to indexes; the keys are borrowed. */
typedef struct sbi_index {
    const char **keys;
    size_t *values;
    size_t cap;
    size_t count;
} sbi_index;

bool sbi_index_init(sbi_index *ix, size_t expected);
void sbi_index_free(sbi_index *ix);
/* Inserts; false when out of memory. *existed tells whether the key was present (then nothing changes). */
bool sbi_index_put(sbi_index *ix, const char *key, size_t value, bool *existed);
/* The value, or SIZE_MAX. */
size_t sbi_index_get(const sbi_index *ix, const char *key, size_t n);

#endif
