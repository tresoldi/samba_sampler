#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "dataset.h"

void sbi_matrix_free(sbi_matrix *m) {
    if (!m) return;
    free(m->name);
    free(m->a);
    free(m->b);
    free(m->value);
    free(m->present);
    memset(m, 0, sizeof *m);
}

typedef struct entry {
    size_t a, b;
    double v;
} entry;

static int by_pair(const void *x, const void *y) {
    const entry *p = x, *q = y;
    if (p->a != q->a) return p->a < q->a ? -1 : 1;
    if (p->b != q->b) return p->b < q->b ? -1 : 1;
    return 0;
}

static long lookup(const sb_dataset *ds, const char *s, size_t n) {
    size_t i = sbi_index_get(&ds->index, s, n);
    return i == SIZE_MAX ? -1 : (long)i;
}

sb_status sbi_matrix_parse(sbi_matrix *m, const sb_dataset *ds, const char *text, size_t len, sb_error *err) {
    entry *rows = NULL;
    size_t count = 0, cap = 0, pos = 0, line = 0, i;
    sb_status st = SB_OK;
    m->present = sbi_calloc(ds->n, sizeof *m->present);
    if (!m->present) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    while (pos < len) {
        size_t start = pos, end, t1, t2;
        long a, b;
        double v;
        while (pos < len && text[pos] != '\n') pos++;
        end = pos;
        pos++;
        line++;
        if (end > start && text[end - 1] == '\r') end--;
        if (end == start) continue;
        for (t1 = start; t1 < end && text[t1] != '\t'; t1++) {}
        for (t2 = t1 + 1; t2 < end && text[t2] != '\t'; t2++) {}
        if (t1 >= end || t2 >= end) {
            st = sbi_fail(err, SB_ERR_PARSE, "matrix line %zu: expected id1, id2 and value", line);
            goto done;
        }
        a = lookup(ds, text + start, t1 - start);
        b = lookup(ds, text + t1 + 1, t2 - t1 - 1);
        if (a < 0 || b < 0) {
            st = sbi_fail(err, SB_ERR_UNKNOWN, "matrix line %zu: unknown language", line);
            goto done;
        }
        if (!sbi_parse_double(text + t2 + 1, end - t2 - 1, &v) || !isfinite(v) || v < 0) {
            st = sbi_fail(err, SB_ERR_PARSE, "matrix line %zu: bad distance", line);
            goto done;
        }
        m->present[a] = m->present[b] = true;
        if (a == b) continue;
        if (!sbi_reserve((void **)&rows, &cap, count + 1, sizeof *rows)) {
            st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
            goto done;
        }
        rows[count].a = (size_t)(a < b ? a : b);
        rows[count].b = (size_t)(a < b ? b : a);
        rows[count].v = v;
        count++;
    }
    qsort(rows, count, sizeof *rows, by_pair);
    for (i = 1; i < count; i++) {
        if (rows[i].a == rows[i - 1].a && rows[i].b == rows[i - 1].b) {
            st = sbi_fail(err, SB_ERR_DUPLICATE, "the pair %s, %s is given twice", ds->ids[rows[i].a],
                          ds->ids[rows[i].b]);
            goto done;
        }
    }
    m->pairs = count;
    m->a = sbi_alloc(count, sizeof *m->a);
    m->b = sbi_alloc(count, sizeof *m->b);
    m->value = sbi_alloc(count, sizeof *m->value);
    if (!m->a || !m->b || !m->value) {
        st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
        goto done;
    }
    m->max = 0.0;
    for (i = 0; i < count; i++) {
        m->a[i] = rows[i].a;
        m->b[i] = rows[i].b;
        m->value[i] = rows[i].v;
        if (rows[i].v > m->max) m->max = rows[i].v;
    }
done:
    free(rows);
    if (st != SB_OK) sbi_matrix_free(m);
    return st;
}

double sbi_matrix_distance(const sbi_matrix *m, size_t a, size_t b) {
    size_t lo = 0, hi = m->pairs;
    if (a == b) return 0.0;
    if (a > b) {
        size_t t = a;
        a = b;
        b = t;
    }
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (m->a[mid] < a || (m->a[mid] == a && m->b[mid] < b))
            lo = mid + 1;
        else
            hi = mid;
    }
    if (lo < m->pairs && m->a[lo] == a && m->b[lo] == b) return m->value[lo];
    return m->max;
}
