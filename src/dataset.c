#include "dataset.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "dmath.h"

#define EARTH_RADIUS_KM 6371.0088
#define DEG 0.017453292519943295 /* pi / 180 */

sb_dataset *sb_dataset_new(void) {
    sb_dataset *ds = sbi_calloc(1, sizeof *ds);
    return ds;
}

/* Frees everything but the label, leaving an empty dataset. */
static void clear(sb_dataset *ds) {
    size_t i, c;
    char *label = ds->label;
    for (i = 0; i < ds->n; i++) free(ds->ids[i]);
    free(ds->ids);
    sbi_index_free(&ds->index);
    free(ds->lat);
    free(ds->lon);
    free(ds->ux);
    free(ds->uy);
    free(ds->uz);
    for (c = 0; c < ds->columns; c++) {
        if (ds->values && ds->values[c]) {
            for (i = 0; i < ds->n; i++) free(ds->values[c][i]);
            free(ds->values[c]);
        }
        free(ds->column_names[c]);
    }
    free(ds->values);
    free(ds->column_names);
    for (i = 0; i < ds->ntrees; i++) sbi_tree_free(&ds->trees[i]);
    free(ds->trees);
    for (i = 0; i < ds->nmatrices; i++) sbi_matrix_free(&ds->matrices[i]);
    free(ds->matrices);
    memset(ds, 0, sizeof *ds);
    ds->label = label;
}

void sb_dataset_free(sb_dataset *ds) {
    if (!ds) return;
    clear(ds);
    free(ds->label);
    free(ds);
}

/* One TSV field: [start, end) of the line, up to the next tab. */
typedef struct field {
    const char *s;
    size_t n;
} field;

static size_t split_line(const char *s, size_t n, field *out, size_t max) {
    size_t count = 0, start = 0, i;
    for (i = 0; i <= n; i++) {
        if (i == n || s[i] == '\t') {
            if (count < max) {
                out[count].s = s + start;
                out[count].n = i - start;
            }
            count++;
            start = i + 1;
        }
    }
    return count;
}

/* The next line of `text` from *pos, without the line break (LF or CRLF). */
static bool next_line(const char *text, size_t len, size_t *pos, const char **line, size_t *n) {
    size_t start = *pos, end;
    if (start >= len) return false;
    end = start;
    while (end < len && text[end] != '\n') end++;
    *line = text + start;
    *n = end - start;
    if (*n && (*line)[*n - 1] == '\r') (*n)--;
    *pos = end < len ? end + 1 : len;
    return true;
}

static bool field_is(field f, const char *name) { return f.n == strlen(name) && memcmp(f.s, name, f.n) == 0; }

#define MAX_COLUMNS 256

sb_status sb_dataset_load_languages(sb_dataset *ds, const char *tsv, size_t len, sb_error *err) {
    field head[MAX_COLUMNS], row[MAX_COLUMNS];
    const char *line;
    size_t n, pos = 0, ncols, lines = 0, cap = 0, c, i;
    long lat_col = -1, lon_col = -1;
    size_t *attr_of = NULL; /* header column -> attribute column, or SIZE_MAX */
    sb_status st = SB_OK;
    if (!ds || !tsv) return sbi_fail(err, SB_ERR_ARGUMENT, "no dataset or no text");
    if (ds->loaded) return sbi_fail(err, SB_ERR_ARGUMENT, "the languages are already loaded");
    if (!next_line(tsv, len, &pos, &line, &n)) return sbi_fail(err, SB_ERR_PARSE, "the language table is empty");
    ncols = split_line(line, n, head, MAX_COLUMNS);
    if (ncols > MAX_COLUMNS) return sbi_fail(err, SB_ERR_PARSE, "more than %d columns", MAX_COLUMNS);
    attr_of = sbi_alloc(ncols, sizeof *attr_of);
    ds->column_names = sbi_calloc(ncols, sizeof *ds->column_names);
    ds->values = sbi_calloc(ncols, sizeof *ds->values);
    if (!attr_of || !ds->column_names || !ds->values) {
        st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
        goto done;
    }
    for (c = 1; c < ncols; c++) {
        size_t k;
        attr_of[c] = SIZE_MAX;
        if (field_is(head[c], "latitude")) {
            lat_col = (long)c;
            continue;
        }
        if (field_is(head[c], "longitude")) {
            lon_col = (long)c;
            continue;
        }
        for (k = 0; k < ds->columns; k++) {
            if (strlen(ds->column_names[k]) == head[c].n && memcmp(ds->column_names[k], head[c].s, head[c].n) == 0) {
                st = sbi_fail(err, SB_ERR_DUPLICATE, "column %.*s given twice", (int)head[c].n, head[c].s);
                goto done;
            }
        }
        ds->column_names[ds->columns] = sbi_strndup(head[c].s, head[c].n);
        if (!ds->column_names[ds->columns]) {
            st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
            goto done;
        }
        attr_of[c] = ds->columns++;
    }
    if ((lat_col < 0) != (lon_col < 0)) {
        st = sbi_fail(err, SB_ERR_PARSE, "latitude and longitude come together");
        goto done;
    }
    while (next_line(tsv, len, &pos, &line, &n)) {
        size_t got;
        lines++;
        if (n == 0) continue;
        got = split_line(line, n, row, MAX_COLUMNS);
        if (got != ncols) {
            st = sbi_fail(err, SB_ERR_PARSE, "line %zu has %zu fields, the header %zu", lines + 1, got, ncols);
            goto done;
        }
        if (row[0].n == 0) {
            st = sbi_fail(err, SB_ERR_PARSE, "line %zu has no identifier", lines + 1);
            goto done;
        }
        if (ds->n + 1 > cap) {
            size_t newcap = cap ? cap * 2 : 1024, k;
            char **ids = realloc(ds->ids, newcap * sizeof *ids);
            double *la, *lo;
            if (!ids) goto nomem;
            ds->ids = ids;
            la = realloc(ds->lat, newcap * sizeof *la);
            if (!la) goto nomem;
            ds->lat = la;
            lo = realloc(ds->lon, newcap * sizeof *lo);
            if (!lo) goto nomem;
            ds->lon = lo;
            for (k = 0; k < ds->columns; k++) {
                char **v = realloc(ds->values[k], newcap * sizeof *v);
                if (!v) goto nomem;
                ds->values[k] = v;
            }
            cap = newcap;
        }
        i = ds->n;
        ds->lat[i] = ds->lon[i] = NAN;
        for (c = 0; c < ds->columns; c++) ds->values[c][i] = NULL;
        ds->ids[i] = sbi_strndup(row[0].s, row[0].n);
        ds->n++;
        if (!ds->ids[i]) goto nomem;
        for (c = 1; c < ncols; c++) {
            if ((long)c == lat_col || (long)c == lon_col) {
                double v;
                if (row[c].n == 0) continue;
                if (!sbi_parse_double(row[c].s, row[c].n, &v) || !isfinite(v)) {
                    st = sbi_fail(err, SB_ERR_PARSE, "line %zu: %.*s is not a coordinate", lines + 1, (int)row[c].n,
                                  row[c].s);
                    goto done;
                }
                if ((long)c == lat_col)
                    ds->lat[i] = v;
                else
                    ds->lon[i] = v;
                continue;
            }
            ds->values[attr_of[c]][i] = sbi_strndup(row[c].s, row[c].n);
            if (!ds->values[attr_of[c]][i]) goto nomem;
        }
        if (isnan(ds->lat[i]) != isnan(ds->lon[i])) {
            st = sbi_fail(err, SB_ERR_PARSE, "line %zu: a latitude without a longitude, or the reverse", lines + 1);
            goto done;
        }
        if (!isnan(ds->lat[i]) && (fabs(ds->lat[i]) > 90.0 || fabs(ds->lon[i]) > 180.0)) {
            st = sbi_fail(err, SB_ERR_PARSE, "line %zu: coordinates out of range", lines + 1);
            goto done;
        }
    }
    if (!sbi_index_init(&ds->index, ds->n)) goto nomem;
    for (i = 0; i < ds->n; i++) {
        bool existed;
        if (!sbi_index_put(&ds->index, ds->ids[i], i, &existed)) goto nomem;
        if (existed) {
            st = sbi_fail(err, SB_ERR_DUPLICATE, "language %s given twice", ds->ids[i]);
            goto done;
        }
    }
    ds->ux = sbi_alloc(ds->n, sizeof *ds->ux);
    ds->uy = sbi_alloc(ds->n, sizeof *ds->uy);
    ds->uz = sbi_alloc(ds->n, sizeof *ds->uz);
    if (!ds->ux || !ds->uy || !ds->uz) goto nomem;
    for (i = 0; i < ds->n; i++) {
        double phi = ds->lat[i] * DEG, lambda = ds->lon[i] * DEG;
        if (isnan(phi)) {
            ds->ux[i] = ds->uy[i] = ds->uz[i] = NAN;
            continue;
        }
        ds->ux[i] = sbi_cos(phi) * sbi_cos(lambda);
        ds->uy[i] = sbi_cos(phi) * sbi_sin(lambda);
        ds->uz[i] = sbi_sin(phi);
    }
    ds->loaded = true;
    goto done;
nomem:
    st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
done:
    free(attr_of);
    if (st != SB_OK) clear(ds);
    return st;
}

double sbi_geo_distance(const sb_dataset *ds, size_t a, size_t b) {
    double dx = ds->ux[a] - ds->ux[b], dy = ds->uy[a] - ds->uy[b], dz = ds->uz[a] - ds->uz[b];
    double chord = sqrt(dx * dx + dy * dy + dz * dz);
    return 2.0 * EARTH_RADIUS_KM * sbi_asin(chord > 2.0 ? 1.0 : chord * 0.5);
}

double sb_great_circle_km(double lat1, double lon1, double lat2, double lon2) {
    double p1 = lat1 * DEG, l1 = lon1 * DEG, p2 = lat2 * DEG, l2 = lon2 * DEG;
    double dx = sbi_cos(p1) * sbi_cos(l1) - sbi_cos(p2) * sbi_cos(l2);
    double dy = sbi_cos(p1) * sbi_sin(l1) - sbi_cos(p2) * sbi_sin(l2);
    double dz = sbi_sin(p1) - sbi_sin(p2);
    double chord = sqrt(dx * dx + dy * dy + dz * dz);
    return 2.0 * EARTH_RADIUS_KM * sbi_asin(chord > 2.0 ? 1.0 : chord * 0.5);
}

sb_status sb_dataset_set_label(sb_dataset *ds, const char *label, sb_error *err) {
    char *copy;
    if (!ds || !label) return sbi_fail(err, SB_ERR_ARGUMENT, "no dataset or no label");
    copy = sbi_strdup(label);
    if (!copy) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    free(ds->label);
    ds->label = copy;
    return SB_OK;
}

static bool name_taken(const sb_dataset *ds, const char *name) {
    size_t i;
    for (i = 0; i < ds->ntrees; i++)
        if (strcmp(ds->trees[i].name, name) == 0) return true;
    for (i = 0; i < ds->nmatrices; i++)
        if (strcmp(ds->matrices[i].name, name) == 0) return true;
    return false;
}

static bool valid_name(const char *name) {
    const char *p;
    if (!*name) return false;
    for (p = name; *p; p++)
        if (*p == ',' || *p == '=' || *p == ':' || *p == '*' || *p == ' ' || *p == '\t') return false;
    return true;
}

sb_status sb_dataset_add_tree(sb_dataset *ds, const char *name, const char *newick, size_t len, sb_error *err) {
    sbi_tree t;
    sbi_tree *grown;
    sb_status st;
    if (!ds || !name || !newick) return sbi_fail(err, SB_ERR_ARGUMENT, "no dataset, name or text");
    if (!ds->loaded) return sbi_fail(err, SB_ERR_ARGUMENT, "load the languages first");
    if (!valid_name(name)) return sbi_fail(err, SB_ERR_ARGUMENT, "invalid name %s", name);
    if (name_taken(ds, name)) return sbi_fail(err, SB_ERR_DUPLICATE, "a tree or matrix named %s exists", name);
    memset(&t, 0, sizeof t);
    st = sbi_tree_parse(&t, ds, newick, len, err);
    if (st != SB_OK) return st;
    t.name = sbi_strdup(name);
    grown = realloc(ds->trees, (ds->ntrees + 1) * sizeof *grown);
    if (!t.name || !grown) {
        sbi_tree_free(&t);
        if (grown) ds->trees = grown;
        return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    }
    ds->trees = grown;
    ds->trees[ds->ntrees++] = t;
    return SB_OK;
}

sb_status sb_dataset_add_matrix(sb_dataset *ds, const char *name, const char *tsv, size_t len, sb_error *err) {
    sbi_matrix m;
    sbi_matrix *grown;
    sb_status st;
    if (!ds || !name || !tsv) return sbi_fail(err, SB_ERR_ARGUMENT, "no dataset, name or text");
    if (!ds->loaded) return sbi_fail(err, SB_ERR_ARGUMENT, "load the languages first");
    if (!valid_name(name)) return sbi_fail(err, SB_ERR_ARGUMENT, "invalid name %s", name);
    if (name_taken(ds, name)) return sbi_fail(err, SB_ERR_DUPLICATE, "a tree or matrix named %s exists", name);
    memset(&m, 0, sizeof m);
    st = sbi_matrix_parse(&m, ds, tsv, len, err);
    if (st != SB_OK) return st;
    m.name = sbi_strdup(name);
    grown = realloc(ds->matrices, (ds->nmatrices + 1) * sizeof *grown);
    if (!m.name || !grown) {
        sbi_matrix_free(&m);
        if (grown) ds->matrices = grown;
        return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    }
    ds->matrices = grown;
    ds->matrices[ds->nmatrices++] = m;
    return SB_OK;
}

size_t sb_dataset_size(const sb_dataset *ds) { return ds ? ds->n : 0; }

const char *sb_dataset_id(const sb_dataset *ds, size_t index) {
    return ds && index < ds->n ? ds->ids[index] : NULL;
}

long sb_dataset_index(const sb_dataset *ds, const char *id) {
    size_t i;
    if (!ds || !id || !ds->loaded) return -1;
    i = sbi_index_get(&ds->index, id, strlen(id));
    return i == SIZE_MAX ? -1 : (long)i;
}

size_t sbi_dataset_column(const sb_dataset *ds, const char *name) {
    size_t c;
    for (c = 0; c < ds->columns; c++)
        if (strcmp(ds->column_names[c], name) == 0) return c;
    return SIZE_MAX;
}

const char *sb_dataset_attribute(const sb_dataset *ds, size_t index, const char *column) {
    size_t c;
    if (!ds || !column || index >= ds->n) return NULL;
    c = sbi_dataset_column(ds, column);
    return c == SIZE_MAX ? NULL : ds->values[c][index];
}

size_t sb_dataset_tree_count(const sb_dataset *ds) { return ds ? ds->ntrees : 0; }

const char *sb_dataset_tree_name(const sb_dataset *ds, size_t i) {
    return ds && i < ds->ntrees ? ds->trees[i].name : NULL;
}

const sbi_tree *sbi_dataset_tree(const sb_dataset *ds, const char *name) {
    size_t i;
    for (i = 0; i < ds->ntrees; i++)
        if (strcmp(ds->trees[i].name, name) == 0) return &ds->trees[i];
    return NULL;
}

const sbi_matrix *sbi_dataset_matrix(const sb_dataset *ds, const char *name) {
    size_t i;
    for (i = 0; i < ds->nmatrices; i++)
        if (strcmp(ds->matrices[i].name, name) == 0) return &ds->matrices[i];
    return NULL;
}

bool sbi_has_item(const char *value, const char *item, size_t n) {
    const char *p = value;
    if (!value) return false;
    for (;;) {
        const char *end = strchr(p, ';');
        size_t len = end ? (size_t)(end - p) : strlen(p);
        if (len == n && memcmp(p, item, n) == 0) return true;
        if (!end) return false;
        p = end + 1;
    }
}
