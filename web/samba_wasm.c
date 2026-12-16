/*
 * WebAssembly adapter: a small JSON-out surface over samba.h for JavaScript
 * (web/samba-api.js). Every function returning `char *` returns a string the
 * caller must hand back to samba_free; samba_version's is static. Errors are
 * {"error": message, "status": status}. Parameters come as "key=value" lines.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "samba.h"

#ifdef __EMSCRIPTEN__
#include <emscripten.h>
#else
#define EMSCRIPTEN_KEEPALIVE
#endif

EMSCRIPTEN_KEEPALIVE sb_dataset *samba_dataset_new(void);
EMSCRIPTEN_KEEPALIVE void samba_dataset_free(sb_dataset *ds);
EMSCRIPTEN_KEEPALIVE char *samba_dataset_load_languages(sb_dataset *ds, const char *tsv);
EMSCRIPTEN_KEEPALIVE char *samba_dataset_add_tree(sb_dataset *ds, const char *name, const char *newick);
EMSCRIPTEN_KEEPALIVE char *samba_dataset_add_matrix(sb_dataset *ds, const char *name, const char *tsv);
EMSCRIPTEN_KEEPALIVE char *samba_dataset_set_label(sb_dataset *ds, const char *label);
EMSCRIPTEN_KEEPALIVE char *samba_sample(sb_dataset *ds, const char *params);
EMSCRIPTEN_KEEPALIVE char *samba_evaluate(sb_dataset *ds, const char *params, const char *ids);
EMSCRIPTEN_KEEPALIVE char *samba_great_circle_km(double lat1, double lon1, double lat2, double lon2);
EMSCRIPTEN_KEEPALIVE const char *samba_version(void);
EMSCRIPTEN_KEEPALIVE void samba_free(char *text);

/* A growable string; on allocation failure data becomes NULL and stays so. */
typedef struct buf {
    char *data;
    size_t len, cap;
} buf;

static void put(buf *b, const char *s, size_t n) {
    if (!b->data) return;
    if (b->len + n + 1 > b->cap) {
        size_t cap = b->cap * 2;
        char *d;
        while (cap < b->len + n + 1) cap *= 2;
        d = realloc(b->data, cap);
        if (!d) {
            free(b->data);
            b->data = NULL;
            return;
        }
        b->data = d;
        b->cap = cap;
    }
    memcpy(b->data + b->len, s, n);
    b->len += n;
    b->data[b->len] = '\0';
}

static void puts_(buf *b, const char *s) { put(b, s, strlen(s)); }

static void put_json_string(buf *b, const char *s) {
    puts_(b, "\"");
    for (; s && *s; s++) {
        unsigned char c = (unsigned char)*s;
        if (c == '"' || c == '\\') {
            char e[2] = {'\\', (char)c};
            put(b, e, 2);
        } else if (c < 0x20) {
            char e[8];
            snprintf(e, sizeof e, "\\u%04x", c);
            puts_(b, e);
        } else {
            put(b, (const char *)&c, 1);
        }
    }
    puts_(b, "\"");
}

static void put_number(buf *b, double v) {
    char tmp[40];
    if (isnan(v) || isinf(v)) {
        puts_(b, "null");
        return;
    }
    snprintf(tmp, sizeof tmp, "%.17g", v);
    puts_(b, tmp);
}

static buf start(void) {
    buf b;
    b.cap = 256;
    b.len = 0;
    b.data = malloc(b.cap);
    if (b.data) b.data[0] = '\0';
    return b;
}

static char *error_json(const sb_error *err) {
    buf b = start();
    puts_(&b, "{\"error\":");
    put_json_string(&b, err->message);
    puts_(&b, ",\"status\":");
    put_json_string(&b, sb_status_string(err->status));
    puts_(&b, "}");
    return b.data;
}

static char *ok_json(void) {
    buf b = start();
    puts_(&b, "{\"ok\":true}");
    return b.data;
}

static char *status_json(sb_status st, const sb_error *err) { return st == SB_OK ? ok_json() : error_json(err); }

sb_dataset *samba_dataset_new(void) { return sb_dataset_new(); }
void samba_dataset_free(sb_dataset *ds) { sb_dataset_free(ds); }

char *samba_dataset_load_languages(sb_dataset *ds, const char *tsv) {
    sb_error err;
    return status_json(sb_dataset_load_languages(ds, tsv, strlen(tsv), &err), &err);
}

char *samba_dataset_add_tree(sb_dataset *ds, const char *name, const char *newick) {
    sb_error err;
    return status_json(sb_dataset_add_tree(ds, name, newick, strlen(newick), &err), &err);
}

char *samba_dataset_add_matrix(sb_dataset *ds, const char *name, const char *tsv) {
    sb_error err;
    return status_json(sb_dataset_add_matrix(ds, name, tsv, strlen(tsv), &err), &err);
}

char *samba_dataset_set_label(sb_dataset *ds, const char *label) {
    sb_error err;
    return status_json(sb_dataset_set_label(ds, label, &err), &err);
}

/* Parameters from "key=value" lines. */
static sb_params *parse_params(const char *text, sb_error *err) {
    sb_params *p = sb_params_new();
    const char *line = text;
    if (!p) {
        err->status = SB_ERR_NOMEM;
        strcpy(err->message, "out of memory");
        return NULL;
    }
    while (line && *line) {
        const char *end = strchr(line, '\n');
        size_t n = end ? (size_t)(end - line) : strlen(line);
        const char *eq = memchr(line, '=', n);
        if (n) {
            char key[64], *value;
            size_t kn;
            if (!eq || (size_t)(eq - line) >= sizeof key) {
                err->status = SB_ERR_PARSE;
                snprintf(err->message, sizeof err->message, "a parameter line is not key=value");
                sb_params_free(p);
                return NULL;
            }
            kn = (size_t)(eq - line);
            memcpy(key, line, kn);
            key[kn] = '\0';
            value = malloc(n - kn);
            if (!value) {
                sb_params_free(p);
                err->status = SB_ERR_NOMEM;
                strcpy(err->message, "out of memory");
                return NULL;
            }
            memcpy(value, eq + 1, n - kn - 1);
            value[n - kn - 1] = '\0';
            if (sb_params_set(p, key, value, err) != SB_OK) {
                free(value);
                sb_params_free(p);
                return NULL;
            }
            free(value);
        }
        line = end ? end + 1 : NULL;
    }
    return p;
}

char *samba_sample(sb_dataset *ds, const char *params) {
    sb_error err;
    sb_params *p = parse_params(params, &err);
    sb_result *r = NULL;
    buf b;
    size_t s, i;
    if (!p) return error_json(&err);
    if (sb_sample(ds, p, &r, &err) != SB_OK) {
        sb_params_free(p);
        return error_json(&err);
    }
    sb_params_free(p);
    b = start();
    puts_(&b, "{\"samples\":[");
    for (s = 0; s < sb_result_count(r); s++) {
        const size_t *m = sb_result_members(r, s);
        if (s) puts_(&b, ",");
        puts_(&b, "[");
        for (i = 0; i < sb_result_size(r, s); i++) {
            if (i) puts_(&b, ",");
            put_json_string(&b, sb_dataset_id(ds, m[i]));
        }
        puts_(&b, "]");
    }
    puts_(&b, "],\"recipe\":");
    put_json_string(&b, sb_result_recipe(r));
    puts_(&b, "}");
    sb_result_free(r);
    return b.data;
}

char *samba_evaluate(sb_dataset *ds, const char *params, const char *ids) {
    sb_error err;
    sb_params *p = parse_params(params, &err);
    sb_report *rep = NULL;
    size_t *m = NULL, n = 0, cap = 0, i;
    const char *s = ids;
    buf b;
    if (!p) return error_json(&err);
    while (s && *s) {
        const char *end = strchr(s, ',');
        size_t len = end ? (size_t)(end - s) : strlen(s);
        if (len) {
            char id[128];
            long ix;
            if (len >= sizeof id) len = sizeof id - 1;
            memcpy(id, s, len);
            id[len] = '\0';
            ix = sb_dataset_index(ds, id);
            if (ix < 0) {
                err.status = SB_ERR_UNKNOWN;
                snprintf(err.message, sizeof err.message, "unknown language %s", id);
                free(m);
                sb_params_free(p);
                return error_json(&err);
            }
            if (n == cap) {
                size_t *g = realloc(m, (cap = cap ? cap * 2 : 64) * sizeof *m);
                if (!g) {
                    free(m);
                    sb_params_free(p);
                    err.status = SB_ERR_NOMEM;
                    strcpy(err.message, "out of memory");
                    return error_json(&err);
                }
                m = g;
            }
            m[n++] = (size_t)ix;
        }
        s = end ? end + 1 : NULL;
    }
    if (sb_evaluate(ds, p, m, n, &rep, &err) != SB_OK) {
        free(m);
        sb_params_free(p);
        return error_json(&err);
    }
    free(m);
    sb_params_free(p);
    b = start();
    puts_(&b, "{");
    for (i = 0; i < sb_report_count(rep); i++) {
        if (i) puts_(&b, ",");
        put_json_string(&b, sb_report_key(rep, i));
        puts_(&b, ":");
        put_number(&b, sb_report_value(rep, i));
    }
    puts_(&b, "}");
    sb_report_free(rep);
    return b.data;
}

char *samba_great_circle_km(double lat1, double lon1, double lat2, double lon2) {
    buf b = start();
    put_number(&b, sb_great_circle_km(lat1, lon1, lat2, lon2));
    return b.data;
}

const char *samba_version(void) { return sb_version(); }
void samba_free(char *text) { free(text); }
