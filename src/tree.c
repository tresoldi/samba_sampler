#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "dataset.h"

void sbi_tree_free(sbi_tree *t) {
    size_t k;
    if (!t) return;
    free(t->name);
    free(t->parent);
    free(t->length);
    free(t->depth);
    free(t->language);
    free(t->tip_of);
    free(t->level);
    free(t->euler);
    free(t->first);
    if (t->table)
        for (k = 0; k < t->levels; k++) free(t->table[k]);
    free(t->table);
    memset(t, 0, sizeof *t);
}

typedef struct parser {
    const char *s;
    size_t n, pos;
    sbi_tree *t;
    size_t cap;
    bool *has_length;
} parser;

static bool grow(parser *p) {
    size_t need = p->t->nodes + 1;
    size_t cap = p->cap;
    if (need <= cap) return true;
    cap = cap ? cap * 2 : 1024;
    {
        long *parent = realloc(p->t->parent, cap * sizeof *parent);
        if (!parent) return false;
        p->t->parent = parent;
    }
    {
        double *length = realloc(p->t->length, cap * sizeof *length);
        if (!length) return false;
        p->t->length = length;
    }
    {
        long *language = realloc(p->t->language, cap * sizeof *language);
        if (!language) return false;
        p->t->language = language;
    }
    {
        bool *has = realloc(p->has_length, cap * sizeof *has);
        if (!has) return false;
        p->has_length = has;
    }
    p->cap = cap;
    return true;
}

static void skip(parser *p) {
    while (p->pos < p->n) {
        char c = p->s[p->pos];
        if (c == ' ' || c == '\t' || c == '\n' || c == '\r') {
            p->pos++;
        } else if (c == '[') {
            while (p->pos < p->n && p->s[p->pos] != ']') p->pos++;
            if (p->pos < p->n) p->pos++;
        } else {
            break;
        }
    }
}

static bool is_label_char(char c) {
    return c != '(' && c != ')' && c != ',' && c != ':' && c != ';' && c != '[' && c != ' ' && c != '\t' &&
           c != '\n' && c != '\r' && c != '\'';
}

/* Reads a label into a fresh string (quoted labels with '' for a quote); NULL when out of memory. */
static char *read_label(parser *p, bool *empty) {
    size_t start = p->pos;
    *empty = false;
    if (p->pos < p->n && p->s[p->pos] == '\'') {
        size_t cap = 16, len = 0;
        char *buf = malloc(cap);
        if (!buf) return NULL;
        p->pos++;
        while (p->pos < p->n) {
            char c = p->s[p->pos++];
            if (c == '\'') {
                if (p->pos < p->n && p->s[p->pos] == '\'') {
                    p->pos++;
                } else {
                    break;
                }
            }
            if (len + 2 > cap) {
                char *b = realloc(buf, cap *= 2);
                if (!b) {
                    free(buf);
                    return NULL;
                }
                buf = b;
            }
            buf[len++] = c;
        }
        buf[len] = '\0';
        return buf;
    }
    while (p->pos < p->n && is_label_char(p->s[p->pos])) p->pos++;
    *empty = p->pos == start;
    return sbi_strndup(p->s + start, p->pos - start);
}

static long new_node(parser *p, long parent) {
    size_t i;
    if (!grow(p)) return -1;
    i = p->t->nodes++;
    p->t->parent[i] = parent;
    p->t->length[i] = 0.0;
    p->t->language[i] = -1;
    p->has_length[i] = false;
    return (long)i;
}

static sb_status build_lca(sbi_tree *t, sb_error *err);

sb_status sbi_tree_parse(sbi_tree *t, const sb_dataset *ds, const char *text, size_t len, sb_error *err) {
    parser p;
    long *stack = NULL;
    size_t depth = 0, stack_cap = 0, i, with_length = 0, tips = 0;
    long last = -1;
    bool expect_child = true, closed = false;
    sb_status st = SB_OK;
    memset(&p, 0, sizeof p);
    p.s = text;
    p.n = len;
    p.t = t;
    t->tip_of = sbi_alloc(ds->n, sizeof *t->tip_of);
    if (!t->tip_of) return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
    for (i = 0; i < ds->n; i++) t->tip_of[i] = -1;
    for (;;) {
        char c;
        skip(&p);
        if (p.pos >= p.n) {
            st = sbi_fail(err, SB_ERR_PARSE, "the tree does not end with ';'");
            goto done;
        }
        c = p.s[p.pos];
        if (c == ';') {
            p.pos++;
            break;
        }
        if (closed && c != ':') {
            st = sbi_fail(err, SB_ERR_PARSE, "text after the root at offset %zu", p.pos);
            goto done;
        }
        if (c == '(') {
            long node;
            if (!expect_child) {
                st = sbi_fail(err, SB_ERR_PARSE, "unexpected '(' at offset %zu", p.pos);
                goto done;
            }
            node = new_node(&p, depth ? stack[depth - 1] : -1);
            if (node < 0 || !sbi_reserve((void **)&stack, &stack_cap, depth + 1, sizeof *stack)) goto nomem;
            stack[depth++] = node;
            p.pos++;
            expect_child = true;
        } else if (c == ',') {
            if (!depth || expect_child) {
                st = sbi_fail(err, SB_ERR_PARSE, "unexpected ',' at offset %zu", p.pos);
                goto done;
            }
            p.pos++;
            expect_child = true;
        } else if (c == ')') {
            if (!depth || expect_child) {
                st = sbi_fail(err, SB_ERR_PARSE, "unexpected ')' at offset %zu", p.pos);
                goto done;
            }
            last = stack[--depth];
            p.pos++;
            expect_child = false;
            /* an internal label, ignored */
            skip(&p);
            if (p.pos < p.n && (is_label_char(p.s[p.pos]) || p.s[p.pos] == '\'')) {
                bool empty;
                char *label = read_label(&p, &empty);
                if (!label) goto nomem;
                free(label);
            }
            if (!depth) closed = true;
        } else if (c == ':') {
            double v;
            size_t start;
            if (last < 0 || expect_child) {
                st = sbi_fail(err, SB_ERR_PARSE, "a branch length without a node at offset %zu", p.pos);
                goto done;
            }
            p.pos++;
            skip(&p);
            start = p.pos;
            while (p.pos < p.n && (strchr("0123456789.eE+-", p.s[p.pos]) != NULL || p.s[p.pos] == 'n' ||
                                   p.s[p.pos] == 'a' || p.s[p.pos] == 'i' || p.s[p.pos] == 'f'))
                p.pos++;
            if (!sbi_parse_double(p.s + start, p.pos - start, &v) || !isfinite(v) || v < 0) {
                st = sbi_fail(err, SB_ERR_PARSE, "bad branch length at offset %zu", start);
                goto done;
            }
            t->length[last] = v;
            p.has_length[last] = true;
        } else {
            bool empty;
            char *label;
            long node, lang;
            if (!expect_child) {
                st = sbi_fail(err, SB_ERR_PARSE, "unexpected text at offset %zu", p.pos);
                goto done;
            }
            label = read_label(&p, &empty);
            if (!label) goto nomem;
            if (empty) {
                free(label);
                st = sbi_fail(err, SB_ERR_PARSE, "unexpected character '%c' at offset %zu", c, p.pos);
                goto done;
            }
            lang = sb_dataset_index(ds, label);
            if (lang < 0) {
                st = sbi_fail(err, SB_ERR_UNKNOWN, "tip %s is not a language of the dataset", label);
                free(label);
                goto done;
            }
            if (t->tip_of[lang] >= 0) {
                st = sbi_fail(err, SB_ERR_DUPLICATE, "tip %s appears twice", label);
                free(label);
                goto done;
            }
            free(label);
            node = new_node(&p, depth ? stack[depth - 1] : -1);
            if (node < 0) goto nomem;
            t->language[node] = lang;
            t->tip_of[lang] = node;
            tips++;
            last = node;
            expect_child = false;
            if (!depth) closed = true;
        }
    }
    if (depth) {
        st = sbi_fail(err, SB_ERR_PARSE, "unbalanced parentheses");
        goto done;
    }
    if (tips == 0) {
        st = sbi_fail(err, SB_ERR_PARSE, "the tree has no tips");
        goto done;
    }
    /* internal nodes without children are refused: every leaf is a language */
    {
        size_t *children = sbi_calloc(t->nodes, sizeof *children);
        if (!children) goto nomem;
        for (i = 1; i < t->nodes; i++) children[t->parent[i]]++;
        for (i = 0; i < t->nodes; i++) {
            if (t->language[i] < 0 && children[i] == 0) {
                free(children);
                st = sbi_fail(err, SB_ERR_PARSE, "an empty clade '()'");
                goto done;
            }
        }
        free(children);
    }
    for (i = 1; i < t->nodes; i++) with_length += p.has_length[i];
    if (with_length == 0) {
        /* a topology only: every branch counts 1 */
        for (i = 1; i < t->nodes; i++) t->length[i] = 1.0;
    } else if (with_length != t->nodes - 1) {
        st = sbi_fail(err, SB_ERR_PARSE, "%zu of %zu branches have no length", t->nodes - 1 - with_length,
                      t->nodes - 1);
        goto done;
    }
    t->length[0] = 0.0;
    t->depth = sbi_alloc(t->nodes, sizeof *t->depth);
    t->level = sbi_alloc(t->nodes, sizeof *t->level);
    if (!t->depth || !t->level) goto nomem;
    t->depth[0] = 0.0;
    t->level[0] = 0;
    for (i = 1; i < t->nodes; i++) {
        /* preorder: a parent always precedes its children */
        t->depth[i] = t->depth[t->parent[i]] + t->length[i];
        t->level[i] = t->level[t->parent[i]] + 1;
    }
    t->max_depth = 0.0;
    for (i = 0; i < t->nodes; i++)
        if (t->language[i] >= 0 && t->depth[i] > t->max_depth) t->max_depth = t->depth[i];
    st = build_lca(t, err);
    goto done;
nomem:
    st = sbi_fail(err, SB_ERR_NOMEM, "out of memory");
done:
    free(stack);
    free(p.has_length);
    if (st != SB_OK) sbi_tree_free(t);
    return st;
}

static size_t floor_log2(size_t x) {
    size_t k = 0;
    while (x >>= 1) k++;
    return k;
}

static sb_status build_lca(sbi_tree *t, sb_error *err) {
    size_t n = t->nodes, m = 2 * n - 1, i, k, pos = 0;
    size_t *first_child = NULL, *next_sibling = NULL, *last_child = NULL, *stack = NULL, *cursor = NULL;
    size_t top = 0;
    t->euler = sbi_alloc(m, sizeof *t->euler);
    t->first = sbi_alloc(n, sizeof *t->first);
    first_child = sbi_alloc(n, sizeof *first_child);
    next_sibling = sbi_alloc(n, sizeof *next_sibling);
    last_child = sbi_alloc(n, sizeof *last_child);
    stack = sbi_alloc(n, sizeof *stack);
    cursor = sbi_alloc(n, sizeof *cursor);
    if (!t->euler || !t->first || !first_child || !next_sibling || !last_child || !stack || !cursor) goto nomem;
    for (i = 0; i < n; i++) first_child[i] = next_sibling[i] = last_child[i] = SIZE_MAX;
    for (i = 1; i < n; i++) {
        size_t par = (size_t)t->parent[i];
        if (first_child[par] == SIZE_MAX)
            first_child[par] = i;
        else
            next_sibling[last_child[par]] = i;
        last_child[par] = i;
    }
    /* iterative Euler tour */
    stack[top++] = 0;
    cursor[0] = first_child[0];
    t->first[0] = pos;
    t->euler[pos++] = 0;
    while (top) {
        size_t u = stack[top - 1];
        size_t c = cursor[u];
        if (c != SIZE_MAX) {
            cursor[u] = next_sibling[c];
            stack[top++] = c;
            cursor[c] = first_child[c];
            t->first[c] = pos;
            t->euler[pos++] = c;
        } else {
            top--;
            if (top) t->euler[pos++] = stack[top - 1];
        }
    }
    t->levels = floor_log2(m) + 1;
    t->table = sbi_calloc(t->levels, sizeof *t->table);
    if (!t->table) goto nomem;
    t->table[0] = sbi_alloc(m, sizeof **t->table);
    if (!t->table[0]) goto nomem;
    memcpy(t->table[0], t->euler, m * sizeof *t->euler);
    for (k = 1; k < t->levels; k++) {
        size_t half = (size_t)1 << (k - 1), span = (size_t)1 << k;
        t->table[k] = sbi_alloc(m - span + 1, sizeof **t->table);
        if (!t->table[k]) goto nomem;
        for (i = 0; i + span <= m; i++) {
            size_t a = t->table[k - 1][i], b = t->table[k - 1][i + half];
            t->table[k][i] = t->level[a] <= t->level[b] ? a : b;
        }
    }
    free(first_child);
    free(next_sibling);
    free(last_child);
    free(stack);
    free(cursor);
    return SB_OK;
nomem:
    free(first_child);
    free(next_sibling);
    free(last_child);
    free(stack);
    free(cursor);
    return sbi_fail(err, SB_ERR_NOMEM, "out of memory");
}

size_t sbi_tree_lca(const sbi_tree *t, size_t u, size_t v) {
    size_t l = t->first[u], r = t->first[v], k, a, b;
    if (l > r) {
        size_t x = l;
        l = r;
        r = x;
    }
    k = floor_log2(r - l + 1);
    a = t->table[k][l];
    b = t->table[k][r + 1 - ((size_t)1 << k)];
    return t->level[a] <= t->level[b] ? a : b;
}

double sbi_tree_distance(const sbi_tree *t, size_t a, size_t b) {
    size_t u = (size_t)t->tip_of[a], v = (size_t)t->tip_of[b];
    size_t w = sbi_tree_lca(t, u, v);
    return (t->depth[u] - t->depth[w]) + (t->depth[v] - t->depth[w]);
}
