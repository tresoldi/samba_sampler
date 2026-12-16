#include "core.h"

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

sb_status sbi_fail(sb_error *err, sb_status status, const char *fmt, ...) {
    if (err) {
        va_list ap;
        err->status = status;
        va_start(ap, fmt);
        vsnprintf(err->message, sizeof err->message, fmt, ap);
        va_end(ap);
    }
    return status;
}

void *sbi_alloc(size_t n, size_t size) {
    size_t total;
    if (size && n > SIZE_MAX / size) return NULL;
    total = n * size;
    return malloc(total ? total : 1);
}

void *sbi_calloc(size_t n, size_t size) {
    return calloc(n ? n : 1, size ? size : 1);
}

bool sbi_reserve(void **buf, size_t *cap, size_t need, size_t size) {
    size_t c = *cap ? *cap : 8;
    void *p;
    if (need <= *cap) return true;
    while (c < need) {
        if (c > SIZE_MAX / 2) return false;
        c *= 2;
    }
    if (c > SIZE_MAX / size) return false;
    p = realloc(*buf, c * size);
    if (!p) return false;
    *buf = p;
    *cap = c;
    return true;
}

char *sbi_strndup(const char *s, size_t n) {
    char *d = malloc(n + 1);
    if (!d) return NULL;
    memcpy(d, s, n);
    d[n] = '\0';
    return d;
}

char *sbi_strdup(const char *s) { return sbi_strndup(s, strlen(s)); }

/* Exact powers of ten as doubles: every one up to 1e22 is representable. */
static const double POW10[23] = {1e0,  1e1,  1e2,  1e3,  1e4,  1e5,  1e6,  1e7,  1e8,  1e9,  1e10, 1e11,
                                 1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22};

static bool same_word(const char *s, size_t n, const char *w) {
    size_t i;
    if (strlen(w) != n) return false;
    for (i = 0; i < n; i++) {
        char c = s[i];
        if (c >= 'A' && c <= 'Z') c = (char)(c - 'A' + 'a');
        if (c != w[i]) return false;
    }
    return true;
}

bool sbi_parse_double(const char *s, size_t n, double *out) {
    size_t i = 0;
    bool neg = false, digits = false;
    uint64_t mant = 0;
    int sig = 0, exp10 = 0, e = 0;
    bool eneg = false;
    if (n && (s[0] == '-' || s[0] == '+')) {
        neg = s[0] == '-';
        i = 1;
    }
    if (same_word(s + i, n - i, "inf") || same_word(s + i, n - i, "infinity")) {
        *out = neg ? -HUGE_VAL : HUGE_VAL;
        return true;
    }
    if (same_word(s + i, n - i, "nan")) {
        *out = NAN;
        return true;
    }
    for (; i < n && s[i] >= '0' && s[i] <= '9'; i++) {
        digits = true;
        if (mant == 0 && s[i] == '0') continue;
        if (sig < 19) {
            mant = mant * 10 + (uint64_t)(s[i] - '0');
            sig++;
        } else {
            exp10++;
        }
    }
    if (i < n && s[i] == '.') {
        for (i++; i < n && s[i] >= '0' && s[i] <= '9'; i++) {
            digits = true;
            if (mant == 0 && s[i] == '0') {
                exp10--;
                continue;
            }
            if (sig < 19) {
                mant = mant * 10 + (uint64_t)(s[i] - '0');
                sig++;
                exp10--;
            }
        }
    }
    if (!digits) return false;
    if (i < n && (s[i] == 'e' || s[i] == 'E')) {
        bool edig = false;
        i++;
        if (i < n && (s[i] == '-' || s[i] == '+')) {
            eneg = s[i] == '-';
            i++;
        }
        for (; i < n && s[i] >= '0' && s[i] <= '9'; i++) {
            edig = true;
            if (e < 10000) e = e * 10 + (s[i] - '0');
        }
        if (!edig) return false;
        exp10 += eneg ? -e : e;
    }
    if (i != n) return false;
    if (mant == 0) {
        *out = neg ? -0.0 : 0.0;
        return true;
    }
    /* Fast path: both operands exact, so one correctly rounded operation. */
    if (mant < ((uint64_t)1 << 53) && exp10 >= -22 && exp10 <= 22) {
        double m = (double)mant;
        double v = exp10 < 0 ? m / POW10[-exp10] : m * POW10[exp10];
        *out = neg ? -v : v;
        return true;
    }
    {
        /* Rare in the data: fall back on the C library, in the "C" decimal form. */
        char buf[64];
        int len = snprintf(buf, sizeof buf, "%llue%d", (unsigned long long)mant, exp10);
        double v;
        if (len <= 0 || (size_t)len >= sizeof buf) return false;
        v = strtod(buf, NULL);
        *out = neg ? -v : v;
        return true;
    }
}

bool sbi_parse_u64(const char *s, size_t n, uint64_t *out) {
    uint64_t v = 0;
    size_t i;
    if (!n) return false;
    for (i = 0; i < n; i++) {
        unsigned d;
        if (s[i] < '0' || s[i] > '9') return false;
        d = (unsigned)(s[i] - '0');
        if (v > (UINT64_MAX - d) / 10) return false;
        v = v * 10 + d;
    }
    *out = v;
    return true;
}

uint64_t sbi_fnv1a(const char *s, size_t n) {
    uint64_t h = 1469598103934665603ULL;
    size_t i;
    for (i = 0; i < n; i++) {
        h ^= (unsigned char)s[i];
        h *= 1099511628211ULL;
    }
    return h;
}

bool sbi_index_init(sbi_index *ix, size_t expected) {
    size_t cap = 16;
    while (cap < expected * 2 + 1) cap *= 2;
    ix->keys = sbi_calloc(cap, sizeof *ix->keys);
    ix->values = sbi_calloc(cap, sizeof *ix->values);
    ix->cap = cap;
    ix->count = 0;
    if (!ix->keys || !ix->values) {
        sbi_index_free(ix);
        return false;
    }
    return true;
}

void sbi_index_free(sbi_index *ix) {
    free((void *)ix->keys);
    free(ix->values);
    ix->keys = NULL;
    ix->values = NULL;
    ix->cap = ix->count = 0;
}

static size_t slot_of(const sbi_index *ix, const char *key, size_t n) {
    size_t mask = ix->cap - 1;
    size_t h = (size_t)sbi_fnv1a(key, n) & mask;
    while (ix->keys[h]) {
        if (strncmp(ix->keys[h], key, n) == 0 && ix->keys[h][n] == '\0') return h;
        h = (h + 1) & mask;
    }
    return h;
}

bool sbi_index_put(sbi_index *ix, const char *key, size_t value, bool *existed) {
    size_t n = strlen(key), h;
    if ((ix->count + 1) * 2 > ix->cap) {
        sbi_index bigger;
        size_t i;
        if (!sbi_index_init(&bigger, ix->cap)) return false;
        for (i = 0; i < ix->cap; i++) {
            if (ix->keys[i]) {
                size_t s = slot_of(&bigger, ix->keys[i], strlen(ix->keys[i]));
                bigger.keys[s] = ix->keys[i];
                bigger.values[s] = ix->values[i];
                bigger.count++;
            }
        }
        sbi_index_free(ix);
        *ix = bigger;
    }
    h = slot_of(ix, key, n);
    if (ix->keys[h]) {
        if (existed) *existed = true;
        return true;
    }
    if (existed) *existed = false;
    ix->keys[h] = key;
    ix->values[h] = value;
    ix->count++;
    return true;
}

size_t sbi_index_get(const sbi_index *ix, const char *key, size_t n) {
    size_t h;
    if (!ix->cap) return SIZE_MAX;
    h = slot_of(ix, key, n);
    return ix->keys[h] ? ix->values[h] : SIZE_MAX;
}
