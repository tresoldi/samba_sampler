/*
 * R bindings: .Call entry points over samba.h. Every computation is in the
 * C library; R/samba.R translates parameters and wraps the results.
 */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <stdlib.h>
#include <string.h>

#include "samba.h"

/* Copies an error message out before the long jump, so nothing leaks. */
static void stop(const sb_error *err) {
    char msg[300];
    snprintf(msg, sizeof msg, "%s (%s)", err->message, sb_status_string(err->status));
    Rf_error("%s", msg);
}

static void finalize(SEXP ptr) {
    sb_dataset *ds = R_ExternalPtrAddr(ptr);
    if (ds) {
        sb_dataset_free(ds);
        R_ClearExternalPtr(ptr);
    }
}

static sb_dataset *dataset_of(SEXP ptr) {
    sb_dataset *ds;
    if (TYPEOF(ptr) != EXTPTRSXP) Rf_error("not a SAMBA dataset");
    ds = R_ExternalPtrAddr(ptr);
    if (!ds) Rf_error("the SAMBA dataset has been freed");
    return ds;
}

static const char *string_of(SEXP x, const char *what) {
    if (TYPEOF(x) != STRSXP || XLENGTH(x) != 1 || STRING_ELT(x, 0) == NA_STRING)
        Rf_error("%s must be a single string", what);
    return Rf_translateCharUTF8(STRING_ELT(x, 0));
}

SEXP r_sb_dataset_new(void) {
    sb_dataset *ds = sb_dataset_new();
    SEXP ptr;
    if (!ds) Rf_error("out of memory");
    ptr = PROTECT(R_MakeExternalPtr(ds, R_NilValue, R_NilValue));
    R_RegisterCFinalizerEx(ptr, finalize, TRUE);
    UNPROTECT(1);
    return ptr;
}

SEXP r_sb_load_languages(SEXP ptr, SEXP text) {
    sb_error err;
    const char *s = string_of(text, "languages");
    if (sb_dataset_load_languages(dataset_of(ptr), s, strlen(s), &err) != SB_OK) stop(&err);
    return R_NilValue;
}

SEXP r_sb_add_tree(SEXP ptr, SEXP name, SEXP text) {
    sb_error err;
    const char *s = string_of(text, "newick");
    if (sb_dataset_add_tree(dataset_of(ptr), string_of(name, "name"), s, strlen(s), &err) != SB_OK) stop(&err);
    return R_NilValue;
}

SEXP r_sb_add_matrix(SEXP ptr, SEXP name, SEXP text) {
    sb_error err;
    const char *s = string_of(text, "matrix");
    if (sb_dataset_add_matrix(dataset_of(ptr), string_of(name, "name"), s, strlen(s), &err) != SB_OK) stop(&err);
    return R_NilValue;
}

SEXP r_sb_set_label(SEXP ptr, SEXP label) {
    sb_error err;
    if (sb_dataset_set_label(dataset_of(ptr), string_of(label, "label"), &err) != SB_OK) stop(&err);
    return R_NilValue;
}

SEXP r_sb_ids(SEXP ptr) {
    sb_dataset *ds = dataset_of(ptr);
    size_t n = sb_dataset_size(ds), i;
    SEXP out = PROTECT(Rf_allocVector(STRSXP, (R_xlen_t)n));
    for (i = 0; i < n; i++) SET_STRING_ELT(out, (R_xlen_t)i, Rf_mkCharCE(sb_dataset_id(ds, i), CE_UTF8));
    UNPROTECT(1);
    return out;
}

SEXP r_sb_column(SEXP ptr, SEXP name) {
    sb_dataset *ds = dataset_of(ptr);
    const char *col = string_of(name, "column");
    size_t n = sb_dataset_size(ds), i;
    SEXP out;
    if (n && !sb_dataset_attribute(ds, 0, col)) Rf_error("no column %s", col);
    out = PROTECT(Rf_allocVector(STRSXP, (R_xlen_t)n));
    for (i = 0; i < n; i++)
        SET_STRING_ELT(out, (R_xlen_t)i, Rf_mkCharCE(sb_dataset_attribute(ds, i, col), CE_UTF8));
    UNPROTECT(1);
    return out;
}

SEXP r_sb_trees(SEXP ptr) {
    sb_dataset *ds = dataset_of(ptr);
    size_t n = sb_dataset_tree_count(ds), i;
    SEXP out = PROTECT(Rf_allocVector(STRSXP, (R_xlen_t)n));
    for (i = 0; i < n; i++) SET_STRING_ELT(out, (R_xlen_t)i, Rf_mkCharCE(sb_dataset_tree_name(ds, i), CE_UTF8));
    UNPROTECT(1);
    return out;
}

/* Parameters from parallel character vectors of keys and values. On failure the error is in *err. */
static sb_params *params_of(SEXP keys, SEXP values, sb_error *err) {
    sb_params *p;
    R_xlen_t i;
    if (TYPEOF(keys) != STRSXP || TYPEOF(values) != STRSXP || XLENGTH(keys) != XLENGTH(values))
        Rf_error("parameters must be character vectors of equal length");
    p = sb_params_new();
    if (!p) Rf_error("out of memory");
    for (i = 0; i < XLENGTH(keys); i++) {
        if (sb_params_set(p, Rf_translateCharUTF8(STRING_ELT(keys, i)), Rf_translateCharUTF8(STRING_ELT(values, i)),
                          err) != SB_OK) {
            sb_params_free(p);
            return NULL;
        }
    }
    return p;
}

SEXP r_sb_sample(SEXP ptr, SEXP keys, SEXP values) {
    sb_dataset *ds = dataset_of(ptr);
    sb_error err;
    sb_params *p = params_of(keys, values, &err);
    sb_result *r = NULL;
    sb_status st;
    SEXP samples, out, names;
    size_t s, i;
    if (!p) stop(&err);
    st = sb_sample(ds, p, &r, &err);
    sb_params_free(p);
    if (st != SB_OK) stop(&err);
    samples = PROTECT(Rf_allocVector(VECSXP, (R_xlen_t)sb_result_count(r)));
    for (s = 0; s < sb_result_count(r); s++) {
        const size_t *m = sb_result_members(r, s);
        SEXP one = PROTECT(Rf_allocVector(STRSXP, (R_xlen_t)sb_result_size(r, s)));
        for (i = 0; i < sb_result_size(r, s); i++)
            SET_STRING_ELT(one, (R_xlen_t)i, Rf_mkCharCE(sb_dataset_id(ds, m[i]), CE_UTF8));
        SET_VECTOR_ELT(samples, (R_xlen_t)s, one);
        UNPROTECT(1);
    }
    out = PROTECT(Rf_allocVector(VECSXP, 2));
    SET_VECTOR_ELT(out, 0, samples);
    SET_VECTOR_ELT(out, 1, Rf_mkString(sb_result_recipe(r)));
    names = PROTECT(Rf_allocVector(STRSXP, 2));
    SET_STRING_ELT(names, 0, Rf_mkChar("samples"));
    SET_STRING_ELT(names, 1, Rf_mkChar("recipe"));
    Rf_setAttrib(out, R_NamesSymbol, names);
    sb_result_free(r);
    UNPROTECT(3);
    return out;
}

SEXP r_sb_evaluate(SEXP ptr, SEXP keys, SEXP values, SEXP ids) {
    sb_dataset *ds = dataset_of(ptr);
    sb_error err;
    sb_params *p;
    sb_report *rep = NULL;
    sb_status st;
    size_t *m, n, i;
    SEXP out, names;
    if (TYPEOF(ids) != STRSXP) Rf_error("ids must be a character vector");
    n = (size_t)XLENGTH(ids);
    m = (size_t *)R_alloc(n ? n : 1, sizeof *m);
    for (i = 0; i < n; i++) {
        long ix = sb_dataset_index(ds, Rf_translateCharUTF8(STRING_ELT(ids, (R_xlen_t)i)));
        if (ix < 0) Rf_error("unknown language %s", Rf_translateCharUTF8(STRING_ELT(ids, (R_xlen_t)i)));
        m[i] = (size_t)ix;
    }
    p = params_of(keys, values, &err);
    if (!p) stop(&err);
    st = sb_evaluate(ds, p, m, n, &rep, &err);
    sb_params_free(p);
    if (st != SB_OK) stop(&err);
    out = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t)sb_report_count(rep)));
    names = PROTECT(Rf_allocVector(STRSXP, (R_xlen_t)sb_report_count(rep)));
    for (i = 0; i < sb_report_count(rep); i++) {
        REAL(out)[i] = sb_report_value(rep, i);
        SET_STRING_ELT(names, (R_xlen_t)i, Rf_mkChar(sb_report_key(rep, i)));
    }
    Rf_setAttrib(out, R_NamesSymbol, names);
    sb_report_free(rep);
    UNPROTECT(2);
    return out;
}

SEXP r_sb_great_circle_km(SEXP lat1, SEXP lon1, SEXP lat2, SEXP lon2) {
    return Rf_ScalarReal(sb_great_circle_km(Rf_asReal(lat1), Rf_asReal(lon1), Rf_asReal(lat2), Rf_asReal(lon2)));
}

SEXP r_sb_version(void) { return Rf_mkString(sb_version()); }

static const R_CallMethodDef call_methods[] = {
    {"r_sb_dataset_new", (DL_FUNC)&r_sb_dataset_new, 0},
    {"r_sb_load_languages", (DL_FUNC)&r_sb_load_languages, 2},
    {"r_sb_add_tree", (DL_FUNC)&r_sb_add_tree, 3},
    {"r_sb_add_matrix", (DL_FUNC)&r_sb_add_matrix, 3},
    {"r_sb_set_label", (DL_FUNC)&r_sb_set_label, 2},
    {"r_sb_ids", (DL_FUNC)&r_sb_ids, 1},
    {"r_sb_column", (DL_FUNC)&r_sb_column, 2},
    {"r_sb_trees", (DL_FUNC)&r_sb_trees, 1},
    {"r_sb_sample", (DL_FUNC)&r_sb_sample, 3},
    {"r_sb_evaluate", (DL_FUNC)&r_sb_evaluate, 4},
    {"r_sb_great_circle_km", (DL_FUNC)&r_sb_great_circle_km, 4},
    {"r_sb_version", (DL_FUNC)&r_sb_version, 0},
    {NULL, NULL, 0},
};

void R_init_sambasampler(DllInfo *dll);

void R_init_sambasampler(DllInfo *dll) {
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
