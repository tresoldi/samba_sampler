/*
 * The CPython extension samba_sampler._native: a thin layer over samba.h,
 * under the limited API (abi3, Python >= 3.12). The Python package builds
 * the friendly interface on top of it.
 */
#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include <math.h>
#include <string.h>

#include "samba.h"

static PyObject *SambaError; /* samba_sampler.SambaError, set by the package */

static PyObject *raise(const sb_error *err) {
    PyObject *exc = SambaError ? SambaError : PyExc_ValueError;
    PyObject *args = Py_BuildValue("(ss)", err->message, sb_status_string(err->status));
    if (args) {
        PyErr_SetObject(exc, args);
        Py_DECREF(args);
    }
    return NULL;
}

/* A UTF-8 view of a str or bytes argument, refusing embedded NULs where the C side expects strings. */
static int text_of(PyObject *obj, const char **s, Py_ssize_t *n, PyObject **keep) {
    *keep = NULL;
    if (PyUnicode_Check(obj)) {
        *keep = PyUnicode_AsUTF8String(obj);
        if (!*keep) return -1;
        obj = *keep;
    }
    if (!PyBytes_Check(obj)) {
        PyErr_SetString(PyExc_TypeError, "expected str or bytes");
        return -1;
    }
    if (PyBytes_AsStringAndSize(obj, (char **)s, n) < 0) return -1;
    return 0;
}

/* ------------------------------------------------------------------ Dataset */

typedef struct {
    PyObject_HEAD
    sb_dataset *ds;
} DatasetObject;

static PyObject *Dataset_new(PyTypeObject *type, PyObject *args, PyObject *kw) {
    DatasetObject *self;
    allocfunc alloc = (allocfunc)PyType_GetSlot(type, Py_tp_alloc);
    (void)args;
    (void)kw;
    self = (DatasetObject *)alloc(type, 0);
    if (!self) return NULL;
    self->ds = sb_dataset_new();
    if (!self->ds) {
        Py_DECREF(self);
        return PyErr_NoMemory();
    }
    return (PyObject *)self;
}

static void Dataset_dealloc(PyObject *obj) {
    DatasetObject *self = (DatasetObject *)obj;
    PyTypeObject *type = Py_TYPE(obj);
    freefunc tp_free = (freefunc)PyType_GetSlot(type, Py_tp_free);
    sb_dataset_free(self->ds);
    tp_free(obj);
    Py_DECREF(type);
}

static PyObject *Dataset_load_languages(PyObject *obj, PyObject *arg) {
    DatasetObject *self = (DatasetObject *)obj;
    const char *s;
    Py_ssize_t n;
    PyObject *keep;
    sb_error err;
    sb_status st;
    if (text_of(arg, &s, &n, &keep) < 0) return NULL;
    st = sb_dataset_load_languages(self->ds, s, (size_t)n, &err);
    Py_XDECREF(keep);
    if (st != SB_OK) return raise(&err);
    Py_RETURN_NONE;
}

static PyObject *add_named(DatasetObject *self, PyObject *args, int matrix) {
    const char *name, *s;
    Py_ssize_t n;
    PyObject *text, *keep;
    sb_error err;
    sb_status st;
    if (!PyArg_ParseTuple(args, "sO", &name, &text)) return NULL;
    if (text_of(text, &s, &n, &keep) < 0) return NULL;
    st = matrix ? sb_dataset_add_matrix(self->ds, name, s, (size_t)n, &err)
                : sb_dataset_add_tree(self->ds, name, s, (size_t)n, &err);
    Py_XDECREF(keep);
    if (st != SB_OK) return raise(&err);
    Py_RETURN_NONE;
}

static PyObject *Dataset_add_tree(PyObject *obj, PyObject *args) { return add_named((DatasetObject *)obj, args, 0); }
static PyObject *Dataset_add_matrix(PyObject *obj, PyObject *args) { return add_named((DatasetObject *)obj, args, 1); }

static PyObject *Dataset_set_label(PyObject *obj, PyObject *args) {
    const char *label;
    sb_error err;
    if (!PyArg_ParseTuple(args, "s", &label)) return NULL;
    if (sb_dataset_set_label(((DatasetObject *)obj)->ds, label, &err) != SB_OK) return raise(&err);
    Py_RETURN_NONE;
}

static PyObject *Dataset_ids(PyObject *obj, PyObject *unused) {
    sb_dataset *ds = ((DatasetObject *)obj)->ds;
    size_t n = sb_dataset_size(ds), i;
    PyObject *list = PyList_New((Py_ssize_t)n);
    (void)unused;
    if (!list) return NULL;
    for (i = 0; i < n; i++) {
        PyObject *s = PyUnicode_FromString(sb_dataset_id(ds, i));
        if (!s) {
            Py_DECREF(list);
            return NULL;
        }
        PyList_SetItem(list, (Py_ssize_t)i, s);
    }
    return list;
}

static PyObject *Dataset_column(PyObject *obj, PyObject *args) {
    sb_dataset *ds = ((DatasetObject *)obj)->ds;
    const char *column;
    size_t n = sb_dataset_size(ds), i;
    PyObject *list;
    if (!PyArg_ParseTuple(args, "s", &column)) return NULL;
    if (n && !sb_dataset_attribute(ds, 0, column)) {
        PyErr_Format(PyExc_KeyError, "no column %s", column);
        return NULL;
    }
    list = PyList_New((Py_ssize_t)n);
    if (!list) return NULL;
    for (i = 0; i < n; i++) {
        PyObject *s = PyUnicode_FromString(sb_dataset_attribute(ds, i, column));
        if (!s) {
            Py_DECREF(list);
            return NULL;
        }
        PyList_SetItem(list, (Py_ssize_t)i, s);
    }
    return list;
}

static PyObject *Dataset_trees(PyObject *obj, PyObject *unused) {
    sb_dataset *ds = ((DatasetObject *)obj)->ds;
    size_t n = sb_dataset_tree_count(ds), i;
    PyObject *list = PyList_New((Py_ssize_t)n);
    (void)unused;
    if (!list) return NULL;
    for (i = 0; i < n; i++) {
        PyObject *s = PyUnicode_FromString(sb_dataset_tree_name(ds, i));
        if (!s) {
            Py_DECREF(list);
            return NULL;
        }
        PyList_SetItem(list, (Py_ssize_t)i, s);
    }
    return list;
}

static Py_ssize_t Dataset_len(PyObject *obj) { return (Py_ssize_t)sb_dataset_size(((DatasetObject *)obj)->ds); }

static PyMethodDef Dataset_methods[] = {
    {"load_languages", Dataset_load_languages, METH_O, "Load the language table (TSV)."},
    {"add_tree", Dataset_add_tree, METH_VARARGS, "add_tree(name, newick)"},
    {"add_matrix", Dataset_add_matrix, METH_VARARGS, "add_matrix(name, tsv)"},
    {"set_label", Dataset_set_label, METH_VARARGS, "set_label(label)"},
    {"ids", Dataset_ids, METH_NOARGS, "The language identifiers, in order."},
    {"column", Dataset_column, METH_VARARGS, "column(name): the values of an attribute column."},
    {"trees", Dataset_trees, METH_NOARGS, "The names of the trees."},
    {NULL, NULL, 0, NULL},
};

static PyType_Slot Dataset_slots[] = {
    {Py_tp_new, Dataset_new},
    {Py_tp_dealloc, Dataset_dealloc},
    {Py_tp_methods, Dataset_methods},
    {Py_sq_length, Dataset_len},
    {Py_tp_doc, "A SAMBA dataset (the C object)."},
    {0, NULL},
};

static PyType_Spec Dataset_spec = {"samba_sampler._native.Dataset", sizeof(DatasetObject), 0, Py_TPFLAGS_DEFAULT,
                                   Dataset_slots};

static PyTypeObject *DatasetType;

/* ------------------------------------------------------------------ functions */

static sb_dataset *dataset_arg(PyObject *obj) {
    if (!PyObject_TypeCheck(obj, DatasetType)) {
        PyErr_SetString(PyExc_TypeError, "expected a Dataset");
        return NULL;
    }
    return ((DatasetObject *)obj)->ds;
}

/* Parameters from a dict of str to str. */
static sb_params *params_arg(PyObject *dict) {
    sb_params *p;
    PyObject *key, *value;
    Py_ssize_t pos = 0;
    if (!PyDict_Check(dict)) {
        PyErr_SetString(PyExc_TypeError, "parameters must be a dict of str");
        return NULL;
    }
    p = sb_params_new();
    if (!p) {
        PyErr_NoMemory();
        return NULL;
    }
    while (PyDict_Next(dict, &pos, &key, &value)) {
        PyObject *kb, *vb;
        const char *k, *v;
        Py_ssize_t kn, vn;
        sb_error err;
        if (!PyUnicode_Check(key) || !PyUnicode_Check(value)) {
            PyErr_SetString(PyExc_TypeError, "parameters must be a dict of str");
            sb_params_free(p);
            return NULL;
        }
        kb = PyUnicode_AsUTF8String(key);
        vb = PyUnicode_AsUTF8String(value);
        if (!kb || !vb || PyBytes_AsStringAndSize(kb, (char **)&k, &kn) < 0 ||
            PyBytes_AsStringAndSize(vb, (char **)&v, &vn) < 0) {
            Py_XDECREF(kb);
            Py_XDECREF(vb);
            sb_params_free(p);
            return NULL;
        }
        if ((size_t)kn != strlen(k) || (size_t)vn != strlen(v)) {
            Py_DECREF(kb);
            Py_DECREF(vb);
            sb_params_free(p);
            PyErr_SetString(PyExc_ValueError, "a parameter holds a NUL character");
            return NULL;
        }
        if (sb_params_set(p, k, v, &err) != SB_OK) {
            Py_DECREF(kb);
            Py_DECREF(vb);
            sb_params_free(p);
            raise(&err);
            return NULL;
        }
        Py_DECREF(kb);
        Py_DECREF(vb);
    }
    return p;
}

static PyObject *py_sample(PyObject *module, PyObject *args) {
    PyObject *dsobj, *dict, *samples, *out;
    sb_dataset *ds;
    sb_params *p;
    sb_result *r = NULL;
    sb_error err;
    sb_status st;
    size_t s;
    (void)module;
    if (!PyArg_ParseTuple(args, "OO", &dsobj, &dict)) return NULL;
    if (!(ds = dataset_arg(dsobj))) return NULL;
    if (!(p = params_arg(dict))) return NULL;
    Py_BEGIN_ALLOW_THREADS
    st = sb_sample(ds, p, &r, &err);
    Py_END_ALLOW_THREADS
    sb_params_free(p);
    if (st != SB_OK) return raise(&err);
    samples = PyList_New((Py_ssize_t)sb_result_count(r));
    if (!samples) {
        sb_result_free(r);
        return NULL;
    }
    for (s = 0; s < sb_result_count(r); s++) {
        size_t n = sb_result_size(r, s), i;
        const size_t *m = sb_result_members(r, s);
        PyObject *one = PyList_New((Py_ssize_t)n);
        if (!one) goto fail;
        for (i = 0; i < n; i++) {
            PyObject *x = PyLong_FromSize_t(m[i]);
            if (!x) {
                Py_DECREF(one);
                goto fail;
            }
            PyList_SetItem(one, (Py_ssize_t)i, x);
        }
        PyList_SetItem(samples, (Py_ssize_t)s, one);
    }
    out = Py_BuildValue("(Ns)", samples, sb_result_recipe(r));
    sb_result_free(r);
    return out;
fail:
    Py_DECREF(samples);
    sb_result_free(r);
    return NULL;
}

static PyObject *py_evaluate(PyObject *module, PyObject *args) {
    PyObject *dsobj, *dict, *members, *out;
    sb_dataset *ds;
    sb_params *p;
    sb_report *rep = NULL;
    sb_error err;
    sb_status st;
    size_t *m, n, i;
    (void)module;
    if (!PyArg_ParseTuple(args, "OOO", &dsobj, &dict, &members)) return NULL;
    if (!(ds = dataset_arg(dsobj))) return NULL;
    if (!PyList_Check(members)) {
        PyErr_SetString(PyExc_TypeError, "members must be a list of indexes");
        return NULL;
    }
    n = (size_t)PyList_Size(members);
    m = PyMem_Malloc((n ? n : 1) * sizeof *m);
    if (!m) return PyErr_NoMemory();
    for (i = 0; i < n; i++) {
        m[i] = PyLong_AsSize_t(PyList_GetItem(members, (Py_ssize_t)i));
        if (m[i] == (size_t)-1 && PyErr_Occurred()) {
            PyMem_Free(m);
            return NULL;
        }
    }
    if (!(p = params_arg(dict))) {
        PyMem_Free(m);
        return NULL;
    }
    Py_BEGIN_ALLOW_THREADS
    st = sb_evaluate(ds, p, m, n, &rep, &err);
    Py_END_ALLOW_THREADS
    sb_params_free(p);
    PyMem_Free(m);
    if (st != SB_OK) return raise(&err);
    out = PyDict_New();
    for (i = 0; out && i < sb_report_count(rep); i++) {
        PyObject *v = PyFloat_FromDouble(sb_report_value(rep, i));
        if (!v || PyDict_SetItemString(out, sb_report_key(rep, i), v) < 0) {
            Py_XDECREF(v);
            Py_CLEAR(out);
            break;
        }
        Py_DECREF(v);
    }
    sb_report_free(rep);
    return out;
}

static PyObject *py_great_circle_km(PyObject *module, PyObject *args) {
    double a, b, c, d;
    (void)module;
    if (!PyArg_ParseTuple(args, "dddd", &a, &b, &c, &d)) return NULL;
    return PyFloat_FromDouble(sb_great_circle_km(a, b, c, d));
}

static PyObject *py_random_stream(PyObject *module, PyObject *args) {
    unsigned long long seed;
    Py_ssize_t n, i;
    uint64_t *buf;
    PyObject *list;
    (void)module;
    if (!PyArg_ParseTuple(args, "Kn", &seed, &n)) return NULL;
    if (n < 0 || n > 1000000) {
        PyErr_SetString(PyExc_ValueError, "n out of range");
        return NULL;
    }
    buf = PyMem_Malloc((size_t)(n ? n : 1) * sizeof *buf);
    if (!buf) return PyErr_NoMemory();
    sb_random_stream((uint64_t)seed, buf, (size_t)n);
    list = PyList_New(n);
    for (i = 0; list && i < n; i++) {
        PyObject *x = PyLong_FromUnsignedLongLong(buf[i]);
        if (!x) {
            Py_CLEAR(list);
            break;
        }
        PyList_SetItem(list, i, x);
    }
    PyMem_Free(buf);
    return list;
}

static PyObject *py_set_error(PyObject *module, PyObject *exc) {
    (void)module;
    PyObject *old = SambaError;
    Py_XINCREF(exc);
    SambaError = exc;
    Py_XDECREF(old);
    Py_RETURN_NONE;
}

static PyObject *py_version(PyObject *module, PyObject *unused) {
    (void)module;
    (void)unused;
    return PyUnicode_FromString(sb_version());
}

static PyMethodDef module_methods[] = {
    {"sample", py_sample, METH_VARARGS, "sample(dataset, params) -> (samples, recipe)"},
    {"evaluate", py_evaluate, METH_VARARGS, "evaluate(dataset, params, members) -> dict"},
    {"great_circle_km", py_great_circle_km, METH_VARARGS, "great_circle_km(lat1, lon1, lat2, lon2)"},
    {"random_stream", py_random_stream, METH_VARARGS, "random_stream(seed, n): the generator's first outputs"},
    {"_set_error", py_set_error, METH_O, "Sets the exception class raised on failures."},
    {"version", py_version, METH_NOARGS, "The version of the C library."},
    {NULL, NULL, 0, NULL},
};

static struct PyModuleDef module_def = {PyModuleDef_HEAD_INIT, "_native", "SAMBA's C core.", -1, module_methods,
                                        NULL, NULL, NULL, NULL};

PyMODINIT_FUNC PyInit__native(void) {
    PyObject *m = PyModule_Create(&module_def);
    if (!m) return NULL;
    DatasetType = (PyTypeObject *)PyType_FromSpec(&Dataset_spec);
    if (!DatasetType || PyModule_AddObject(m, "Dataset", (PyObject *)DatasetType) < 0) {
        Py_XDECREF((PyObject *)DatasetType);
        Py_DECREF(m);
        return NULL;
    }
    Py_INCREF((PyObject *)DatasetType);
    return m;
}
