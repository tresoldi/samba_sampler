# Working on SAMBA

## Layout

| Path | What it is |
| --- | --- |
| `include/samba.h` | the public C API, the only header bindings use |
| `src/` | the C library (see [docs/development/style.md](docs/development/style.md)) |
| `tests/c/` | C tests (CMake/CTest) |
| `tests/golden/` | samples every binding must reproduce |
| `python/` | the Python package `samba_sampler` and its extension (`python/src/`) |
| `r/` | the R package `sambasampler`; its C core, bundle and golden samples are copies (`make r-sync`) |
| `web/` | the WebAssembly adapter, its committed build (`make wasm`) and the JavaScript API |
| `data/bundle/` | the runtime data, built by `tools/build_bundle.py`; committed |
| `tools/` | the bundle builder, the golden samples, the reference generator |
| `docs/` | guides (`guide/`), method (`method/`), development |

## Checks

```bash
uv venv -p 3.12 .venv
make test        # C tests and Python tests
make sanitize    # C tests under ASan and UBSan
make lint
```

Run the full suite before pushing.

## Rules

- Every computation is in C; bindings only load data and translate parameters.
- Results must not depend on the platform (docs/method/determinism.md).
  A change that alters samples regenerates `tests/golden/samples.json`
  (`make golden`) and says so in CHANGELOG.md.
- After changing `src/`, `include/` or the bundle: `make wasm` (Emscripten) and
  `make r-sync`, and commit the results; the Python tests fail on stale copies.
  R is not available on devbox: the R package is checked with `R CMD check r`
  on a machine with R.
- The bundle is rebuilt with `make bundle` from a glottogenera checkout and
  committed with the code that needs it.
