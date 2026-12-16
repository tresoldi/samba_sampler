# Conventions of the C sources

As in merkmal: C99 in strict ISO mode, no dependencies beyond the C library.

- `include/samba.h` is the entire public API; Python (`python/src/`), R and
  WebAssembly use nothing else.
- Public names are `sb_`/`SB_`; internal ones with external linkage
  `sbi_`/`SBI_`. Constructors `_new`, destructors `_free` (accepting NULL).
- A failing function returns `sb_status` and fills an optional `sb_error`.
- One module per `.c`; headers in `src/` are internal. Layers, bottom up:
  `core` (memory, text, numbers, string index), `rng`, `dmath`; `dataset`,
  `tree`, `matrix`; `params`, `request` (a request resolved against a
  dataset); `strategy`, `evaluate`; `api`.
- No floating-point result may depend on the platform: see
  [determinism](../method/determinism.md). Never call `sin`, `cos`, `exp`,
  `log` or `strtod` from the library; use `dmath` and `sbi_parse_double`.
- Warnings are those of `CMakeLists.txt`; CI builds with `SAMBA_WERROR=ON`
  under AddressSanitizer and UndefinedBehaviorSanitizer, with GCC and Clang.
