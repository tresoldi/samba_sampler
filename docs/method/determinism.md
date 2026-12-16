# Determinism

A recipe must give the same sample in Python, R, the browser and on any
machine. The C library therefore:

- has its own generator: xoshiro256** seeded through splitmix64; bounded
  integers by Lemire's method with rejection, so no modulo bias and no
  floating point;
- has its own sine, cosine and arcsine (ported from fdlibm), using only
  IEEE-754 operations that are correctly rounded everywhere (+, −, ×, ÷,
  square root, floor), and is compiled with `-ffp-contract=off`, so that no
  compiler fuses a multiplication and an addition;
- parses numbers itself, independently of the C locale: a decimal with up
  to 19 significant digits and up to 22 decimals is converted with one
  correctly rounded operation;
- visits languages, groups and tree nodes in fixed orders (the order of the
  dataset), and breaks ties with the generator.

`tests/golden/samples.json` holds samples drawn with fixed seeds on the
bundled data; every binding's tests reproduce them. They change only when a
change is meant to alter samples (regenerate with
`tools/regenerate_golden.py` and say so in the changelog). The C tests also
fix the bits of one great-circle distance and the first outputs of the
generator, checked against an independent implementation
(`tools/reference_rng.py`).

Platforms that evaluate double arithmetic in extended precision (x87 without
SSE2) are not supported.
