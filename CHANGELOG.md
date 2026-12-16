# Changelog

## 1.0.0 — unreleased

A new program under the old name: SAMBA, *Sampling And Measuring Balance
Across languages*. The Python package 0.3.x (tag `v0.3.3-legacy`, GPL-3.0)
is superseded; its API is not kept (see docs/guide/migration.md).

- A C99 core (`include/samba.h`) with bit-identical results on every
  platform: own random generator, trigonometry and number parsing.
- Strategies: random and constrained random (filters, caps), one per genus or
  family, greedy phylogenetic diversity, max-min dispersion, SAMBA standard
  and progressive (redefined: mean over pairs, scaled and weighted distance
  sources).
- Measures: coverage of genera, families and macroareas, duplicates, PD, MPD,
  MNTD, geographic spread, distance score, and percentiles against random
  samples under the same conditions.
- Families on a tree meet at a common root, or form a forest with a chosen
  distance between them (`between`).
- Distances: patristic on any model's tree, great-circle, user matrices;
  scaling by maximum, quantile or z-score.
- A versioned bundle built from glottogenera 1.5.0: 7,674 languages, the
  genera and trees of four models, availability flags for Glottolog, ASJP,
  WALS, Grambank, PHOIBLE and Lexibank.
- The Python package `samba_sampler` (Python ≥ 3.12, abi3 wheels).
- Licence: MIT for the code.
