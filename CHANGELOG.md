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
  sources), stratified quotas (`quota`: strata from any column, shares by
  genera, languages or equal, with a minimum), equal-area spatial cells
  (`grid`), and weighted draws (`weighted`: by genus, by family, or GSC tree
  weights); within quotas, families in rotation (Miestamo et al. 2016).
- The Genus–Macroarea method (`gm`, Miestamo et al. 2016) over Dryer's six
  areas, now a bundle column (`dryer_area`), and the Diversity Value method
  (`dv`, Rijkhoff et al. 1993; Rijkhoff & Bakker 1998: 269–281), verified
  against the primary text (including Level 0 exclusion, flat-group DV 1.5,
  adapted $N_{\max}$, three-phase allocation, and Strategy c); Perkins's (1992)
  one language per family and per area (`perkins`), with grid cells for his
  cultural areas.
- Dryer's (1989, 1992) area test of a yes/no column in `evaluate` (`test`).
- Several samples with overlap control (`max_uses`).
- A web tool (`web/app/`): every strategy and parameter in a form, the
  sample on a map, its measures with percentiles, a list of languages to
  evaluate (glottocodes, ISO codes or names), the user's own languages,
  trees and matrices, exports (TSV, GeoJSON, measures, recipe), the same
  request in Python and R, a draft methods paragraph with its references,
  colours by family (those with several languages) or macroarea, and
  permalinks. It runs entirely in the browser.
- Measures: coverage of genera, families and macroareas, duplicates, PD, MPD,
  MNTD, geographic spread, distance score, MPD and score within families
  (which still discriminate when families meet at a common root), and
  percentiles against random samples under the same conditions.
- Families on a tree meet at a common root, or form a forest with a chosen
  distance between them (`between`).
- Distances: patristic on any model's tree, great-circle, user matrices;
  scaling by maximum, quantile or z-score.
- A versioned bundle built from glottogenera 1.5.0: 7,674 languages, the
  genera and trees of four models, availability flags for Glottolog, ASJP,
  WALS, Grambank, PHOIBLE and Lexibank.
- The Python package `samba_sampler` (Python ≥ 3.12, abi3 wheels), the R
  package `sambasampler`, and a WebAssembly build with a JavaScript API, all
  giving the same samples.
- Licence: MIT for the code.
