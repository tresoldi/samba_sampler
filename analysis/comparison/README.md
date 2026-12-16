# Strategies compared

The core comparison for the SAMBA paper: every strategy at k = 50, 100 and
200, 20 samples each, measured on a tree and great-circle distance, with
percentiles against 200 random samples from the same languages. Three
settings:

- `world`: the release tree (`glottolog-asjp`), all 7,674 languages;
- `bouckaert2025`: the dated tree and its genera, all languages (robustness
  to the tree and the genus model);
- `grambank`: the release tree, only the languages in Grambank (robustness
  to a realistic universe: the languages with grammatical data).

    python analysis/comparison/compare.py --setting world

writes `results-<setting>.tsv` (one row per sample: k, strategy, seed, size,
every measure and its percentile) and `summary-<setting>.md` (means ±
standard deviations, and mean percentiles). The run is deterministic; rerun
every setting after any change to the strategies, the measures or the
bundle and commit the files. Each setting takes a few minutes on one core.

Notes for reading the tables:

- `MPD within` and `score within` are undefined for one language per family
  (–). They are not a quality ranking on their own: they mix families of
  very different depths, so a strategy whose duplicates fall in small,
  shallow families (`weighted-family`) scores low.
- On `bouckaert2025`, Atlantic-Congo is not one clade: it reaches the root
  as four separate subtrees. Tree strategies there take up to four
  Atlantic-Congo languages, at the full root distance (26.7 ky), and cover
  slightly fewer Glottolog families.
