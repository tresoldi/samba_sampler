# The bundle

The data SAMBA ships, built from glottogenera by `tools/build_bundle.py`
into `data/bundle/` (committed; copied into the packages at build time).

- `manifest.json`: the bundle's name (`glottogenera-<version>`, recorded in
  every recipe), the Glottolog version, the models with their thresholds,
  units and root heights, the availability flags with their sources, pinned
  versions, licences and citations, and the SHA-256 of every file.
- `languages.tsv`: one row per in-scope language of Glottolog 5.3:
  `id` (glottocode), `name`, `latitude`, `longitude`, `iso`, `family`
  (glottocode of the top-level family; isolates are their own family),
  `family_name`, `macroarea` (`;`-separated), `genus` and `genus_name` (the
  release), `genus.<model>` for every other model, `wals_genus`, and the
  flags `glottolog`, `asjp`, `wals`, `grambank`, `phoible`, `lexibank`.
- `trees/<model>.nwk`: each model's tree (see
  [strategies](../method/strategies.md#the-trees)).

A flag is 1 when the language, or one of its dialects, appears in the source
with a glottocode of Glottolog 5.3; glottocodes the source has that Glottolog
5.3 no longer knows are counted in the manifest and dropped. `asjp` is
glottogenera's usable 40-concept wordlist; `wals` is glottogenera's mapping
of WALS 2020.4 to Glottolog.

Any directory with the same three parts can be loaded with
`samba_sampler.load(path)`; a user dataset needs only a language table whose
first column is the identifier.
