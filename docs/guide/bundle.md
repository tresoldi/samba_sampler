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
  release), `dryer_area`, `genus.<model>` for every other model,
  `wals_genus`, and the flags `glottolog`, `asjp`, `wals`, `grambank`,
  `phoible`, `lexibank`.
- `trees/<model>.nwk`: each model's tree (see
  [strategies](../method/strategies.md#the-trees)).

A flag is 1 when the language, or one of its dialects, appears in the source
with a glottocode of Glottolog 5.3; glottocodes the source has that Glottolog
5.3 no longer knows are counted in the manifest and dropped. `asjp` is
glottogenera's usable 40-concept wordlist; `wals` is glottogenera's mapping
of WALS 2020.4 to Glottolog.

`dryer_area` is one of the six areas of Dryer (1992: 83), derived from the
first Glottolog macroarea and the family, following his key:

| area | languages |
| --- | --- |
| Africa | macroarea Africa, and all of Afro-Asiatic ("Africa includes Semitic languages of southwest Asia") |
| Eurasia | macroarea Eurasia, except the families below; Munda stays here (Miestamo et al. 2016: 240) |
| Southeast Asia & Oceania | Sino-Tibetan, Tai-Kadai, Austroasiatic except Munda, Hmong-Mien, and all of Austronesian, wherever spoken |
| Australia-New Guinea | macroareas Australia and Papunesia, except Austronesian |
| North America | macroarea North America, except the families below |
| South America | macroarea South America, and Chibchan, Misumalpan, Lencan, Jicaquean and Xincan of Central America |

Two choices are ours, not Dryer's: Hmong-Mien, which his key does not name,
goes with Southeast Asia; and since Glottolog puts Central America in North
America, his line "roughly in Honduras", with Mayan and Aztecan to the north,
is drawn by naming the Central American families. Families split by an area
line in his key are otherwise kept whole.

Any directory with the same three parts can be loaded with
`samba_sampler.load(path)`; a user dataset needs only a language table whose
first column is the identifier.
