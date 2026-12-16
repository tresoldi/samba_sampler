# SAMBA: Sampling And Measuring Balance Across languages

SAMBA draws language samples for typology and historical linguistics, and
measures how balanced a sample is: how many genera and families it covers,
how much of the world's genealogical and geographic diversity it holds, and
where it stands among random samples drawn under the same conditions.

Version 1.0 is a new program. Its core is a C library with Python, R and
WebAssembly bindings, so the same request gives the same sample in every
language and in the browser. Its data come from
[glottogenera](https://github.com/tresoldi/glottogenera): the 7,674 languages
of Glottolog 5.3, their genera under several models (the released
Glottolog + ASJP genera, the dated global tree of Bouckaert et al., and trees
estimated from lexical distances), and flags for the languages available in
WALS, Grambank, ASJP, Lexibank and PHOIBLE.

> **Status:** in development (1.0.0.dev0). The C core, the Python package and
> the WebAssembly build (`web/`, with a JavaScript API) work and give identical
> samples; the R package (`r/`) is written but not yet checked; the web tool
> and more strategies are on the way.
> Versions up to 0.3.3, a different Python program, are tagged `v0.3.3-legacy`.

## Quick start

```python
import samba_sampler as samba

world = samba.load()                      # the bundled dataset

# one language from each of 100 genera, only languages in Grambank,
# at most three per family
r = world.sample("genus", k=100, seed=1, require="grambank", max_per_family=3)
r.ids                                     # 100 glottocodes
r.recipe                                  # everything needed to draw it again

# how balanced is it, and how does it compare to 1,000 random samples?
world.evaluate(r.ids, baseline=1000)
```

## Strategies

| strategy | what it does |
| --- | --- |
| `random` | uniform among the eligible languages (with filters and caps: constrained random) |
| `genus`, `family` | one language from each of k genera (or families), chosen at random |
| `greedy-pd` | maximizes phylogenetic diversity on a model's tree (optimal for rooted PD) |
| `maxmin` | max-min dispersion on a distance: each language as far as possible from those chosen |
| `samba` | the best of many random samples by mean pairwise distance |
| `samba-progressive` | grows the sample from random pools, adding the language farthest from those chosen |

Distances combine the patristic distance on any model's tree, great-circle
distance and user matrices, each scaled (`max`, `quantile` or `zscore`) and
weighted: `distance="tree,geo*0.5"`. Filters (`where`, `require`, `ids`,
`exclude`) and caps (`max_per_genus`, `max_per_family`) apply to every
strategy. See [docs/guide/parameters.md](docs/guide/parameters.md).

## Measures

`evaluate` reports the sample size; genera, families and macroareas covered
and their share of the universe; languages in genera or families already
represented; Faith's phylogenetic diversity, mean pairwise and mean nearest
taxon distances on the tree; mean, minimum and nearest-neighbour geographic
distances; the score on the chosen distance; and with `baseline=N` the
percentile of each among N random samples of the same size under the same
filters. See [docs/method/measures.md](docs/method/measures.md).

## R and JavaScript

```r
remotes::install_github("tresoldi/samba_sampler", subdir = "r")
library(sambasampler)
r <- samba_sample(samba_load(), "genus", k = 100, seed = 1)
```

```js
const samba = await SambaApi.Samba.create();   // web/samba.js, web/samba-api.js
await samba.loadBundle("bundle/");
samba.sample({strategy: "genus", k: 100, seed: 1});
```

## Your own data

```python
ds = samba.Dataset.from_files("languages.tsv", trees={"mine": "tree.nwk"})
ds.add_matrix("walking", open("walking.tsv").read())   # id1, id2, distance
ds.sample("maxmin", k=30, distance="matrix:walking")
```

## Building

```bash
make test          # C library (CMake) and Python package
make bundle        # rebuild data/bundle/ from glottogenera
```

The C library is C99 and has no dependencies. See
[CONTRIBUTING.md](CONTRIBUTING.md).

## Licence

The code is MIT. The bundled data keep their sources' terms (CC-BY-4.0 and,
for the PHOIBLE flags, CC-BY-SA-3.0; the Bouckaert et al. tree is
redistributed with the authors' permission): see [NOTICE](NOTICE).
