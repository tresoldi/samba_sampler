# Parameters

A request is a set of `key=value` parameters, the same in C
(`sb_params_set`), Python (keyword arguments), R and the web tool. Unknown
keys and malformed values are refused. Every parameter in effect, defaults
included, is written into the **recipe** of a result: the same recipe on the
same bundle gives the same samples on every platform.

| key | default | meaning |
| --- | --- | --- |
| `strategy` | `random` | `random`, `genus`, `family`, `greedy-pd`, `maxmin`, `samba`, `samba-progressive`, `quota`, `gm`, `dv`, `perkins`, `grid`, `weighted` ([strategies](../method/strategies.md)) |
| `k` | `0` | sample size; for `genus`, `family`, `grid` and `perkins`, 0 means as many as the groups or cells allow |
| `samples` | `1` | number of samples, drawn one after the other from the same random stream |
| `seed` | `0` | a whole number, or any text (hashed with FNV-1a) |
| `ids` | (all) | comma-separated identifiers: the universe is only these |
| `exclude` | | comma-separated identifiers taken out of the universe |
| `require` | | comma-separated columns that must hold a value other than empty or `0`, such as availability flags: `require=grambank,phoible` |
| `where` | | comma-separated clauses `column=a\|b` (the value, or one of its `;`-separated items, is a or b) or `column!=a\|b` |
| `max_per_genus`, `max_per_family` | `0` (none) | caps on languages per genus and per family |
| `genus` | `genus` | the column of genera: `genus` (the release) or `genus.<model>` |
| `family` | `family` | the column of families |
| `macroarea` | `macroarea` | the column of macroareas, for the measures |
| `tree` | `glottolog-asjp` | the tree for `greedy-pd`, `dv`, the `tree` distance and the phylogenetic measures |
| `between` | `root` | how languages of different families relate on a tree: `root` (the common root of the tree) or a number f ≥ 0 (a forest: see [strategies](../method/strategies.md#the-trees)) |
| `distance` | `tree` | comma-separated sources with optional weights: `tree`, `tree:<name>`, `geo`, `matrix:<name>`, as `tree*2,geo` |
| `scaling` | `max` | how each source is put on a common scale before weighting: `max`, `quantile`, `zscore` |
| `candidates` | `1000` | `samba`: the number of random samples compared |
| `pool` | `0.1` | `samba-progressive`: the share of remaining languages considered at each step |
| `baseline` | `0` | `evaluate`: the number of random samples for the percentiles |
| `max_uses` | `0` (none) | with several `samples`: the most samples a language may appear in (`1`: disjoint samples) |
| `stratum` | `macroarea` | `quota`: the column of strata (a language belongs to its first `;`-separated value) |
| `allocation` | `genera` | `quota`: shares in proportion to `genera`, `languages`, or `equal` |
| `quota_min` | `0` | `quota`: the least each stratum gets (or all it has) before the proportional shares |
| `cell` | `10` | `grid`, `perkins`: the cell size in degrees, 0.5 to 90 |
| `weighting` | `gsc` | `weighted`: `genus`, `family` or `gsc` (tree weights) |
| `test` | | `evaluate`: a yes/no column for Dryer's area test ([measures](../method/measures.md)) |
| `areas` | `dryer_area` | `evaluate`: the column of areas for the test |

## The universe and the eligible languages

The **universe** is the dataset after `ids`, `exclude`, `require` and
`where`. A strategy draws from the universe's languages it can use: with a
tree, those in the tree; with a distance, those with every source (a
language without coordinates cannot be drawn with `geo`); with `genus` or
`family`, those with a group. Coverage in `evaluate` is measured against the
universe.

## Scaling

- `max`: each distance divided by its largest value among the universe's
  languages with data (exact).
- `quantile`: each distance replaced by its mid-rank among 100,000 pairs
  drawn from those languages.
- `zscore`: each distance minus the mean, divided by the standard deviation,
  over the same 100,000 pairs.

The pairs are drawn with a fixed seed, so scaling does not depend on the
seed of the request.
