# Measures

`evaluate` takes a sample (a list of languages) and a request; the request's
filters define the universe against which coverage is measured.

| key | meaning |
| --- | --- |
| `size` | languages in the sample |
| `genera`, `families`, `macroareas` | distinct values among the sample |
| `genus_coverage`, `family_coverage`, `macroarea_coverage` | those counts over the universe's |
| `genus_duplicates`, `family_duplicates` | languages beyond the first of their genus or family |
| `pd` | Faith's phylogenetic diversity on `tree`: the summed length of the branches from the sample's languages to the root |
| `mpd` | mean pairwise patristic distance |
| `mntd` | mean distance from each language to its nearest other in the sample |
| `mpd_within` | mean patristic distance over the pairs of languages of the same family |
| `geo_mean_km`, `geo_min_km`, `geo_mntd_km` | mean, smallest and mean nearest-neighbour great-circle distances |
| `score` | mean pairwise combined `distance`, as the dispersion strategies use it |
| `score_within` | the same over the pairs of languages of the same family |
| `outside_universe` | sample languages outside the universe |
| `baseline`, `<measure>_percentile` | with `baseline=N`: the share of N random samples of the same size from the universe, with the same caps, that score below the sample (ties count half) |

With `test=<column>`, Dryer's (1989, 1992) area test of a yes/no column
(`1` has the type, `0` lacks it; other values are ignored), over the areas of
the `areas` column (by default `dryer_area`, a language's first value). In
each area, the sample's genera with a language that has the type and those
with one that lacks it are counted; a genus can count for both (Dryer 1989:
n. 3), and a language without a genus is its own.

| key | meaning |
| --- | --- |
| `dryer_yes:<area>`, `dryer_no:<area>` | genera with and without the type in each area |
| `dryer_areas` | areas with at least one counted genus |
| `dryer_conforming`, `dryer_against` | areas where genera with the type outnumber those without, and the reverse; ties are neither |
| `dryer_p` | the one-sided sign test: the probability of at least `dryer_conforming` of the untied areas conforming by chance (1/64 when all six conform) |
| `dryer_proportion` | the mean over areas of the share of genera with the type (Dryer 1992: n. 5) |

The test reads the sample as Dryer read his database: a convenience sample
counted by genus. It tests a preference for the type; for the opposite
preference, test the reversed column.

When families meet at a common root (`between=root`, the default), almost
every pair of a sample is in different families and so at the same distance,
twice the root height: `mpd` and the tree part of `score` barely vary
between samples (on the world, MPD is 2.12 to 2.14 for every strategy;
analysis/comparison). `mpd_within` and `score_within` keep only the pairs
of languages of one family, where the tree does discriminate. They are NaN
for a sample with no two languages of one family, as with one language per
family.

A measure that does not apply is NaN: the tree measures when a language is
not in the tree, the geographic ones when a language has no coordinates.
For duplicates and `geo_min_km`, a low percentile is the better one.
