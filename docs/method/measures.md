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
| `geo_mean_km`, `geo_min_km`, `geo_mntd_km` | mean, smallest and mean nearest-neighbour great-circle distances |
| `score` | mean pairwise combined `distance`, as the dispersion strategies use it |
| `outside_universe` | sample languages outside the universe |
| `baseline`, `<measure>_percentile` | with `baseline=N`: the share of N random samples of the same size from the universe, with the same caps, that score below the sample (ties count half) |

A measure that does not apply is NaN: the tree measures when a language is
not in the tree, the geographic ones when a language has no coordinates.
For duplicates and `geo_min_km`, a low percentile is the better one.
