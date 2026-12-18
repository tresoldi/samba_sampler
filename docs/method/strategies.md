# Strategies

All strategies draw from the eligible languages (see
[parameters](../guide/parameters.md)), respect the caps `max_per_genus` and
`max_per_family`, and fail with *infeasible request* when fewer than `k`
languages can be drawn. They read the random generator in a fixed order.

**random.** A uniform sample of k languages (partial Fisher-Yates). With caps,
the eligible languages are shuffled and taken in order, skipping any that
would exceed a cap. Filters and caps together give *constrained random*
sampling.

**genus, family.** The groups with eligible languages are shuffled; a uniform
random member of each is taken, in that order, until k (or every group, when
k is 0). The genus column can be the release's or another model's. This is
the classic genus sample (Dryer 1989), with genera defined by glottogenera.

**greedy-pd.** Starting from the root, each step adds the language whose path
to the part of the tree already covered is longest, which maximizes Faith's
(1992) rooted phylogenetic diversity; for rooted PD the greedy choice is
optimal at every k (Steel 2005; Pardi & Goldman 2005). Ties are broken at
random.

**maxmin.** Max-min dispersion by farthest-point insertion (Gonzalez 1985):
a random first language, then each step the language whose nearest chosen
language is farthest, on the combined `distance`. Ties are broken at random.

**samba.** The `candidates` random samples (with the filters and caps) are
compared by their mean pairwise combined distance; the first best is kept.

**samba-progressive.** A random first language; at each step a random pool
of the remaining languages (`pool` of them, at least one) is drawn, and the
one with the largest summed distance to the languages already chosen is
added. With `pool=1` this is greedy max-sum dispersion.

**quota.** Stratified sampling. The strata are the values of the `stratum`
column (by default the macroarea; a language with several, such as
`Eurasia;Africa`, belongs to its first). The sample size is shared among the
strata in two steps: first each stratum gets `quota_min` (or all its eligible
languages, if fewer); then the rest is shared in proportion to the
`allocation`: the number of genera among a stratum's eligible languages
(`genera`, a language without a genus counting as one), the number of
eligible languages (`languages`), or equally (`equal`). Shares are rounded by
largest remainders (Hamilton's method), ties broken at random, and a stratum
never gets more than it holds; any excess goes round again to the strata
with room. Within a stratum, genera are taken in random order with a random
member of each; only when the stratum's share exceeds its genera are the
remaining languages drawn at random. As in Miestamo, Bakker & Arppe
(2016: 257), the genera are drawn with families in rotation: a family that
has given a language is unavailable until every family of the stratum has,
when a new round starts. `stratum=family` with `allocation=equal` spreads a
sample over families as evenly as possible; `stratum=family` with
`allocation=genera` is Bell's (1978) allocation, shares proportional to the
genera of each stock.

**gm.** The Genus–Macroarea method's *primary sample* (Miestamo 2005;
Miestamo, Bakker & Arppe 2016: 256–258): `quota` over Dryer's (1992) six
areas (the bundle's `dryer_area`; see [the bundle](../guide/bundle.md)) with
shares in proportion to genera. The paper's genera are WALS's: use
`genus=wals_genus` (and `require=wals`) to follow it, or the default, the
genera of glottogenera. The paper rounds each area's share separately, so
its Table 2 does not always sum to n (49 for n = 50); here the shares are
rounded by largest remainders and always sum to n. They equal the table's
wherever its row sums to n, and differ by one language in one area
elsewhere (tested in `python/tests/test_samba.py`). Beyond one language per
genus, the paper adds second languages from genera spread over families;
here the rest of an area's share is drawn at random from its languages. The
paper's computerised variant (2016: 264), which reduces a genus sample, is
not implemented.

**dv.** The Diversity Value method (Rijkhoff et al. 1993; Rijkhoff & Bakker
1998: 269–281). On `tree` pruned to the eligible languages, the top node of a
group is level 0 (excluded) and terminal languages are ignored; the
intermediate non-terminal levels strictly below it are $x = 1 \dots L$, with
preterminal non-terminal lineages extended downward so that $N_x$ (the width
at level $x$) never decreases (Rijkhoff & Bakker 1998: Fig. 1). With
$N_{\max}$ the largest $L$ among the sibling groups under the current mother
node, the contribution of each level is

  C_1 = N_1,   C_x = C_{x−1} + (N_x − N_{x−1}) · (N_max − x + 1) / N_max

and $\text{DV} = \frac{1}{L}\sum_{x=1}^{L} C_x$ (Rijkhoff & Bakker 1998: 271,
Formula 1). Following Rijkhoff & Bakker (1998: 271, 277–278), an isolate (one
language) receives $\text{DV} = 1.0$, and a flat group with more than one
language and no intermediate non-terminal levels ($L = 0$) receives
$\text{DV} = 1.5$. The sample is assigned recursively top-down from the root
with $N_{\max}$ adapted at every level to the children of the current node
(pp. 273–275): if a node's share $q$ is less than its number of children, $q$
children are drawn without replacement with probability proportional to their
DV, one language from each (Strategy c, pp. 276–277, 281); if $q$ equals the
number of children, each gets one; if $q$ exceeds the number of children,
shares are assigned in three phases (pp. 271–273, Table 6): Phase 1 gives one
language to every child with $\text{DV} < S_{\text{DV}}/q$ (or capacity 1),
Phase 2 rounds $(q - n_1) \cdot \text{DV}/S_{\text{DV}}$ for the rest, and
Phase 3 pads or trims by largest/smallest remainder (ties broken at random).
A language a cap keeps out is replaced at random. DV uses only the topology:
on the Glottolog-based trees, the classification.

**grid.** Spatial strata. The globe is cut into bands of `cell` degrees of
latitude, and each band into as many cells as keep them about `cell` degrees
wide at the band's centre, so cells have roughly equal area. One random
language is drawn from each occupied cell, cells in random order, until k
(or every occupied cell, when k is 0). Languages without coordinates are not
eligible.

**weighted.** Languages are drawn one at a time without replacement, each
with probability proportional to a weight: `genus` (1 over the number of
eligible languages of its genus, so every genus is equally likely), `family`
(the same for families), or `gsc` (the default), the tree weights of
Gerstein, Sonnhammer & Chothia (1994) on the tree pruned to the eligible
languages: from the tips up, the branch above each node is shared among the
tips below it in proportion to their weights so far (equally while these are
all zero), a tip starting with its own branch. The weights honour `between`.
On trees with long polytomies, as the ones derived from Glottolog are, GSC
weights are close to uniform; they matter on resolved trees such as
`bouckaert2025`.

**perkins.** After Perkins (1980, 1992), as described by Bybee (1985: 25)
and Dryer (1989: 261): no two languages from the same family and no two from
the same area. Perkins's areas were cultural (Kenny 1974, after Murdock),
which the bundle does not have; here they are the cells of the `grid`
strategy, of `cell` degrees. The eligible languages are taken in random order,
each kept if its family and its cell are still free, until k or as many as
can be: about 48 languages with 20-degree cells, 96 with 10, 160 with 5.
Perkins drew 50 languages from about as many cultural areas.

## Several samples

`samples` draws that many samples one after the other from the same random
stream. With `max_uses` greater than 0, a language that has appeared in that
many samples is no longer eligible for the next ones: `max_uses=1` gives
disjoint samples, for replication or for training and test sets. Scaling is
computed once, on the universe, so every sample is measured on the same
scale.

## The trees

Each model's tree comes from glottogenera, projected onto the same 7,674
languages. A node's height is the largest model value at or below it (the
divergence δ for the release and the trees estimated from ASJP, thousands of
years for the dated tree), so that heights never decrease towards the root.
Nodes that join Glottolog families are dropped, and the families meet at a
common root 5% above the largest height. Families missing from a model's
tree enter through Glottolog with no measured values: their languages are at
distance 0 from one another and at the root height from every other family.

With the common root (`between=root`, the default) a language from a family
not yet in the sample always adds the most phylogenetic diversity, so
`greedy-pd` and `maxmin` on a tree take one language per family before a
second from any family. `between=f` treats the families as a forest instead:
languages of different families are f × 2H apart (H, the height of the
deepest language), and a family's crown branch counts f × H towards PD
instead of its length to the root. With f = 0 only diversity within families
counts; as f grows, new families are preferred again. On the release tree,
greedy PD with k = 100 covers 100 families with the common root, 98 with
f = 0.2 and 9 with f = 0.
