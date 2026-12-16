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
