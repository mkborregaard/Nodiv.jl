# Grouping nodes by SOS pattern

```@contents
Pages = ["grouping.md"]
```

Different nodes may split along the same geographic line, for instance where
several lineages diverged across the same barrier. Their SOS maps are then
alike. Nodiv compares the SOS maps of a set of nodes, and orders and groups
the nodes by how alike they are, all from a cached result.

The examples on this page use the flycatcher analysis of the
[Quick start](../tutorial.md). As it has only three nodes above the default
threshold, we take the nodes with RMS-SOS above 1.2:

```@setup grouping
using Nodiv, SpatialEcology, Phylo, Plots, CSV, DataFrames, Random
ENV["GKSwstype"] = "nul"
datadir = pkgdir(SpatialEcology, "docs", "data")
phylocom = CSV.read(joinpath(datadir, "tyrann_phylocom.tsv"), DataFrame)
phylocom.Plot = string.(phylocom.Plot)
coords = CSV.read(joinpath(datadir, "tyrann_coords.tsv"), DataFrame)
coords.cell = string.(coords.cell)
tyrants = Assemblage(phylocom, coords)
tree = open(parsenewick, joinpath(datadir, "tyrannid_tree.tre"))
prune_to_shared!(tree, tyrants)
sort!(tree)
res = node_metrics(tyrants, tree; nsims = 99, rng = Xoshiro(1))
```

```@example grouping
nodes = divergent_nodes(res; threshold = 1.2)
```

## Distances between SOS maps

`sos_distances` returns the matrix of pairwise distances between the SOS maps
of the nodes. The distance is `sqrt(1 - r^2)`, with `r` the correlation of
the two maps over the cells where both have an SOS. This is the sine of the
angle between the two maps. It depends on `r` only through `|r|`, so a map
and its mirror image count as the same pattern, as which descendant of a node
is "first" is arbitrary. It runs from 0 (`|r| = 1`) to 1 (no correlation), and
`sos_similarity` turns it back into `|r|`.

```@example grouping
D = sos_distances(res, nodes; minoverlap = 8)
round.(sos_similarity.(D); digits = 2)
```

Pairs that share fewer than `minoverlap` cells with an SOS get distance 1,
rather than a correlation from a handful of cells. Choose it for the space
you analyse: about 5-10 cells suits a geographic grid of thousands of cells,
and a lower value an environmental space of tens of bins.

The keywords give three alternatives:

- `method = :spearman` uses the rank correlation, which is robust if the SOS
  values are heavy-tailed, as they tend to be at strongly divergent nodes.
- `method = :cosine` compares the maps over the union of their cells rather
  than the cells they share, counting a cell where a map has no SOS as 0. Two
  clades that agree where they overlap, but each have much of their
  divergence outside the overlap, are then not similar. The similarity is
  `|cos|` instead of `|r|`, and needs no `minoverlap`.
- `overlapweight = true` multiplies the similarity by the Sørensen overlap of
  the two clades' ranges, so a high correlation over a small shared range
  does not count as full similarity. It needs the assemblage and tree to work
  out the ranges: `sos_distances(res, nodes; overlapweight = true,
  assemblage = tyrants, tree = tree)`.

## Ordination

`sos_ordination` is a classical multidimensional scaling of the nodes by their
SOS distances. The eigenvalues show how much of the structure the first axes
capture:

```@example grouping
o = sos_ordination(D, nodes; maxoutdim = 5)
o.eigenvalues
```

```@example grouping
scatter(o.coords[1, :], o.coords[2, :]; series_annotations = text.(o.nodes, 7, :bottom),
    xlab = "MDS 1", ylab = "MDS 2", legend = false)
```

Where the nodes are mostly unrelated in SOS pattern, the distances are all
near 1 and the points form a ring. That is a finding, not a failure of the
method.

## Clusters

`sos_clusters` clusters the nodes hierarchically and cuts the tree where the
similarity falls below `simcut`. Complete linkage, the default, puts nodes in
a cluster only if every pair in it is similar, so it does not chain marginal
pairs together:

```@example grouping
clusters = sos_clusters(D, nodes; simcut = 0.7)
```

The clusters of more than one node are the co-patterned groups; the rest are
nodes with an SOS pattern of their own. Few groups against a background of
single nodes is a result: the divergent nodes are then largely idiosyncratic
in where they diverge. `sos_cluster_sizes` counts them:

```@example grouping
sos_cluster_sizes(clusters)
```

## Communities

`sos_similarity_communities` is a check on the clusters. It links every pair
of nodes whose similarity is at least `simthresh`, and finds the communities
of that graph that maximize its modularity:

```@example grouping
sos_similarity_communities(D, nodes; simthresh = 0.7)
```

Unlike complete linkage, a community need not have every pair linked, so the
two can differ. Groups found by both are the most robust.

## API

```@docs
sos_distances
sos_similarity
sos_ordination
SOSOrdination
sos_clusters
SOSClusters
sos_cluster_sizes
sos_similarity_communities
SOSCommunities
```
