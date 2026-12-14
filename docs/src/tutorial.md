# Getting started

Nodiv asks one question of every node in a phylogeny: are the two clades that
descend from it distributed differently, more than a random assignment of the
parent clade's species would give? The nodes where the answer is yes mark
splits with geographic consequences, such as vicariance or a shift into a new
biome.

In this tutorial we analyse the New World flycatchers (Tyrannidae), one of the
datasets of [Borregaard et al. (2014)](https://doi.org/10.1111/2041-210X.12283).
The species occurrences are on a grid of 1 x 1 degree cells across the
Americas.

## Loading the data

First, let's load the relevant libraries

```@example tutorial
using Nodiv, SpatialEcology, Phylo, Plots, CSV, DataFrames, Random
ENV["GKSwstype"] = "nul" # hide
nothing # hide
```

The flycatcher data are distributed with SpatialEcology. The occurrences are
in phylocom format, a long table with one row for every occurrence of a
species in a site:

```@example tutorial
datadir = pkgdir(SpatialEcology, "docs", "data")
phylocom = CSV.read(joinpath(datadir, "tyrann_phylocom.tsv"), DataFrame)
first(phylocom, 4)
```

and the coordinates of the grid cells are in a second table

```@example tutorial
coords = CSV.read(joinpath(datadir, "tyrann_coords.tsv"), DataFrame)
first(coords, 4)
```

We make sure the site names are strings in both tables, and create an
`Assemblage`, SpatialEcology's object for species distributions:

```@example tutorial
phylocom.Plot = string.(phylocom.Plot)
coords.cell = string.(coords.cell)
tyrants = Assemblage(phylocom, coords)
```

```@example tutorial
plot(tyrants, color = cgrad(:Spectral, rev = true))
```

Next, we read the phylogeny with Phylo. Nodiv needs the species names on the
tree to match those in the assemblage. `prune_to_shared!` removes the tips of
the tree that have no distribution data (here there are none). It changes only
the tree: species in the assemblage that are not on the tree stay in it, and
the analysis ignores them. We also sort the tree, which makes it look tidier
when plotted.

```@example tutorial
tree = open(parsenewick, joinpath(datadir, "tyrannid_tree.tre"))
prune_to_shared!(tree, tyrants)
sort!(tree)
nleaves(tree)
```

## Running the analysis

`node_metrics` analyses every node of the tree. For each node it draws `nsims`
random versions of the parent clade's distribution from the null model, and
computes the scores of the node from them. This is the one expensive step, so
it is meant to be run once, and the result saved and explored afterwards.

```@example tutorial
res = node_metrics(tyrants, tree; nsims = 99, rng = Xoshiro(1))
```

Passing an `rng` makes the result reproducible. The nodes are analysed in
parallel, so start Julia with several threads (`julia -t auto`) for a large
tree; the result for a given `rng` is the same whatever the number of threads.

Only 43 of the 239 internal nodes were analysed. A node is analysed when it
splits into exactly two clades of at least three species each; this tree has
many polytomies and small clades (see [Running the analysis](man/analysis.md)).

To keep the result, save it with [JLD2](https://github.com/JuliaIO/JLD2.jl):

```julia
using JLD2
jldsave("tyrannid_nodes.jld2"; res)
res = load("tyrannid_nodes.jld2", "res")
```

## Finding the divergent nodes

The recommended score of divergence is RMS-SOS, `res.rms`. It is about 1 at a
node whose two descendant clades are distributed as the null model expects,
and larger where they diverge. `divergent_nodes` returns the nodes above a
threshold, by default 1.5, in the order they appear on the tree:

```@example tutorial
nodes = divergent_nodes(res)
```

```@example tutorial
[res.rms[n] for n in nodes]
```

We can show the score of every analysed node on the tree. `plot_gnd` colours
the nodes by GND by default; for RMS-SOS we pass the scores and a colour range
to match:

```@example tutorial
plot_gnd(tree, res.rms; clim = (0, 2), size = (600, 600))
```

## Mapping a node

The geography of a split is in the node's SOS map. `plot_node` shows the
parent clade's richness, the SOS map, and the richness of the two descendant
clades. Let's look at the most divergent node:

```@example tutorial
node = most_divergent(res, nodes)
plot_node(tyrants, tree, node, res)
```

The SOS is positive (blue) where the first descendant clade, shown bottom left,
is more common than the null model expects, and negative (red) where the
second, bottom right, is. Values near 0 mean the two clades are as common as
expected.

## Where to go from here

- [The method](man/method.md) explains the null model, the SOS and the
  divergence scores, and how they relate to the 2014 paper.
- [Divergence scores](man/scores.md) compares RMS-SOS with GND and the other
  scores.
- [Grouping nodes by SOS pattern](man/grouping.md) shows how to find nodes
  whose SOS maps are alike: splits that may share a cause.
