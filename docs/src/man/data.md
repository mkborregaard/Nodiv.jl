# Preparing the data

```@contents
Pages = ["data.md"]
```

Nodiv needs two things: the distributions of the species, as a SpatialEcology
`Assemblage`, and their phylogeny, as a Phylo tree. The species names must be
the same in both.

## Species distributions

An `Assemblage` holds a presence-absence matrix of species by sites, and the
coordinates of the sites. SpatialEcology can create one from most common
formats, such as a site-by-species table, a long table of occurrences, or
per-species rasters; see the
[SpatialEcology documentation](https://ecojulia.github.io/SpatialEcology.jl/stable/).
Here we use the New World flycatchers from the
[Quick start](../tutorial.md):

```@example data
using Nodiv, SpatialEcology, Phylo, CSV, DataFrames
datadir = pkgdir(SpatialEcology, "docs", "data")
phylocom = CSV.read(joinpath(datadir, "tyrann_phylocom.tsv"), DataFrame)
phylocom.Plot = string.(phylocom.Plot)
coords = CSV.read(joinpath(datadir, "tyrann_coords.tsv"), DataFrame)
coords.cell = string.(coords.cell)
tyrants = Assemblage(phylocom, coords)
```

The sites need not be geographic. An assemblage of bins of one or more
environmental variables, with a species present in every bin where it occurs,
can be analysed in the same way (see [The method](method.md)).

## Phylogenies

Read the tree with Phylo, from a newick or nexus file or string:

```@example data
tree = open(parsenewick, joinpath(datadir, "tyrannid_tree.tre"))
```

Nodiv identifies nodes by name, and the results are Dicts from node name to
score. Phylo gives internal nodes without a label in the file a name such as
`"Node 311"`. These names come from reading the tree, so a saved result only
matches a tree read, pruned and sorted in the same way.

The tips must be the species names of the assemblage. `prune_to_shared!`
removes the tips that are missing from the assemblage (or from any of several
assemblages), so every species in the tree has data. It changes only the tree,
not the assemblage:

```@example data
prune_to_shared!(tree, tyrants)
nleaves(tree)
```

Species in the assemblage that are not in the tree stay in the assemblage, but
they are in no clade, so the analysis ignores them: they count neither in the
null model nor in the richness of any clade. There is no need to remove them,
unless you want them out of other summaries of the assemblage, such as its
total richness.

Which descendant of a node comes first decides the sign of its SOS (see
[The method](method.md)). Sorting the tree with `sort!` reorders the children
of nodes, so sort it, if you want to, before the analysis and not between
analysing and plotting.

## Clades

These functions extract the species and the distribution of the clade below a
node. Nodiv uses them internally, and they are useful for looking at the
data.

```@example data
node = "Tyrannidae"   # the root of this tree is labelled
length(nodespecies(tree, node))
```

```@example data
get_clade(tyrants, tree, first(getchildren(tree, node)))
```

`get_clade` returns a view, which is cheap. For the richness of many clades,
`clade_richness(assemblage, tree)` indexes the assemblage once and returns a
function of the node name, which is much faster than
`richness(get_clade(...))` for each:

```@example data
richness_of = clade_richness(tyrants, tree)
maximum(richness_of(node))
```

## API

```@docs
prune_to_shared!
nodespecies
get_clade
clade_richness
```
