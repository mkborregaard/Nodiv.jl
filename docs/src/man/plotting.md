# Plotting

```@contents
Pages = ["plotting.md"]
```

Nodiv defines recipes for [Plots](https://docs.juliaplots.org/latest), through
RecipesBase, so it does not depend on Plots itself: load Plots to use them.
[NodivMakie](https://github.com/mkborregaard/NodivMakie.jl) has Makie versions
of these plots, an interactive explorer of the results, and plots of the
ordinations and clusters.

The examples on this page use the flycatcher analysis of the
[Quick start](../tutorial.md):

```@setup plotting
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

## Scores on the tree

`plot_gnd` draws the tree as a fan, with a marker at every analysed node
coloured by its GND:

```@example plotting
plot_gnd(tree, res; size = (600, 600))
```

Pass a Dict of node => value to show another score, or only some nodes. The
colour scale runs over `clim = (0, 1)`, the range of GND, so set `clim` for
other scores:

```@example plotting
divergent = divergent_nodes(res; threshold = 1.2)
plot_gnd(tree, Dict(n => res.rms[n] for n in divergent); clim = (0, 2), markersize = 10,
    size = (600, 600))
```

## A single node

`plot_node` shows a node in four panels: the richness of its clade (top
left), its SOS map (top right), and the richness of its two descendant clades
(bottom). The SOS is blue where the first descendant clade, bottom left, is
over-represented, and red where the second is. The colour scale of the SOS is
fixed at `(-8, 8)`.

```@example plotting
plot_node(tyrants, tree, most_divergent(res), res)
```

The fourth argument is the analysis result, from which the SOS is taken; an
SOS vector works too. Nothing is recomputed.

Both have a mutating version, `plot_gnd!` and `plot_node!`, which draws into
the current plot, as for any Plots recipe.

## API

```@docs
plot_gnd
plot_gnd!
plot_node
plot_node!
```
