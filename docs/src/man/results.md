# Working with the results

```@contents
Pages = ["results.md"]
```

The result of `node_metrics` is meant to be explored without rerunning the
null model. The examples on this page use the flycatcher analysis of the
[Quick start](../tutorial.md):

```@setup results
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

```julia
res = node_metrics(tyrants, tree; nsims = 99, rng = Xoshiro(1))
```

## Selecting divergent nodes

`divergent_nodes` returns the nodes whose score passes a threshold, in the
order they appear on the tree (a preorder traversal, so a node comes before
the nodes below it). By default it uses RMS-SOS above 1.5:

```@example results
divergent_nodes(res)
```

The `by` keyword picks another score, with its own default threshold:
`by = :gnd`, above 0.8. Set `threshold` to choose your own, for instance the paper's rule of thumb for GND:

```@example results
divergent_nodes(res; by = :gnd, threshold = 0.65)
```

`divergent_nodes` also takes a plain Dict of node => score, and then returns
the nodes above `threshold` (default 0.8), most divergent first. This only
makes sense for scores where higher means more divergent, and the default
threshold is that of GND, so pass one for other scores:
`divergent_nodes(res.rms; threshold = 1.5)`.

1.5 is a convenient default rather than a calibrated cutoff. Look at the
distribution of the scores for your data, and remember that RMS-SOS grows
with the grain (see [Divergence scores](scores.md)).

## Scores and the most divergent node

`node_scores` gives one score of every analysed node as a Dict, and
`default_score` the score a result is judged by (`:rms`, or `:gnd` for a
`NodeAnalysis`, which has only the GND):

```@example results
default_score(res)
```

`most_divergent` returns the most divergent of a set of nodes:

```@example results
most_divergent(res, divergent_nodes(res))
```

## Mapping the SOS of a node

`res.sos[node]` is the SOS map of a node, a vector with one value per site of
the assemblage, in the order of the sites. SpatialEcology's plot recipe maps
any such vector:

```@example results
node = most_divergent(res)
plot(res.sos[node], tyrants; fillcolor = :RdYlBu, clim = (-6, 6), title = node)
```

Positive values (blue) are where the first descendant clade is
over-represented. Cells outside the parent clade's range, and occupied cells
where the null model cannot vary, have no SOS (`NaN`) and are not drawn.

## API

```@docs
divergent_nodes
node_scores
default_score
most_divergent
```
