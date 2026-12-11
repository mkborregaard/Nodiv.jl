# Running the analysis

```@contents
Pages = ["analysis.md"]
```

## Analysing the whole tree

`node_metrics` analyses every node of a tree. It runs the null model at each
node and computes the SOS map and all the divergence scores from the same
draws. This is by far the slowest step of an analysis, so it is meant to be
run once; the result is then saved and explored.

```@setup analysis
using Nodiv, SpatialEcology, Phylo, CSV, DataFrames, Random
datadir = pkgdir(SpatialEcology, "docs", "data")
phylocom = CSV.read(joinpath(datadir, "tyrann_phylocom.tsv"), DataFrame)
phylocom.Plot = string.(phylocom.Plot)
coords = CSV.read(joinpath(datadir, "tyrann_coords.tsv"), DataFrame)
coords.cell = string.(coords.cell)
tyrants = Assemblage(phylocom, coords)
tree = open(parsenewick, joinpath(datadir, "tyrannid_tree.tre"))
prune_to_shared!(tree, tyrants)
```

```@example analysis
res = node_metrics(tyrants, tree; nsims = 99, rng = Xoshiro(1))
```

The keywords are

- `nsims`, the number of draws of the null model at each node (default 200).
  RMS-SOS does not depend on it, but the resolution of GND and of the *P*
  values does: GND cannot exceed `1 - O(1/nsims)`.
- `rng`, the random number generator the draws come from. Nodiv draws one
  seed per node from it before the analysis starts, so the result depends on
  `rng` alone and not on how the nodes are spread over threads. Pass e.g.
  `rng = Xoshiro(1)` for a reproducible result.

The nodes are analysed in parallel, so start Julia with several threads
(`julia -t auto`) for a near-linear speed-up. Progress is logged every 100
nodes.

The result is a [`NodeMetrics`](@ref). Its fields are Dicts from node name to
score (`gnd`, `rms`, `sd`, `varying`) or to the SOS map of the
node (`sos`), and `nodes`, every internal node in the order they appear on the
tree:

```@example analysis
res.rms
```

Only the nodes that could be analysed have entries, except in `gnd`, which has
`NaN` for the others. A node is analysed when it has exactly two children,
neither of them a tip, each with at least three species in the assemblage.

```@example analysis
length(res.nodes), length(res.sos)
```

`node_analysis` gives only the SOS and GND, as the R package does, from the
same draws as `node_metrics` for the same `rng`. There is rarely a reason to
use it instead.

## Saving the result

The result is a plain Julia object, and can be saved with
[JLD2](https://github.com/JuliaIO/JLD2.jl):

```julia
using JLD2
jldsave("nodes.jld2"; res)
res = load("nodes.jld2", "res")
```

Save the tree with it (or the code that reads it), as the result refers to
the nodes by name (see [Preparing the data](data.md)).

## Analysing a single node

`process_node` runs the null model at one node and returns its SOS map and
GND:

```@example analysis
sos_scores, node_gnd = process_node(tyrants, tree, "Tyrannidae"; nsims = 99, rng = Xoshiro(2))
node_gnd
```

Underneath, `simulate_descendants` draws the null model for one node. It
returns a matrix with the observed richness of one descendant clade in the
first row and one null draw in each further row, with a column per cell. All
the scores can be computed from it (see [Divergence scores](scores.md)):

```@example analysis
clade = get_clade(tyrants, tree, "Tyrannidae")
sims = simulate_descendants(clade, tree, first(getchildren(tree, "Tyrannidae")); nsims = 99)
size(sims)
```

## API

```@docs
node_metrics
node_analysis
NodeMetrics
NodeAnalysis
AbstractNodeResult
process_node
simulate_descendants
```
