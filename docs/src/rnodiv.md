# Coming from the R package nodiv

Nodiv implements the method of the R package
[nodiv](https://cran.r-project.org/package=nodiv). The concepts carry over
directly, but the data come from other packages and some defaults differ.

## Functions

| R nodiv | Nodiv |
|:--------|:------|
| `nodiv_data(phylo, commatrix, coords)` | an `Assemblage` from SpatialEcology and a tree from Phylo; [`prune_to_shared!`](@ref) removes the tree's tips without data; species without a tip stay in the assemblage, and the analysis ignores them |
| `Node_analysis(nodiv_data, repeats, method)` | [`node_metrics`](@ref)`(assemblage, tree; nsims)`, or [`node_analysis`](@ref) for only SOS and GND |
| `GND(nodiv_result, node)` | `res.gnd[node]` |
| `SOS(nodiv_result, node)` | `res.sos[node]` |
| `plot(nodiv_result)`, `plot_nodes_phylo(variable, tree)` | [`plot_gnd`](@ref)`(tree, res)`, or `plot_gnd(tree, values)` for any per-node values |
| `plotSOS(nodiv_result, node)` | `plot(res.sos[node], assemblage)`, or [`plot_node`](@ref) |
| `plot_node(nodiv_data, node)` | [`plot_node`](@ref)`(assemblage, tree, node, res)`, which adds the SOS map |
| `Node_species(nodiv_data, node)` | [`nodespecies`](@ref)`(tree, node)` |
| `Node_sites(nodiv_data, node)` | `findall(>(0), clade_richness(assemblage, tree, node))` |
| `Nodesig(nodiv_data, node)` | [`process_node`](@ref), or [`simulate_descendants`](@ref) for the null draws |

The `nodiv_data` object of the R package bundles the tree and the
distributions; in Nodiv they stay separate objects, and the functions take
both.

## Differences

- **Null model.** `Node_analysis` defaults to `method = "rdtable"`, which is
  fast but can give matrices with values other than 0 and 1, and offers
  `"quasiswap"`, which is exact but slow. Nodiv always uses the curveball
  algorithm, which is exact and fast.
- **Number of draws.** `repeats` defaults to 100 in R; `nsims` defaults to 200
  in Nodiv.
- **Nodes.** R nodiv refers to nodes by ape's internal node numbers. Nodiv
  refers to them by name: the label in the tree file, or a name such as
  `"Node 311"` that Phylo gives unlabelled nodes. The results are Dicts keyed
  by these names.
- **Which nodes are analysed.** Nodiv analyses a node only if it has exactly
  two children, neither a tip, with at least three species each. Other nodes
  have a GND of `NaN` and no SOS.
- **Sign of the SOS.** As in R, the SOS is positive where the first descendant
  clade is over-represented. In Nodiv, the first clade is the node's first
  child in the Phylo tree, an order that `sort!` changes.
- **Speed.** Nodiv analyses the nodes in parallel on all the threads Julia is
  started with, and a result is reproducible for a given `rng` whatever the
  number of threads.
- **New scores.** Besides SOS and GND, Nodiv computes RMS-SOS and other
  effect-size scores, and compares SOS maps between nodes (see
  [The method](man/method.md)).
