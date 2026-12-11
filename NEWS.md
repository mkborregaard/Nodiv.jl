# NEWS

- v0.4.0
  - Breaking: remove `divergence_ses` and `divergence_pval`, the `ses` and `pval` fields of `NodeMetrics`, and `divergent_nodes(res; by = :pval)`. The swap null model's draws lack the spatial autocorrelation of real ranges, so a significance test of the whole SOS map against them is badly miscalibrated: random splits of a clade, which carry no divergence, came out both significant and significantly less divergent than chance far more often than their nominal rates. The per-cell SOS and the scores built on it (`rms`, `sd`) are unaffected
  - Remove the deprecated `calculate_GND_ses`, `calculate_GND_pval` and 6-argument `NodeMetrics(gnd, rms, sd, ses, pval, sos)` constructor
  - `NodeMetrics` values saved with earlier versions no longer load directly. A file saved with JLD2 converts without rerunning the null model, by dropping the two fields on loading:
    ```julia
    using JLD2, Nodiv
    JLD2.rconvert(::Type{NodeMetrics}, nt::NamedTuple) =
        NodeMetrics(nt.nodes, nt.gnd, nt.rms, nt.sd, nt.varying, nt.sos)
    res = load("results.jld2", "res"; typemap=Dict("Nodiv.NodeMetrics" => JLD2.Upgrade(NodeMetrics)))
    ```
- v0.3.0
  - Breaking: `sos_distances` returns `sqrt(1 - r^2)`, the sine of the angle between two SOS maps, instead of `1 - |r|`. `1 - |r|` breaks the triangle inequality, so an ordination of it could draw the nodes of one cluster far apart. The new distance orders the pairs the same way, so complete-linkage clusters cut at a given `|r|` are unchanged, and `sos_clusters` and `sos_similarity_communities` still take `simcut` and `simthresh` as `|r|`
  - Add `sos_similarity`, which turns a distance back into `|r|`
  - Add `method = :cosine` to `sos_distances`, which compares two SOS maps over the union of their cells rather than the cells they share
- v0.2.2
  - Add `sos_ordination` (classical MDS of nodes by SOS distance), `sos_clusters` and `sos_cluster_sizes` (complete-linkage clusters), and `sos_similarity_communities` (modularity communities of the thresholded similarity graph), with the result types `SOSOrdination`, `SOSClusters` and `SOSCommunities`
  - Add `clade_richness`, the per-cell richness of many clades, fast
  - Add `node_scores`, `default_score` and `most_divergent`
  - `sos_distances` takes a Dict of node => SOS vector
- v0.2.1
  - Require SpatialEcology 0.11.3. Before, the null model barely mixed for a clade occupying few cells of a large grid, so successive draws were almost identical and its SOS was unreliable. Rerun analyses of such clades made with earlier versions
- v0.2.0
  - Add an `rng` keyword to `simulate_descendants`, `process_node`, `node_analysis` and `node_metrics`. The result for a given `rng` is the same for any number of threads
  - Breaking: RMS-SOS (`rms`) and SD-SOS (`sd`) are taken over the occupied cells where the null model varies. Before, occupied cells where it cannot vary counted as SOS = 0, so the no-divergence baseline was below 1 for nodes with such cells. The old value is `sqrt(varying) * rms`
  - Breaking: `NodeMetrics` gains `varying`, the share of occupied cells where the null model varies, and both result types gain `nodes`, the internal nodes in tree order, and the supertype `AbstractNodeResult`. The field `spatial` of `NodeMetrics` is renamed `sd`. Results saved with earlier versions do not load as the new types
  - `divergent_nodes` returns the nodes in tree order
  - Rename the metrics to `sos`, `gnd`, `sos_rms`, `sos_sd`, `divergence_ses` and `divergence_pval`, and deprecate the old names (`calculate_SOS`, `calculate_GND`, `calculate_GND_rms`, `gnd_rms`, `calculate_GND_spatial`, `gnd_spatial`, `calculate_GND_ses` and `calculate_GND_pval`)
  - Deprecate `node_based_analysis` in favour of `node_analysis`, and `sos_distances(assemblage, tree, nodes)`, which reran the null model, in favour of `sos_distances(res, nodes)`
  - Remove `size_residual`
- v0.1.1
  - Allow SpatialEcology 0.11
- v0.1.0
  - First registered version: `node_analysis` and `node_metrics` analyse every node of a tree in parallel, with SOS, GND and effect-size scores, `divergent_nodes`, `sos_distances`, and the Plots recipes `plot_gnd` and `plot_node`
