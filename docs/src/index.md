# Nodiv.jl

*Node-based analysis of species distributions in julia*

Nodiv finds the places in a phylogeny where the two descendant clades of a node
went separate ways geographically. It is a Julia implementation of the method
of [Borregaard, M.K., Rahbek, C., Fjeldså, J., Parra, J.L., Whittaker, R.J. and Graham, C.H. (2014). Node-based analysis of species distributions. _Methods in Ecology and Evolution_ **5**: 1225-1235](https://doi.org/10.1111/2041-210X.12283),
first published as the R package [nodiv](https://github.com/mkborregaard/nodiv).

For every internal node of the phylogeny, Nodiv compares the richness of the
two descendant clades in each grid cell with a null model that randomizes the
occurrences of the parent clade's species, keeping range sizes and cell
richness constant. This gives a map of the specific overrepresentation score
(SOS) of the node, which shows where each descendant clade is more common than
expected, and per-node scores of how strongly the two clades diverge.

## Package Features

- The SOS and GND scores of Borregaard et al. (2014), for every node of a
  phylogeny in one multithreaded, reproducible pass
- RMS-SOS, an effect-size measure of divergence that does not saturate as GND
  does
- Results that are computed once and then explored: selecting divergent
  nodes, mapping their SOS, and grouping nodes whose SOS maps are alike
- Plots recipes for the tree and for single nodes
- Built on [SpatialEcology](https://github.com/EcoJulia/SpatialEcology.jl)
  for species distributions and [Phylo](https://github.com/EcoJulia/Phylo.jl)
  for phylogenies, so any data those packages read can be analysed

[Installation](install.md) shows how to install Julia, VS Code and Nodiv.
The [Quick start](tutorial.md) is a tutorial that takes you through a full
analysis of the New World flycatchers (Tyrannidae), one of the datasets of
the 2014 paper. If you have used the R package, see
[Coming from the R package nodiv](rnodiv.md).

## Manual Outline

```@contents
Pages = [
    "man/method.md",
    "man/data.md",
    "man/analysis.md",
    "man/scores.md",
    "man/results.md",
    "man/grouping.md",
    "man/plotting.md",
]
Depth = 1
```

## Citing Nodiv

If you use Nodiv, please cite the paper that describes the method:

> Borregaard, M.K., Rahbek, C., Fjeldså, J., Parra, J.L., Whittaker, R.J. and
> Graham, C.H. (2014). Node-based analysis of species distributions. *Methods
> in Ecology and Evolution* **5**: 1225-1235. doi:10.1111/2041-210X.12283

The SOS and GND scores are those of the paper. RMS-SOS, the other effect-size
scores and the grouping of nodes by SOS pattern are new in this package (see
[The method](man/method.md)); if you use them, please also name the package
and the version you used.
