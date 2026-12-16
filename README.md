# Nodiv

[![d_stable](https://img.shields.io/badge/Doc-stable-green?style=flat-square)](https://mkborregaard.github.io/Nodiv.jl/stable/)
[![d_latest](https://img.shields.io/badge/Doc-latest-blue?style=flat-square)](https://mkborregaard.github.io/Nodiv.jl/dev/)
[![Build Status](https://github.com/mkborregaard/Nodiv.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/mkborregaard/Nodiv.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/mkborregaard/Nodiv.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/mkborregaard/Nodiv.jl)
[![Code Style: Blue](https://img.shields.io/badge/code%20style-blue-4495d1.svg)](https://github.com/JuliaDiff/BlueStyle)

## Primary author: Michael Krabbe Borregaard (@mkborregaard)

Node-based analysis of species distributions in julia.
Nodiv finds the nodes of a phylogeny where the two descendant clades went separate ways geographically.
It implements the method of Borregaard et al. (2014), [Node-based analysis of species distributions](https://doi.org/10.1111/2041-210X.12283), *Methods in Ecology and Evolution* 5: 1225–1235, first published as the R package [nodiv](https://cran.r-project.org/package=nodiv).

For every internal node, Nodiv compares the richness of the two descendant clades in each cell with a null model that randomizes the parent clade's occurrences while keeping range sizes and cell richness constant.
This gives a map of the specific overrepresentation score (SOS) of the node, which shows where each clade is more common than expected, and scores of how strongly the two clades diverge: the GND of the paper, and RMS-SOS, an effect size that does not saturate.
Nodes whose SOS maps are alike, splits along the same geographic lines, can then be grouped.

Nodiv works on species distributions from [SpatialEcology](https://github.com/EcoJulia/SpatialEcology.jl) and phylogenies from [Phylo](https://github.com/EcoJulia/Phylo.jl).

## Installation

The package is registered in the `General` registry, so it can be installed with `add`:

```julia
julia> ]
pkg> add Nodiv
```

New to Julia? The [installation page](https://mkborregaard.github.io/Nodiv.jl/dev/install/) of the documentation shows how to install Julia, set it up in VS Code, and add NodivMakie.

## Quick example

```julia
using Nodiv, SpatialEcology, Phylo, Plots, Random

# `assemblage` is a SpatialEcology Assemblage, `tree` a Phylo tree of the same species
prune_to_shared!(tree, assemblage)
res = node_metrics(assemblage, tree; rng=Xoshiro(1))  # the slow step: run once and save

nodes = divergent_nodes(res)                  # nodes with RMS-SOS above 1.5, in tree order
plot_gnd(tree, res.rms; clim=(0, 3))          # the scores on the tree
plot_node(assemblage, tree, first(nodes), res) # the SOS map of a node
```

Start Julia with several threads (`julia -t auto`), as the nodes are analysed in parallel.

The [documentation](https://mkborregaard.github.io/Nodiv.jl/stable/) has a tutorial that analyses the New World flycatchers from the paper, a description of the method and its scores, and a guide for users of the R package.

Version 0.4 removed the `ses` and `pval` scores; [NEWS.md](NEWS.md) shows how to load results saved with an earlier version.

## Citing

If you use Nodiv, please cite

> Borregaard, M.K., Rahbek, C., Fjeldså, J., Parra, J.L., Whittaker, R.J. and Graham, C.H. (2014). Node-based analysis of species distributions. *Methods in Ecology and Evolution* 5: 1225–1235. doi:10.1111/2041-210X.12283

RMS-SOS, the other effect-size scores and the grouping of nodes are new in this package; if you use them, please also name the package and the version you used.

## Relevant other packages

- [SpatialEcology](https://github.com/EcoJulia/SpatialEcology.jl): the `Assemblage` type for species distributions, and the null model.
- [Phylo](https://github.com/EcoJulia/Phylo.jl): phylogenies.
- [NodivMakie](https://github.com/mkborregaard/NodivMakie.jl): Makie plots of Nodiv results, including an interactive explorer. Nodiv itself has Plots recipes.
- [nodiv](https://cran.r-project.org/package=nodiv): the original R package.
