# The method

```@contents
Pages = ["method.md"]
```

This page describes what Nodiv computes and how it relates to
[Borregaard et al. (2014)](https://doi.org/10.1111/2041-210X.12283). The
other manual pages show how to do it.

## The question

At every node of a phylogeny a lineage splits into two clades. If the split
had no geographic consequence, the species of the two clades should be mixed
over the range of the parent clade much as if each species had been assigned
to one clade or the other at random. If instead the two clades have
different distributions, for instance because one diversified in the lowland
tropics and the other in the Andes, each will be more common than expected in
some places and rarer in others. Nodiv measures this, node by node, against a
null model.

## The null model

For each node, Nodiv takes the presence-absence matrix of the parent clade's
species and randomizes it with the curveball algorithm (from
[RandomBooleanMatrices](https://github.com/EcoJulia/RandomBooleanMatrices.jl),
through SpatialEcology's `matrixrandomizer`). The curveball keeps every
species' range size and every cell's richness, so a randomized matrix has the
same richness map as the parent clade, but the occurrences of the two
descendant clades are mixed among its cells. Cells where the parent clade is
absent stay empty.

So the divergence Nodiv measures is spatial. A difference in richness between
the two clades that is the same everywhere (one clade simply has more species)
is not divergence; only a difference in where they occur is.

The paper used the quasiswap algorithm of the R package vegan, which also
keeps range sizes and cell richness exactly. The R package nodiv defaults to
`rdtable`, which is much faster but can give matrices with values other than
0 and 1. The curveball is both exact and fast.

## The specific overrepresentation score (SOS)

Repeating the randomization `nsims` times gives, for each cell, a distribution
of the richness of a descendant clade under the null model. The standardized
residual of the observed richness `e` in that distribution is

```math
SR = \frac{e - \bar{s}}{\sigma(s)}
```

(eqn 1 of the paper). As the two descendant clades together make up the
parent clade, whose richness is fixed, their standardized residuals are
mirror images, and the paper defines the SOS of the node as
``SOS = (SR_1 - SR_2)/2``, which equals ``SR_1``. Nodiv computes the SOS as the
standardized residual of the first descendant clade, as the R package does.

- **Sign.** The SOS is positive where the first descendant clade is
  over-represented and negative where the second is. The first descendant is
  the first child of the node in Phylo's order, `first(getchildren(tree,
  node))`. Which child comes first is arbitrary, and sorting the tree
  (`sort!`) can change it, which flips the sign of the node's SOS map.
- **Standardization.** Nodiv takes the mean and standard deviation over the
  observed value and the `nsims` null values together, rather than over the
  null values alone as in eqn 1. The difference is of order `1/nsims`.
- **Cells without an SOS.** Where the parent clade is absent, and in occupied
  cells where the null model cannot change the richness of the descendants,
  the SOS is not defined (`NaN`). The clearest case of the latter is a cell
  holding every species of the parent clade: as the null model keeps each
  cell's richness, both descendants are then fully present in every draw.
  See [Divergence scores](scores.md) for how this affects the scores.

## Geographic node divergence (GND)

GND summarizes the SOS map of a node in one number between 0 and 1 (eqns 3-5
of the paper). In each cell where the parent clade is present, the rank `r` of
the observed richness among the null values gives a two-sided *P* value,
``P = 1 - 2|r - 1/2|``. GND is then ``1 - \mathrm{invlogit}(\alpha)``, with
``\alpha`` the mean of ``\mathrm{logit}(P)`` over the cells. Nodiv subtracts
`1/(nsims + 1)` from each *P* so the logit stays finite.

GND is about 0.5 at a node without divergence and approaches 1 with strong
divergence. The paper suggests GND > 0.65 as a rule of thumb for interesting
nodes; `divergent_nodes` uses 0.8 by default when selecting by GND, so pass
`threshold = 0.65` to follow the paper.

## What Nodiv adds

GND is a summary of *P* values. Its maximum is `1 - O(1/nsims)`, and the most
divergent nodes all pile up close to it, so it cannot tell them apart. Nodiv
therefore adds scores that are effect sizes, all computed from the same null
draws as the SOS and GND. None of them are in the 2014 paper.

- **RMS-SOS** (`rms`), the recommended score: the root-mean-square SOS over the
  cells where the SOS is defined. As each SOS is standardized, it is about 1
  for a node without divergence and grows with divergence, in units of null
  standard deviations.
- **SD-SOS** (`sd`): the standard deviation of the SOS over the same cells, i.e.
  RMS-SOS without any uniform offset between the two clades.
- **`varying`**: the share of the parent clade's occupied cells where the SOS
  is defined, which shows how much of the range the other scores rest on.

Nodiv also compares the SOS maps of different nodes, to find nodes whose
clades split along the same geographic lines (see
[Grouping nodes by SOS pattern](grouping.md)).

## Which nodes are analysed

A node is analysed when it has exactly two children, neither of them a tip,
each with at least three species in the assemblage. Polytomies, and nodes
where one side is a single species or a pair, get no scores. In a tree with
many polytomies this can be most of the internal nodes.

## Grain and environmental space

RMS-SOS does not depend on `nsims`, but it does depend on the grain. Larger
cells hold more species, so at a divergent node the SOS in each cell is
larger and so is RMS-SOS. Compare values from grids of different cell sizes
with care. Nodes without divergence stay near 1 at any grain.

Nothing in the method requires the cells to be places. The paper also
computes SOS and GND in environmental space, with the cells being bins of a
climate variable (or of several), and a species present in a bin if it occurs
anywhere with that climate. Nodiv analyses any `Assemblage`, so an assemblage
of environmental bins works the same way. Such a space typically has far
fewer cells than a geographic grid, which matters when comparing SOS maps
(see the `minoverlap` keyword of [`sos_distances`](@ref)).
