# Divergence scores

```@contents
Pages = ["scores.md"]
```

`node_metrics` summarizes the SOS map of each node in several scores. The
examples on this page use the flycatcher analysis of the
[Quick start](../tutorial.md):

```@setup scores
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

## RMS-SOS

`res.rms`, the root-mean-square SOS over the cells where the SOS is defined,
is the recommended score. As every SOS is standardized against the null
model, RMS-SOS is about 1 at a node whose descendant clades are distributed
as the null model expects, and larger with divergence, in units of null
standard deviations. It does not depend on `nsims`. It does depend on the
grain: larger cells hold more species, so at a divergent node RMS-SOS grows
with cell size.

`res.sd` is the standard deviation of the SOS over the same cells. It leaves
out any uniform offset, so it measures only how the relative representation
of the two clades changes from cell to cell.

## GND

`res.gnd` is the geographic node divergence of the 2014 paper. It summarizes
per-cell *P* values rather than measuring the size of the divergence. Its
baseline without divergence is about 0.5 (not 0), and its maximum is
`1 - O(1/nsims)`, so the most divergent nodes pile up near the top and cannot
be told apart. Plotting GND against RMS-SOS shows this:

```@example scores
analysed = collect(keys(res.rms))
scatter([res.rms[n] for n in analysed], [res.gnd[n] for n in analysed];
    xlab = "RMS-SOS", ylab = "GND", legend = false)
```

## Cells where the null model cannot vary

In some occupied cells the null model cannot change the richness of the
descendant clades. The clearest case is a cell holding every species of the
parent clade: as the null model keeps each cell's richness, both descendants
are then fully present in every draw. Such cells have no SOS (`NaN`), and
RMS-SOS and the SD leave them out. GND counts them as
showing no divergence (a *P* value near 1).

This can be unintuitive where the two clades co-occur fully. A cell holding
every species of both clades is, biologically, a place where they do not
diverge, yet it does not lower RMS-SOS: the score describes only the cells
where divergence can be detected. So a clade whose descendants co-occur almost
everywhere, and segregate in a few cells, can get a high RMS-SOS from those
few cells.

`res.varying` shows how much of the range the score rests on: the share of
the parent clade's occupied cells where the SOS is defined. A low value means
most of the clade's cells could not be tested. `sqrt(varying) * rms` is the
RMS-SOS over all occupied cells, with the untestable ones counted as SOS = 0.

```@example scores
extrema(values(res.varying))
```

## No significance test

Nodiv has no *P* value for the divergence of a node as a whole. Versions
before 0.4 had one, and a standardized effect size from the same test (`ses`
and `pval`), but they were removed: the swap null model scatters each
species' occurrences over the parent clade's cells, so its draws lack the
spatial autocorrelation of real ranges, and a test of the whole SOS map
against them is badly miscalibrated. Random splits of a clade, which carry no
divergence, came out both significant and significantly less divergent than
chance far more often than they should. The per-cell SOS and the scores built
on it are effect sizes and are not affected; treat the threshold you choose
on them as a description, not a test.

## Scores from a simulation matrix

All the scores can be computed from the matrix that `simulate_descendants`
returns, which holds the observed richness of one descendant clade in its
first row and one null draw in each further row:

```@example scores
node = most_divergent(res)
clade = get_clade(tyrants, tree, node)
sims = simulate_descendants(clade, tree, first(getchildren(tree, node));
    nsims = 99, rng = Xoshiro(3))
sos_rms(sims), sos_sd(sims), gnd(sims, richness(clade) .> 0)
```

`sos_rms` and `sos_sd` also take an SOS map, such as a cached `res.sos[node]`:

```@example scores
sos_rms(res.sos[node]) == res.rms[node]
```

## API

```@docs
sos
sos_rms
sos_sd
gnd
```
