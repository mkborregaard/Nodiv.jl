"""
    nodespecies(tree, node) -> Vector{String}

The names of the tips (species) descending from `node`, or the node itself if it is a tip.
"""
function nodespecies(tree, node)
    # A concrete Vector{String}: an empty or tip result typed like `getdescendants`
    # (Union{Nothing,String}) misses the name-matching method of `view`
    isleaf(tree, node) && return String[getnodename(tree, node)]
    return String[x for x in getdescendants(tree, node) if isleaf(tree, x)]
end

"""
    get_clade(assemblage, tree, node)

A view of `assemblage` with only the species descending from `node`.
"""
get_clade(assemblage, tree, node) = view(assemblage; species=nodespecies(tree, node))

"""
    nodesites(assemblage, tree, node) -> Vector{String}

The names of the sites of `assemblage` where any species descending from `node` occurs (or
the species itself, if `node` is a tip), in the order of the sites in `assemblage`. For
their positions instead, e.g. to index an SOS map, use
`findall(>(0), clade_richness(assemblage, tree, node))`.
"""
function nodesites(assemblage, tree, node)
    occupied = richness(get_clade(assemblage, tree, node)) .> 0
    return String[String(site) for site in sitenames(assemblage)[occupied]]
end

"""
    clade_richness(assemblage, tree) -> Function
    clade_richness(assemblage, tree, node) -> Vector{Int}

The richness of the clade of `node` in each cell of `assemblage`, the same as
`richness(get_clade(assemblage, tree, node))` but fast. Species of the clade missing from
`assemblage` are left out.

The two-argument form indexes the assemblage once and returns a function of the node
name, for the richness of many clades: on a large assemblage (10,000 species, 18,000 cells)
each clade then takes milliseconds instead of most of a second.
"""
function clade_richness(assemblage, tree)
    presence = sparse(permutedims(occurrences(assemblage) .> 0))  # Sites x species
    index = Dict(String(sp) => j for (j, sp) in enumerate(speciesnames(assemblage)))
    rows, vals = rowvals(presence), nonzeros(presence)
    return function (node)
        r = zeros(Int, size(presence, 1))
        for sp in nodespecies(tree, node)
            j = get(index, sp, 0)
            j == 0 && continue
            for k in nzrange(presence, j)
                if vals[k]
                    r[rows[k]] += 1
                end
            end
        end
        return r
    end
end

clade_richness(assemblage, tree, node) = clade_richness(assemblage, tree)(node)

"""
    prune_to_shared!(tree, assemblages...) -> tree

Remove the tips of `tree` that are missing from any of `assemblages`, so every species in
the tree has data. Returns the pruned tree.
"""
function prune_to_shared!(tree, assemblages...)
    shared = intersect(getleafnames(tree), speciesnames.(assemblages)...)
    keeptips!(tree, shared)
    return tree
end

"""
    match_species!(tree, assemblage) -> (tree, assemblage)

Reduce `tree` and `assemblage` to the species they share, with the species of the
assemblage in the order of the tips on the tree (a preorder traversal, the order they are
plotted in). `tree` is pruned in place, as by [`prune_to_shared!`](@ref); `assemblage` is
not changed, but returned as a new one:

    tree, assemblage = match_species!(tree, assemblage)

Every site is kept, also one left without species, so per-site values still match. The
analysis looks species up by name, so it gives the same result for the assemblage as it
was; this is for work on the assemblage as a whole, such as a richness map of the species
in the tree, or a species x site matrix drawn beside it. Reordering the tree afterwards
(e.g. with `sort!`) does not reorder the assemblage, so do that first.

[`match_species`](@ref) does the same without changing `tree`.
"""
function match_species!(tree, assemblage)
    prune_to_shared!(tree, assemblage)
    return tree, copy(view(assemblage; species=getleafnames(tree, preorder)))
end

"""
    match_species(tree, assemblage) -> (tree, assemblage)

As [`match_species!`](@ref), but neither `tree` nor `assemblage` is changed: a pruned copy
of `tree` and a new assemblage are returned.

    matched_tree, matched_assemblage = match_species(tree, assemblage)
"""
match_species(tree, assemblage) = match_species!(deepcopy(tree), assemblage)
