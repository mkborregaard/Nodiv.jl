# The consensus of a group of nodes with similar SOS maps: the members oriented to agree,
# averaged per cell, and the cells split into the two areas the group's divergence divides
# the map into.

"""
    SOSConsensus

The result of [`sos_consensus`](@ref): for every group of nodes, its consensus SOS map and
the split of the cells into two areas by its sign. Matrices have one row per cell and one
column per group. Shown, it lists the groups and the size of each area.

# Fields
- `labels::Vector{Int}`: the label of each group (the cluster label of
  [`SOSClusters`](@ref), or `1:m` for groups given as vectors of nodes)
- `members::Vector{Vector{String}}`: the nodes of each group; the first is the reference
  whose sign the consensus keeps
- `orientation::Vector{Vector{Int}}`: `+1` or `-1` for each member, the sign its SOS map is
  multiplied by to agree with the others
- `consensus::Matrix{Float64}`: the mean of the oriented SOS of the members with an SOS in
  the cell; `NaN` where none has one
- `coverage::Matrix{Int}`: the number of members with an SOS in the cell
- `agreement::Matrix{Float64}`: the share of those members whose oriented SOS has the
  sign of the consensus; `NaN` where none has an SOS
- `split::Matrix{Int8}`: `1` (area A, consensus > 0), `-1` (area B, consensus < 0), or `0`:
  unresolved, see [`sos_consensus`](@ref)
- `minmembers::Int`, `minagreement::Float64`, `minsos::Float64`: the thresholds for
  resolving a cell
"""
struct SOSConsensus
    labels::Vector{Int}
    members::Vector{Vector{String}}
    orientation::Vector{Vector{Int}}
    consensus::Matrix{Float64}
    coverage::Matrix{Int}
    agreement::Matrix{Float64}
    split::Matrix{Int8}
    minmembers::Int
    minagreement::Float64
    minsos::Float64
end

"""
    sos_consensus(res, clusters::SOSClusters; minmembers=2, minagreement=0.5, minsos=0.0,
                  method=:pearson, minoverlap=3) -> SOSConsensus
    sos_consensus(res, groups; kw...) -> SOSConsensus

The consensus SOS map of each group of nodes with similar SOS maps, and the split of the
cells into the two areas it divides the map into. `res` is the result of
[`node_metrics`](@ref) or [`node_analysis`](@ref), or a Dict of node name => SOS vector.
The groups are the clusters of more than one node of an [`SOSClusters`](@ref), in the
order of their labels, or given as vectors of node names. A single node's SOS splits the
map into where one daughter clade or the other is over-represented; the consensus splits
it where the group as a whole agrees.

For each group:
1. **Orientation.** Which daughter of a node is "first" is arbitrary, so the sign of each
   member's SOS is chosen to make the members agree: by the signs of the leading
   eigenvector of their matrix of signed similarities `r` (with the `method` and
   `minoverlap` of [`sos_distances`](@ref); pass the ones the clusters were made with).
   Every oriented pair must then correlate positively, or an `ArgumentError` is thrown.
   When every pair's similarity is taken over the same cells (`method = :cosine`, or
   members with an SOS in the same cells), a group in which every pair has `|r| ≥ s > 0.5`
   always has such an orientation: two maps that each correlate at `r ≥ s` with a third
   cannot correlate at `r ≤ -s` with each other. With correlations, each pair is compared
   only over the cells both members have an SOS in, and that no longer holds: three
   regional maps can each correlate strongly over a different small overlap with signs
   that no orientation reconciles. The overlap floor of [`sos_distances`](@ref)
   (`minshare`) makes this unlikely, not impossible.
2. **Labelling.** The signs are then all flipped, if needed, so that the first member
   keeps its own: for clusters, the first in the order of `clusters.nodes`, which is tree
   order, the most basal member, when the nodes come from [`divergent_nodes`](@ref).
   Area A is then where that node's first daughter is over-represented.
3. **Consensus.** In each cell, the mean of the oriented SOS of the members with an SOS
   there. Members with no SOS in a cell (outside their range, or where their null model
   cannot vary) are left out, not counted as 0.
4. **Split.** A cell is in area A (`1`) where the consensus is positive and in area B (`-1`)
   where it is negative. It is unresolved (`0`) if fewer than `minmembers` members have an
   SOS there, if fewer than a share `minagreement` of them have the sign of the
   consensus, or if the consensus is smaller in absolute value than `minsos`. Cells no
   member covers are unresolved too; `coverage` tells them apart.

# Keywords
- `minmembers::Integer=2`: a cell seen by a single member is that node's split, not a
  consensus.
- `minagreement::Real=0.5`: so that one member with extreme values cannot set the sign
  against the others. At 0.5 a cell covered by two members of opposite sign is resolved by
  the stronger.
- `minsos::Real=0.0`: in SOS units; 0 resolves every cell the other two thresholds allow.
- `method`, `minoverlap`: for the orientation, as in [`sos_distances`](@ref).
"""
function sos_consensus end

function sos_consensus(res::AbstractNodeResult, groups; kw...)
    return sos_consensus(res.sos, groups; kw...)
end

function sos_consensus(sos::AbstractDict, clusters::SOSClusters; kw...)
    members = sos_cluster_sizes(clusters).members
    position = Dict(n => i for (i, n) in enumerate(clusters.nodes))
    ids = sort(collect(keys(clusters.labels)); by=id -> clusters.labels[id])
    groups = [sort(members[id]; by=n -> position[n]) for id in ids]
    return _sos_consensus(sos, groups, [clusters.labels[id] for id in ids]; kw...)
end

function sos_consensus(
    sos::AbstractDict, groups::AbstractVector{<:AbstractVector{<:AbstractString}}; kw...
)
    return _sos_consensus(sos, groups, collect(1:length(groups)); kw...)
end

function _sos_consensus(
    sos,
    groups,
    labels;
    minmembers::Integer=2,
    minagreement::Real=0.5,
    minsos::Real=0.0,
    method::Symbol=:pearson,
    minoverlap::Integer=3,
)
    if !(method in (:pearson, :spearman, :cosine))
        msg = "`method` must be :pearson, :spearman or :cosine; got $(repr(method))"
        throw(ArgumentError(msg))
    end
    minmembers >= 1 || throw(ArgumentError("`minmembers` must be at least 1"))
    0 <= minagreement <= 1 || throw(ArgumentError("`minagreement` must be in [0, 1]"))
    minsos >= 0 || throw(ArgumentError("`minsos` must be non-negative"))
    any(isempty, groups) && throw(ArgumentError("every group needs at least one node"))

    members = [String[n for n in g] for g in groups]
    ncells = isempty(sos) ? 0 : length(first(values(sos)))
    m = length(members)
    consensus = fill(NaN, ncells, m)
    coverage = zeros(Int, ncells, m)
    agreement = fill(NaN, ncells, m)
    split = zeros(Int8, ncells, m)
    orientation = Vector{Vector{Int}}(undef, m)
    for (k, nodes) in enumerate(members)
        sosmat = reduce(hcat, (sos[n] for n in nodes); init=zeros(ncells, 0))
        signs = _orientation(sosmat, nodes, method, minoverlap)
        orientation[k] = signs
        for c in 1:ncells
            total, n = 0.0, 0
            for (j, s) in enumerate(signs)
                x = sosmat[c, j]
                isnan(x) && continue
                total += s * x
                n += 1
            end
            n == 0 && continue
            avg = total / n
            agree = count(1:length(signs)) do j
                x = sosmat[c, j]
                return !isnan(x) && sign(signs[j] * x) == sign(avg)
            end
            consensus[c, k] = avg
            coverage[c, k] = n
            agreement[c, k] = agree / n
            resolved = n >= minmembers && agree / n >= minagreement && abs(avg) >= minsos
            split[c, k] = resolved ? Int8(sign(avg)) : Int8(0)
        end
    end
    return SOSConsensus(
        Vector{Int}(labels),
        members,
        orientation,
        consensus,
        coverage,
        agreement,
        split,
        Int(minmembers),
        Float64(minagreement),
        Float64(minsos),
    )
end

# The signs that make the columns of `sosmat` agree, the first member keeping its own: the
# signs of the leading eigenvector of their signed similarities. If any signs make every
# pair positive, the matrix with the columns so flipped is positive, and its leading
# (Perron) eigenvector positive, so these are those signs.
function _orientation(sosmat, nodes, method, minoverlap)
    k = size(sosmat, 2)
    k == 1 && return [1]
    R = _signed_similarities(sosmat, method, minoverlap)
    for i in 1:k
        R[i, i] = 1.0
    end
    v = eigen!(Hermitian(copy(R))).vectors[:, end]
    signs = [x < 0 ? -1 : 1 for x in v]
    signs .*= signs[1]
    for i in 1:k, j in (i + 1):k
        if signs[i] * signs[j] * R[i, j] <= 0
            msg =
                "the SOS maps of $(nodes[i]) and $(nodes[j]) do not correlate positively " *
                "once the group is oriented (r = $(round(signs[i] * signs[j] * R[i, j]; digits=3))), " *
                "so the group has no consistent orientation. A group whose pairs all " *
                "have |r| > 0.5 is sure to have one only if every pair is compared over " *
                "the same cells (as with method = :cosine); correlations compare each " *
                "pair over the cells both have an SOS in"
            throw(ArgumentError(msg))
        end
    end
    return signs
end

function Base.show(io::IO, c::SOSConsensus)
    print(io, "SOSConsensus(", length(c.members), " groups, ", size(c.split, 1), " cells)")
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", c::SOSConsensus)
    print(io, "SOSConsensus of ", length(c.members), " groups over ", size(c.split, 1))
    print(io, " cells (minmembers = ", c.minmembers, ", minagreement = ", c.minagreement)
    print(io, ", minsos = ", c.minsos, ")")
    for (k, label) in enumerate(c.labels)
        names = [
            s < 0 ? "$n (flipped)" : n for (n, s) in zip(c.members[k], c.orientation[k])
        ]
        col, cov = view(c.split, :, k), view(c.coverage, :, k)
        unresolved = count(i -> col[i] == 0 && cov[i] > 0, eachindex(col))
        print(io, "\n  ", label, ": ", join(names, ", "))
        print(io, "\n     A ", count(==(1), col), ", B ", count(==(-1), col))
        print(
            io, ", unresolved ", unresolved, ", not covered ", count(iszero, cov), " cells"
        )
    end
    return nothing
end
