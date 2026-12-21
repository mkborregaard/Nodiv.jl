# Grouping nodes by the similarity of their SOS maps, from the distances of `sos_distances`:
# clusters from hierarchical clustering, and communities in a thresholded similarity graph.

"""
    SOSClusters

The result of [`sos_clusters`](@ref). Shown, it lists the clusters of more than one node.

# Fields
- `nodes::Vector{String}`: the nodes clustered, in the order of the rows of `distances`
- `distances::Matrix{Float64}`: their SOS distance matrix
- `hclust`: the hierarchical clustering (a `Clustering.Hclust`) the clusters are a cut of,
  or `nothing` when they are not a cut of a dendrogram: with a coverage rule or
  refinement (`mincoverage > 0` or `refine = true` in [`sos_clusters`](@ref))
- `order::Vector{Int}`: an order of the nodes for display, in which every cluster is
  contiguous: `nodes[order]`. The order of the dendrogram's leaves when there is one;
  otherwise the clusters in the order of the mean position of their members among the
  leaves of the complete-linkage dendrogram of `distances`, each in that order inside
- `simcut::Float64`: the similarity `|r|` every pair in a cluster reaches
- `mincoverage::Float64`: the coverage every member of a cluster reaches (0: no rule)
- `refined::Bool`: whether the clusters were refined by ejection merges and reassignment
- `groups::Dict{String,Int}`: the cluster of every node. Numbered as by
  `Clustering.cutree` for a cut dendrogram; otherwise `1:k` in the order of each
  cluster's first node in `nodes`
- `labels::Dict{Int,Int}`: the clusters of more than one node, from their `groups` number to
  a label `1:m` in the order of those numbers. The co-patterned groups, as opposed to the
  idiosyncratic nodes left on their own, are referred to by these labels.
"""
struct SOSClusters
    nodes::Vector{String}
    distances::Matrix{Float64}
    hclust::Union{Hclust,Nothing}
    order::Vector{Int}
    simcut::Float64
    mincoverage::Float64
    refined::Bool
    groups::Dict{String,Int}
    labels::Dict{Int,Int}
end

function SOSClusters(nodes, D, hc, order, simcut, mincoverage, refined, assignments)
    groups = Dict(node => assignments[i] for (i, node) in enumerate(nodes))
    ids = sort(collect(keys(sos_cluster_sizes(groups).members)))
    labels = Dict(c => i for (i, c) in enumerate(ids))
    return SOSClusters(nodes, D, hc, order, simcut, mincoverage, refined, groups, labels)
end

"""
    sos_clusters(res, nodes; simcut, minshare=0, mincoverage=0, refine=false,
                 method=:pearson, minoverlap=3, maxmoves=1000) -> SOSClusters
    sos_clusters(D, nodes; simcut, linkage=:complete) -> SOSClusters

Groups of `nodes` whose SOS maps are alike: every pair of nodes in a group has a similarity
`|r|` of at least `simcut`, and every node is in exactly one group, possibly on its own.
`res` is the result of [`node_metrics`](@ref) or [`node_analysis`](@ref), or a Dict of node
name => SOS vector; the distances are then those of [`sos_distances`](@ref) with `method`,
`minoverlap` and `minshare`. Genuine groups, if any, show up as clusters of more than one
node against a background of nodes on their own, which [`sos_cluster_sizes`](@ref) counts.
Few such clusters is a result, not a failure: the divergent nodes are then largely
idiosyncratic in their SOS pattern.

**Complete linkage.** With the defaults the clusters are the complete-linkage hierarchical
clustering of the distances, cut at the distance `sqrt(1 - simcut^2)`. Complete linkage
is the conservative choice: it puts nodes in a cluster only if all pairs in it are
similar, and does not chain marginal pairs. The second form clusters a distance matrix `D`
directly, with any `linkage` of `Clustering.hclust`.

Complete linkage merges the two most similar clusters first and never undoes a merge. So a
node that paired early with a partner can later keep two groups apart that would otherwise
form one: the clusters depend on the order of the merges. Each pair is also compared only
where both have an SOS, so a pair can be similar over a small part of the nodes' ranges,
and a member's main signal can lie where no other member has an SOS, invisible in the
group's consensus ([`sos_consensus`](@ref)). Three options address this:

- **The overlap floor** (`minshare`): a pair counts as similar only if it shares at least
  this share of the smaller node's range; see [`sos_distances`](@ref).
- **The coverage rule** (`mincoverage`): a cluster is valid only if each member has at
  least this share of its SOS mass (the sum of its squared SOS) in cells where at least
  one other member also has an SOS. In words, each member's main signal must show in the
  group's consensus map. It is one-sided on purpose: a regional node in a group of
  widespread ones is fully covered, while a widespread node whose strong SOS lies where
  only it has one is not. Clusters are then formed by agglomeration in the order of
  complete linkage over valid merges only: of the pairs of clusters whose every cross pair
  reaches `simcut`, the one with the highest lowest cross similarity that gives a valid
  cluster is merged, until none does. Without the rule (`mincoverage = 0`) every such
  merge is valid, and this is complete linkage.
- **Refinement** (`refine = true`), three steps after the agglomeration:
  1. *Ejection merges.* Two clusters of more than one node that fail to merge only
     because of a few nodes are merged without the node with the smallest range
     (fewest cells with an SOS) among those in the failing cross pairs or below the
     coverage. The merge is made only if the result is valid. The ejected node is left on
     its own, free to join another cluster in step 2. The merge whose result has the
     highest lowest similarity is made first, until none is possible.
  2. *Reassignment.* A node moves to another cluster if its mean `|r|` to that cluster's
     members is higher than to its own cluster's other members, it reaches `simcut` with
     each of them, and both clusters stay valid. The move with the largest gain is made
     first. Moves by mean similarity can cycle, so this stops when a partition recurs
     (keeping it), and after at most `maxmoves` moves (a warning says if the cap is
     reached).
  3. Ejection merges again, and then the agglomeration again from the clusters reached,
     so that no two clusters are left that would form a valid one.

  Both steps keep every cluster valid, so the guarantee that every pair in a cluster
  reaches `simcut` holds throughout. The steps are deterministic heuristics, not the
  optimum of a stated objective.

With the coverage rule or refinement the clusters are not a cut of a dendrogram, and the
result's `hclust` is `nothing`; `order` is an order of the nodes for display.

# Keywords
- `simcut::Real`: the similarity `|r|` every pair in a cluster must reach.
- `minshare::Real=0`, `method::Symbol=:pearson`, `minoverlap::Integer=3`: the distances,
  as in [`sos_distances`](@ref).
- `mincoverage::Real=0`: the coverage every member of a cluster must reach, in [0, 1].
- `refine::Bool=false`: ejection merges and reassignment.
- `maxmoves::Integer=1000`: the cap on the moves of the reassignment.
"""
function sos_clusters(D::AbstractMatrix{<:Real}, nodes; simcut, linkage=:complete)
    nodes = String[n for n in nodes]
    if size(D) != (length(nodes), length(nodes))
        throw(ArgumentError("`D` must have one row and one column per node"))
    end
    D = Matrix{Float64}(D)
    hc = hclust(D; linkage)
    cut = cutree(hc; h=_sos_distance(simcut))
    return SOSClusters(nodes, D, hc, hc.order, Float64(simcut), 0.0, false, cut)
end

sos_clusters(res::AbstractNodeResult, nodes; kw...) = sos_clusters(res.sos, nodes; kw...)

function sos_clusters(
    sos::AbstractDict,
    nodes;
    simcut::Real,
    minshare::Real=0.0,
    mincoverage::Real=0.0,
    refine::Bool=false,
    method::Symbol=:pearson,
    minoverlap::Integer=3,
    maxmoves::Integer=1000,
)
    0 <= mincoverage <= 1 || throw(ArgumentError("`mincoverage` must be in [0, 1]"))
    maxmoves >= 0 || throw(ArgumentError("`maxmoves` must be non-negative"))
    nodes = String[n for n in nodes]
    ncells = isempty(sos) ? 0 : length(first(values(sos)))
    sosmat = reduce(hcat, (sos[n] for n in nodes); init=zeros(ncells, 0))
    D = _sos_distances(sosmat; minoverlap, minshare, method)
    # Without a coverage rule every merge of the agglomeration is valid: complete linkage
    if mincoverage == 0 && !refine
        return sos_clusters(D, nodes; simcut, linkage=:complete)
    end
    st = _ClusterRules(D, sosmat, _sos_distance(simcut), Float64(mincoverage))
    cl = _agglomerate(st)
    if refine
        cl = _eject_merges(st, cl)
        cl, status = _reassign(st, cl, maxmoves)
        if status === :maxmoves
            @warn "the reassignment of `sos_clusters` stopped at `maxmoves` = " *
                "$maxmoves moves before it settled"
        end
        cl = _eject_merges(st, cl)
        # Nodes ejected last may still form valid clusters with others
        cl = _agglomerate(st, cl)
    end
    # Numbered in the order of each cluster's first node
    sort!(cl; by=minimum)
    assignments = zeros(Int, length(nodes))
    for (k, c) in enumerate(cl)
        assignments[c] .= k
    end
    order = _display_order(D, cl)
    return SOSClusters(
        nodes, D, nothing, order, Float64(simcut), Float64(mincoverage), refine, assignments
    )
end

# What makes a cluster valid: every pair within `dmax` (the distance at `simcut`), and every
# member's coverage at least `mincoverage`
struct _ClusterRules
    D::Matrix{Float64}
    S::Matrix{Float64}        # the similarities |r|
    dmax::Float64
    mincoverage::Float64
    has::BitMatrix            # cells x nodes: the node has an SOS in the cell
    sos2::Matrix{Float64}     # squared SOS, 0 where there is none
    mass::Vector{Float64}     # the SOS mass of each node, the column sums of `sos2`
    ranges::Vector{Int}       # the cells with an SOS of each node
end

function _ClusterRules(D, sosmat, dmax, mincoverage)
    has = .!isnan.(sosmat)
    sos2 = map(x -> isnan(x) ? 0.0 : Float64(x)^2, sosmat)
    return _ClusterRules(
        D,
        sos_similarity.(D),
        dmax,
        mincoverage,
        has,
        sos2,
        vec(sum(sos2; dims=1)),
        vec(count(has; dims=1)),
    )
end

# The coverage of each member of cluster `c`: the share of its SOS mass in cells where at
# least one other member has an SOS. 1 for a node with no SOS mass.
function _coverages(st::_ClusterRules, c)
    cnt = vec(count(view(st.has, :, c); dims=2))
    return map(c) do i
        st.mass[i] == 0 && return 1.0
        covered = 0.0
        for k in eachindex(cnt)
            cnt[k] - st.has[k, i] > 0 && (covered += st.sos2[k, i])
        end
        return covered / st.mass[i]
    end
end

_pairs_ok(st::_ClusterRules, c) = all(st.D[a, b] <= st.dmax for a in c for b in c if a < b)

function _is_valid(st::_ClusterRules, c)
    length(c) < 2 && return true
    _pairs_ok(st, c) || return false
    return st.mincoverage == 0 || minimum(_coverages(st, c)) >= st.mincoverage
end

function _lowest_similarity(st::_ClusterRules, c)
    return minimum(st.S[a, b] for a in c for b in c if a < b)
end

# Agglomeration in the order of complete linkage over the valid merges only, from the
# clusters `start` (by default every node on its own). `L` is the
# complete linkage (the largest cross distance) between the clusters in slots i and j,
# and `blocked` marks pairs whose merge failed the coverage rule; neither changes until
# one of the two clusters does. Clusters are returned in the order of their last merge,
# the ones never merged first, in their order in `start`.
function _agglomerate(st::_ClusterRules, start=[[i] for i in axes(st.D, 1)])
    n = length(start)
    cl = [copy(c) for c in start]
    L = [maximum(st.D[a, b] for a in A for b in B) for A in cl, B in cl]
    active = trues(n)
    blocked = falses(n, n)
    stamp = zeros(Int, n)     # the step at which the cluster in a slot was formed
    step = 0
    position(i) = (stamp[i], i)
    while true
        cands = [
            (L[i, j], position(i) < position(j) ? (i, j) : (j, i)) for i in 1:n for
            j in (i + 1):n if active[i] && active[j] && !blocked[i, j] && L[i, j] <= st.dmax
        ]
        sort!(cands; by=t -> (t[1], position(t[2][1]), position(t[2][2])))
        merged = false
        for (_, (i, j)) in cands
            c = vcat(cl[i], cl[j])
            if _is_valid(st, c)
                step += 1
                keep, drop = min(i, j), max(i, j)
                cl[keep], cl[drop] = c, Int[]
                active[drop] = false
                stamp[keep] = step
                for k in 1:n
                    L[keep, k] = L[k, keep] = max(L[i, k], L[j, k])
                    blocked[keep, k] = blocked[k, keep] = false
                end
                merged = true
                break
            end
            blocked[i, j] = blocked[j, i] = true
        end
        merged || break
    end
    slots = sort(findall(active); by=position)
    return [cl[i] for i in slots]
end

# Ejection merges: two clusters of more than one node merge without the blocker with the
# smallest range, if the result is valid; the best (highest lowest similarity) first
function _eject_merges(st::_ClusterRules, cl)
    cl = [copy(c) for c in cl]
    while true
        best = nothing
        for i in eachindex(cl), j in (i + 1):length(cl)
            A, B = cl[i], cl[j]
            (length(A) > 1 && length(B) > 1) || continue
            AB = vcat(A, B)
            bad = [(a, b) for a in A for b in B if st.D[a, b] > st.dmax]
            blockers = vcat(first.(bad), last.(bad))
            if st.mincoverage > 0
                append!(blockers, AB[_coverages(st, AB) .< st.mincoverage])
            end
            unique!(blockers)
            isempty(blockers) && continue
            x = blockers[argmin(st.ranges[blockers])]
            M = filter(!=(x), AB)
            _is_valid(st, M) || continue
            s = _lowest_similarity(st, M)
            (best === nothing || s > best.s) && (best = (; i, j, x, M, s))
        end
        best === nothing && break
        deleteat!(cl, [best.i, best.j])
        push!(cl, best.M, [best.x])
    end
    return cl
end

# The mean similarity of node `x` to the members of `c` other than itself; -Inf if none
function _mean_fit(st::_ClusterRules, x, c)
    others = filter(!=(x), c)
    return isempty(others) ? -Inf : sum(st.S[x, m] for m in others) / length(others)
end

# Reassignment: the move of one node to another cluster that most raises its mean
# similarity to its cluster, where it reaches the cut with every member and both clusters
# stay valid; repeated until none is left, a partition recurs (moves by mean similarity
# can cycle) or `maxmoves` moves are made. Returns the clusters, and why it stopped:
# `:settled`, `:cycle` or `:maxmoves`.
function _reassign(st::_ClusterRules, cl, maxmoves)
    cl = [copy(c) for c in cl]
    nmoves = 0
    seen = Set{Vector{Vector{Int}}}()
    while true
        partition = sort!([sort(c) for c in cl])
        partition in seen && return cl, :cycle
        push!(seen, partition)
        best = nothing
        for (k, c) in enumerate(cl), x in c
            own = _mean_fit(st, x, c)
            _is_valid(st, filter(!=(x), c)) || continue
            for (j, d) in enumerate(cl)
                j == k && continue
                f = _mean_fit(st, x, d)
                (all(st.D[x, m] <= st.dmax for m in d) && f > own) || continue
                gain = f - (own == -Inf ? 0.0 : own)
                (best === nothing || gain > best.gain) || continue
                _is_valid(st, vcat(d, x)) || continue
                best = (; x, k, j, gain)
            end
        end
        best === nothing && return cl, :settled
        nmoves == maxmoves && return cl, :maxmoves
        filter!(!=(best.x), cl[best.k])
        push!(cl[best.j], best.x)
        filter!(!isempty, cl)
        nmoves += 1
    end
end

# The display order of the nodes in clusters `cl`: the clusters by the mean position of
# their members among the leaves of the complete-linkage dendrogram, each in leaf order
function _display_order(D, cl)
    pos = invperm(hclust(D; linkage=:complete).order)
    sorted = sort(cl; by=c -> sum(pos[c]) / length(c))
    return reduce(vcat, (sort(c; by=i -> pos[i]) for c in sorted); init=Int[])
end

"""
    sos_cluster_sizes(clusters) -> (; nclusters, nsingletons, members)

How many nodes fall in each cluster of an [`SOSClusters`](@ref) (or of a Dict of node =>
cluster). A near-flat table of singletons is the "largely idiosyncratic" result; a few
clusters of several nodes are the co-patterned exceptions.

Returns the number of clusters, the number of them with a single node, and `members`, a
Dict from each cluster of more than one node to its sorted node names.
"""
sos_cluster_sizes(clusters::SOSClusters) = sos_cluster_sizes(clusters.groups)

function sos_cluster_sizes(groups::AbstractDict)
    counts = Dict{Int,Int}()
    for c in values(groups)
        counts[c] = get(counts, c, 0) + 1
    end
    nontrivial = [c for (c, k) in counts if k > 1]
    members = Dict(c => sort([n for (n, g) in groups if g == c]) for c in nontrivial)
    return (; nclusters=length(counts), nsingletons=count(==(1), values(counts)), members)
end

function Base.show(io::IO, c::SOSClusters)
    sizes = sos_cluster_sizes(c)
    print(io, "SOSClusters(", length(c.nodes), " nodes, ", sizes.nclusters, " clusters, ")
    print(io, length(c.labels), " of more than one node)")
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", c::SOSClusters)
    sizes = sos_cluster_sizes(c)
    print(io, "SOSClusters of ", length(c.nodes), " nodes, cut at |r| >= ", c.simcut)
    c.mincoverage > 0 && print(io, ", coverage >= ", c.mincoverage)
    c.refined && print(io, ", refined")
    print(io, ": ")
    print(io, sizes.nclusters, " clusters, ", sizes.nsingletons, " singletons")
    for (id, label) in sort(collect(c.labels); by=last)
        print(io, "\n  cluster ", label, ": ", join(sizes.members[id], ", "))
    end
    return nothing
end

"""
    SOSCommunities

The result of [`sos_similarity_communities`](@ref). Shown, it lists the communities.

# Fields
- `nodes::Vector{String}`: the nodes of the graph
- `simthresh::Float64`: the similarity `|r|` at or above which two nodes are linked
- `communities::Vector{Vector{String}}`: the communities of more than one node
- `modularity::Float64`: the modularity Q of the division of the graph into communities
"""
struct SOSCommunities
    nodes::Vector{String}
    simthresh::Float64
    communities::Vector{Vector{String}}
    modularity::Float64
end

"""
    sos_similarity_communities(D, nodes; simthresh) -> SOSCommunities

Communities of `nodes` in their thresholded similarity graph, a check on
[`sos_clusters`](@ref). Two nodes are linked when the similarity `|r|` of their SOS maps
([`sos_similarity`](@ref) of the distances `D` from [`sos_distances`](@ref)) is at least
`simthresh`. The
overlap floor is already in `D`: pairs sharing too few cells, or none, are at distance 1, so
never linked.

The communities are those that maximise the graph's modularity Q, found by greedy
agglomeration (Clauset, Newman & Moore 2004): groups more densely linked inside than a
graph with the same degrees would be by chance. Unlike the connected components, which
chain any path of links into one group, this does not merge groups joined by a few links.
"""
function sos_similarity_communities(D::AbstractMatrix{<:Real}, nodes; simthresh)
    nodes = String[n for n in nodes]
    n = length(nodes)
    linked = falses(n, n)
    # Compared as distances, as `sos_clusters` cuts, so a pair exactly at `simthresh` is
    # linked whichever way the round-off goes
    maxdist = _sos_distance(simthresh)
    for i in 1:n, j in (i + 1):n
        linked[i, j] = linked[j, i] = D[i, j] <= maxdist
    end
    m = count(linked) ÷ 2
    m == 0 && return SOSCommunities(nodes, simthresh, Vector{String}[], 0.0)
    degree = vec(sum(linked; dims=2))
    comm = collect(1:n)
    while true
        best, bestpair = 0.0, nothing
        labels = unique(comm)
        members = Dict(c => findall(==(c), comm) for c in labels)
        for a in labels, b in labels
            a < b || continue
            links = count(view(linked, members[a], members[b]))
            links == 0 && continue
            dQ = links / m - sum(degree[members[a]]) * sum(degree[members[b]]) / (2m^2)
            if dQ > best
                best, bestpair = dQ, (a, b)
            end
        end
        bestpair === nothing && break
        comm[comm .== bestpair[2]] .= bestpair[1]
    end
    groups = filter(c -> length(c) > 1, [findall(==(c), comm) for c in unique(comm)])
    communities = [[nodes[i] for i in c] for c in groups]
    return SOSCommunities(nodes, simthresh, communities, _modularity(linked, degree, comm))
end

# Newman's modularity of the division `comm` of the graph with adjacency matrix `linked`
function _modularity(linked, degree, comm)
    twom = sum(degree)
    return sum(unique(comm)) do c
        inside = comm .== c
        return count(view(linked, inside, inside)) / twom - (sum(degree[inside]) / twom)^2
    end
end

function Base.show(io::IO, c::SOSCommunities)
    print(io, "SOSCommunities(", length(c.nodes), " nodes, ", length(c.communities))
    print(io, " communities, Q = ", round(c.modularity; digits=3), ")")
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", c::SOSCommunities)
    print(io, "SOSCommunities of ", length(c.nodes), " nodes, linked at |r| >= ")
    print(io, c.simthresh, ": modularity Q = ", round(c.modularity; digits=3))
    for (i, members) in enumerate(c.communities)
        print(io, "\n  community ", i, ": ", join(members, ", "))
    end
    return nothing
end
