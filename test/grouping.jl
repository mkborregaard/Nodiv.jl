# Two tight groups of patterns (a1-a3 and b1-b2) and two patterns on their own
function grouped_sos()
    rng = Xoshiro(5)
    a, b = randn(rng, 200), randn(rng, 200)
    noisy(x, s) = x .+ s .* randn(rng, 200)
    sosvectors = [
        noisy(a, 0.1),
        noisy(a, 0.1),
        -noisy(a, 0.1),  # A mirror image is the same pattern
        noisy(b, 0.1),
        noisy(b, 0.1),
        randn(rng, 200),
        randn(rng, 200),
    ]
    nodes = ["a1", "a2", "a3", "b1", "b2", "c", "d"]
    return sos_distances(sosvectors), nodes
end

@testset "sos_ordination" begin
    # Points in the plane: their distances are reproduced exactly by two axes
    rng = Xoshiro(2)
    points = randn(rng, 2, 6)
    D = [sqrt(sum(abs2, points[:, i] - points[:, j])) for i in 1:6, j in 1:6]
    nodes = ["n$i" for i in 1:6]
    o = sos_ordination(D, nodes)
    @test o isa SOSOrdination
    @test o.nodes == nodes
    @test size(o.coords) == (2, 6)
    @test o.distances == D
    fitted = [sqrt(sum(abs2, o.coords[:, i] - o.coords[:, j])) for i in 1:6, j in 1:6]
    @test fitted ≈ D
    @test issorted(o.eigenvalues; rev=true)

    # More axes than the data have: only the positive eigenvalues are kept (two, and any
    # more at round-off level), and the other axes are zero
    o5 = sos_ordination(D, nodes; maxoutdim=5)
    @test size(o5.coords) == (5, 6)
    k = length(o5.eigenvalues)
    @test k >= 2 && all(>(0), o5.eigenvalues)
    @test all(<(1e-10), o5.eigenvalues[3:end])
    @test all(iszero, o5.coords[(k + 1):5, :])
    @test o5.coords[1:2, :] ≈ o.coords

    @test_throws ArgumentError sos_ordination(D, nodes[1:5])
    @test_throws ArgumentError sos_ordination(D[1:2, 1:2], nodes[1:2])

    # From an analysis result or a Dict of SOS vectors
    assemblage, tree = toy_data()
    res = node_metrics(assemblage, tree; nsims=99)
    o = sos_ordination(res, TOY_ANALYSABLE; minoverlap=2)
    @test o.distances == sos_distances(res, TOY_ANALYSABLE; minoverlap=2)
    @test sos_ordination(res.sos, TOY_ANALYSABLE; minoverlap=2).coords == o.coords
    @test sprint(show, o) == "SOSOrdination(3 nodes, 2 axes)"
end

@testset "sos_clusters" begin
    D, nodes = grouped_sos()
    c = sos_clusters(D, nodes; simcut=0.7)
    @test c isa SOSClusters
    @test c.nodes == nodes
    @test c.distances == D
    @test c.simcut == 0.7
    g = c.groups
    @test g["a1"] == g["a2"] == g["a3"]
    @test g["b1"] == g["b2"]
    @test length(unique(values(g))) == 4
    # Labels 1:m for the clusters of more than one node, in the order of their numbers
    @test sort(collect(keys(c.labels))) == sort(unique([g["a1"], g["b1"]]))
    @test sort(collect(values(c.labels))) == [1, 2]
    @test issorted(sort(collect(c.labels)); by=last)

    sizes = sos_cluster_sizes(c)
    @test sizes.nclusters == 4
    @test sizes.nsingletons == 2
    @test sizes.members[g["a1"]] == ["a1", "a2", "a3"]
    @test sos_cluster_sizes(c.groups) == sizes

    shown = sprint(show, MIME("text/plain"), c)
    @test startswith(shown, "SOSClusters of 7 nodes, cut at |r| >= 0.7: 4 clusters, 2 ")
    @test occursin("cluster $(c.labels[g["a1"]]): a1, a2, a3", shown)
    @test sprint(show, c) == "SOSClusters(7 nodes, 4 clusters, 2 of more than one node)"

    # Nothing similar enough: every node on its own
    alone = sos_clusters(D, nodes; simcut=0.9999)
    @test isempty(alone.labels)
    @test sos_cluster_sizes(alone).nsingletons == 7
end

# A rogue node: x, with a small range, correlates well with the a nodes but not with the
# b nodes, which correlate well with the a nodes. Complete linkage pairs x with the a nodes
# first, and x then keeps the a and b nodes apart.
function rogue_sos()
    rng = Xoshiro(11)
    n = 200
    p, q = randn(rng, n), 2 .* randn(rng, n)
    inq = (1:n) .<= 30
    sos = Dict{String,Vector{Float64}}()
    for k in 1:3
        sos["a$k"] = p .+ q .* inq .+ 0.2 .* randn(rng, n)
    end
    for k in 1:2
        sos["b$k"] = p .+ 0.2 .* randn(rng, n)
    end
    sos["x"] = [i <= 30 ? q[i] + 0.2 * randn(rng) : NaN for i in 1:n]
    return sos, ["a1", "a2", "a3", "b1", "b2", "x"]
end

# A nested split: g covers all cells, r1 and r2 the first 60 of them, where all three share
# a pattern. With `second_global`, a second node g2 like g.
function nested_sos(; second_global=false)
    rng = Xoshiro(3)
    n = 200
    p = randn(rng, n)
    regional = (1:n) .<= 60
    sos = Dict{String,Vector{Float64}}()
    sos["g"] = p .+ 0.2 .* randn(rng, n)
    second_global && (sos["g2"] = p .+ 0.2 .* randn(rng, n))
    for k in 1:2
        sos["r$k"] = [regional[i] ? p[i] + 0.2 * randn(rng) : NaN for i in 1:n]
    end
    return sos, sort(collect(keys(sos)))
end

members(c) = Set(Set(m) for m in values(sos_cluster_sizes(c).members))

@testset "sos_clusters from SOS maps" begin
    # The defaults are complete linkage on the distances of `sos_distances`
    sos, nodes = rogue_sos()
    c0 = sos_clusters(sos, nodes; simcut=0.6)
    D = sos_distances(sos, nodes)
    @test c0.distances == D
    @test c0.groups == sos_clusters(D, nodes; simcut=0.6).groups
    @test c0.hclust !== nothing
    @test c0.order == c0.hclust.order
    @test c0.mincoverage == 0 && !c0.refined

    # The rogue node keeps the a and b nodes apart under complete linkage; refinement
    # ejects it (it has the smallest range) and merges them
    @test members(c0) == Set([Set(["a1", "a2", "a3", "x"]), Set(["b1", "b2"])])
    cr = sos_clusters(sos, nodes; simcut=0.6, refine=true)
    @test members(cr) == Set([Set(["a1", "a2", "a3", "b1", "b2"])])
    @test cr.hclust === nothing
    @test cr.refined
    @test sort(cr.order) == 1:6
    shown = sprint(show, MIME("text/plain"), cr)
    @test startswith(
        shown, "SOSClusters of 6 nodes, cut at |r| >= 0.6, refined: 2 clusters"
    )
    # From an analysis result too
    assemblage, tree = toy_data()
    res = node_metrics(assemblage, tree; nsims=99)
    kw = (; simcut=0.5, minoverlap=2, mincoverage=0.5, refine=true)
    @test sos_clusters(res, TOY_ANALYSABLE; kw...).groups ==
        sos_clusters(res.sos, TOY_ANALYSABLE; kw...).groups

    # Coverage is one-sided: the regional nodes are covered by g, but most of g's SOS
    # mass lies where neither has an SOS
    sos, nodes = nested_sos()
    @test members(sos_clusters(sos, nodes; simcut=0.6)) == Set([Set(nodes)])
    cc = sos_clusters(sos, nodes; simcut=0.6, mincoverage=0.5)
    @test members(cc) == Set([Set(["r1", "r2"])])
    @test cc.hclust === nothing
    @test cc.mincoverage == 0.5
    @test occursin("coverage >= 0.5", sprint(show, MIME("text/plain"), cc))
    # A second global node covers g, and the regional nodes stay nested in the cluster
    sos2, nodes2 = nested_sos(; second_global=true)
    @test members(sos_clusters(sos2, nodes2; simcut=0.6, mincoverage=0.5)) ==
        Set([Set(nodes2)])

    # The overlap floor: x shares all of its own range with every other node, so it
    # passes even a floor of 1
    sos, nodes = rogue_sos()
    @test sos_clusters(sos, nodes; simcut=0.6, minshare=1).groups == c0.groups

    @test_throws ArgumentError sos_clusters(sos, nodes; simcut=0.6, mincoverage=1.5)
    @test_throws ArgumentError sos_clusters(sos, nodes; simcut=0.6, maxmoves=-1)
    @test_throws ArgumentError sos_clusters(D[1:5, 1:5], nodes; simcut=0.6)
end

@testset "sos_clusters rules hold" begin
    # Patterns made from a few shared ones, with random ranges: every cluster keeps every
    # pair above the cut and every member's coverage, and no two clusters would form a
    # valid one
    rng = Xoshiro(7)
    ncells, nnodes = 300, 40
    bases = [randn(rng, ncells) for _ in 1:4]
    sos = Dict{String,Vector{Float64}}()
    for k in 1:nnodes
        lo = rand(rng, 1:150)
        hi = rand(rng, (lo + 30):ncells)
        x = rand(rng, (-1, 1)) .* bases[rand(rng, 1:4)] .+ 0.5 .* randn(rng, ncells)
        sos["n$k"] = [lo <= i <= hi ? x[i] : NaN for i in 1:ncells]
    end
    nodes = ["n$k" for k in 1:nnodes]
    simcut, mincoverage = 0.6, 0.5
    c = sos_clusters(sos, nodes; simcut, minshare=0.5, mincoverage, refine=true)
    sosmat = reduce(hcat, sos[n] for n in nodes)
    rules = Nodiv._ClusterRules(c.distances, sosmat, Nodiv._sos_distance(simcut), 0.5)
    cl = [findall(n -> c.groups[n] == g, nodes) for g in unique(values(c.groups))]
    @test sort(reduce(vcat, cl)) == 1:nnodes
    @test all(Nodiv._is_valid(rules, k) for k in cl)
    @test !any(
        Nodiv._is_valid(rules, vcat(cl[i], cl[j])) for i in eachindex(cl) for
        j in (i + 1):length(cl)
    )
    @test length(c.labels) >= 2
    # Every cluster is contiguous in the display order
    pos = invperm(c.order)
    @test all(k -> maximum(pos[k]) - minimum(pos[k]) == length(k) - 1, cl)
    # Clusters numbered in the order of their first node
    firsts = [minimum(findall(n -> c.groups[n] == g, nodes)) for g in 1:length(cl)]
    @test issorted(firsts)

    # Without a coverage rule, the agglomeration over valid merges is complete linkage
    rules0 = Nodiv._ClusterRules(c.distances, sosmat, Nodiv._sos_distance(simcut), 0.0)
    plain = sos_clusters(c.distances, nodes; simcut)
    @test Set(Set.(Nodiv._agglomerate(rules0))) == Set(
        Set(findall(n -> plain.groups[n] == g, nodes)) for g in unique(values(plain.groups))
    )
end

@testset "sos_similarity_communities" begin
    D, nodes = grouped_sos()
    c = sos_similarity_communities(D, nodes; simthresh=0.7)
    @test c isa SOSCommunities
    @test Set(Set.(c.communities)) == Set([Set(["a1", "a2", "a3"]), Set(["b1", "b2"])])
    # Two cliques, 3 and 1 links: Q = sum over them of links / m - (degree sum / 2m)^2
    @test c.modularity ≈ (3 / 4 - (6 / 8)^2) + (1 / 4 - (2 / 8)^2)
    shown = sprint(show, MIME("text/plain"), c)
    @test startswith(shown, "SOSCommunities of 7 nodes, linked at |r| >= 0.7")
    @test occursin("community 1: a1, a2, a3", shown)

    # No links: no communities
    none = sos_similarity_communities(D, nodes; simthresh=0.9999)
    @test isempty(none.communities)
    @test none.modularity == 0

    # A chain of two cliques joined by one link is split, where connected components
    # would make it one group
    n = 8
    linkedpairs = [(i, j) for i in 1:4 for j in (i + 1):4]
    append!(linkedpairs, [(i, j) for i in 5:8 for j in (i + 1):8])
    push!(linkedpairs, (4, 5))
    Dchain = ones(n, n)
    for i in 1:n
        Dchain[i, i] = 0
    end
    for (i, j) in linkedpairs
        Dchain[i, j] = Dchain[j, i] = 0.1
    end
    chain = sos_similarity_communities(Dchain, string.(1:n); simthresh=0.5)
    @test Set(Set.(chain.communities)) == Set([Set(string.(1:4)), Set(string.(5:8))])
end
